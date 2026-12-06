#!/usr/bin/env bash
set -euo pipefail

# Requires gdb and an LDLT-enabled build with debug information.
solver=$(realpath "${1:?Usage: bash tests/smp_threads.sh path/to/mystran}")
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
cd "$work"

cat > model.bdf <<'EOF'
SOL 101
CEND
SPC = 1
LOAD = 1
DISPLACEMENT = ALL
BEGIN BULK
PARAM,POST,-1
PARAM,SOLLIB,LDLT
PARAM,SUPWARN,N
GRID,1,,0.,0.,0.
GRID,2,,1.,0.,0.
CROD,1,1,1,2
PROD,1,1,1.
MAT1,1,1.E7,,0.3,2.5
SPC1,1,123456,1
SPC1,1,23456,2
FORCE,1,2,0,100.,1.,0.,0.
ENDDATA
EOF

check_ldlt() {
    local name=$1 expected=$2
    shift 2
    local -a commands=(
        -ex 'break mystran_set_blas_threads'
        -ex 'break mystran_physical_core_count'
        -ex 'break mys_ldlt_factor'
        -ex "run model.bdf $*"
        -ex 'printf "STARTUP_BLAS=%d\n", nthreads'
        -ex continue
    )
    if [[ $name != explicit ]]; then
        commands+=(-ex 'return (int)5' -ex continue)
    fi
    commands+=(-ex 'printf "SOLVER_THREADS=%d\n", nthreads' -ex continue)
    gdb -q -batch "${commands[@]}" "$solver" > "$name.log" 2>&1
    grep -q '^STARTUP_BLAS=1$' "$name.log"
    grep -q "^SOLVER_THREADS=$expected$" "$name.log"
    grep -q 'LDLT FACTORIZATION.*SUCCEEDED' "$name.log"
    grep -q 'terminated normally' "$name.log"
    if [[ $name == explicit ]]; then
        ! grep -q '^Breakpoint 2, mystran_physical_core_count' "$name.log"
    else
        grep -q '^Breakpoint 2, mystran_physical_core_count' "$name.log"
    fi
}

check_ldlt absent 5
check_ldlt zero 5 smp=0
check_ldlt explicit 3 smp=3

gdb -q -batch \
    -ex 'break mystran_physical_core_count' -ex 'break mys_ldlt_factor' \
    -ex 'run model.bdf smp=0' -ex 'return (int)0' -ex continue \
    -ex 'printf "SOLVER_THREADS=%d\n", nthreads' -ex continue \
    "$solver" > fallback.log 2>&1
grep -q '^SOLVER_THREADS=[1-9][0-9]*$' fallback.log
grep -q 'PHYSICAL CORE COUNT UNAVAILABLE' model.ERR
grep -q 'PHYSICAL CORE COUNT UNAVAILABLE' model.F06
grep -q 'terminated normally' fallback.log

sed '1a CHKPNT' model.bdf > checkpoint.bdf
"$solver" checkpoint.bdf smp=1 > checkpoint.log 2>&1
grep -q 'END OF JOB' checkpoint.F06
sed -e '1a RESTART checkpoint' -e '/^BEGIN BULK/a PARAM,RELINK3,Y' model.bdf > restart.bdf
printf 'LDLT\n' | gdb -q -batch -ex 'break mys_ldlt_factor' \
    -ex 'run restart.bdf smp=2' -ex 'printf "SOLVER_THREADS=%d\n", nthreads' \
    -ex continue "$solver" > restart.log 2>&1
grep -q '^SOLVER_THREADS=2$' restart.log
grep -q 'LDLT FACTORIZATION.*SUCCEEDED' restart.log
grep -q 'terminated normally' restart.log

for parameter in LDLT_NT SLU_NTHR; do
    sed "/^BEGIN BULK/a PARAM,$parameter,2" model.bdf > removed.bdf
    "$solver" removed.bdf smp=1 > removed.log 2>&1
    grep -q "PARAMETER NAMED $parameter.*NOT RECOGNIZED" removed.ERR
done

if nm "$solver" | grep ' slu_set_nthr_$' > /dev/null; then
    sed '/^PARAM,SOLLIB,LDLT/d' model.bdf > superlu.bdf
    "$solver" superlu.bdf smp=3 > superlu.log 2>&1
    grep -q 'SuperLU_MT will use 3 threads' superlu.log
    grep -q 'SUPERLU FACTORIZATION.*SUCCEEDED' superlu.F06
    grep -q 'END OF JOB' superlu.F06
    gdb -q -batch -ex 'break mystran_physical_core_count' \
        -ex 'run superlu.bdf smp=0' -ex 'return (int)5' -ex continue \
        "$solver" > superlu-auto.log 2>&1
    grep -q 'SuperLU_MT will use 5 threads' superlu-auto.log
    grep -q 'terminated normally' superlu-auto.log
fi

echo 'PASS: SMP startup, LDLT thread propagation, and removed solver parameters'
