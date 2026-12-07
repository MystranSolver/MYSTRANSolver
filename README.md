MYSTRAN
=======

MYSTRAN is an acronym for “My Structural Analysis” (https://www.mystran.com)


---

[Build Instructions](#Build-Instructions) |
[Introduction](#Introduction) |
[Features](#Features) |
[Get EXE or Make Binary](#Get-EXE-or-Make-Binary) |
[Documentation](#Documentation) |
[Four Repositories](#Four-Repositories) |
[Developmental Goals](#Developmental-Goals) |
[Ways You Can Help](#ways-you-can-help) |
[Community](#community)

---

# Build Instructions

See [BUILD.md](BUILD.md) for both Windows and Linux build (compiling) instructions.

# Introduction

MYSTRAN is a general purpose finite element analysis computer program for
structures that can be modeled as linear (i.e. displacements, forces and
stresses proportional to applied load). MYSTRAN is an acronym for
“My Structural Analysis”, to indicate its usefulness in solving a wide variety
of finite element analysis problems.

For anyone familiar with the popular NASTRAN computer program developed by NASA
(National Aeronautics and Space Administration) in the 1970’s and popularized
in several commercial versions since, the input to MYSTRAN will look quite
familiar. Many structural analyses modeled for execution in NASTRAN will
execute in MYSTRAN with little, or no, modification. MYSTRAN, however, is not
NASTRAN. It is an independent program written in modern Fortran 2003.

# Features

- Nastran compatibility
- Linear Static Analysis
- Modal analysis
- Linear Elastic Buckling Analysis
- Full Suite of 1D, 2D, and 3D elements
- Support for Classical Laminated Plate Theory
- OP2 Supports

# Get EXE or Make Binary

Windows EXE (executable) for can be found in the "Releases" section of this page (right hand pane).

Static Linux binaries have been built, but releases are in work.
For now, it is better to build it yourself -- it's really
straightforward.

# Documentation

The end user documentation is located the [MYSTRAN_Documentation](https://github.com/MYSTRANsolver/MYSTRAN_Documentation) repository.
This includes a Quick Setup Guide, User Manual, and Theory Manual.

## Command-line usage

```text
mystran deck.bdf
mystran deck.bdf smp=8
mystran --version
mystran --licenses
mystran --help
mystran -h
```

Keyword=value pairs must follow the deck name. Keywords are case-sensitive;
unknown, malformed, or repeated options are errors. `smp` accepts a non-negative
integer within the supported integer range. When omitted or set to `0`, it
uses the physical core count (or a fallback estimate if detection fails).
It controls LDLT's OpenMP solver threads and SuperLU_MT threads; serial
SuperLU is unaffected.
MYSTRAN requests one BLAS thread outside the solver when runtime control is available.
Help, version, and license options must be used alone. Running without arguments
preserves the interactive prompt for a deck name.

After building, run the focused parser checks with
`bash tests/command_line.sh Binaries/mystran` (requires GNU Fortran).
For solver threading checks, run `bash tests/smp_threads.sh Binaries/mystran`
with an LDLT-enabled build containing debug information and GDB.

## Performance options

- LDLT is the default solver. Use `PARAM,SOLLIB,SPARSE` to select SuperLU; see
  [BUILD.md](BUILD.md#optional-ldlt-solver) for build and thread options.
- `PARAM,SKIPMGG,A` is the default. It skips unused G-set mass-matrix
  assembly for statics without GRAV/RFORCE loads, OUTPUT4 requests, mass
  matrix or element-mass output, or `CHKPNT`. Grid-point weight generation
  remains available. `SKIPMGG=N` forces assembly; explicit `SKIPMGG=Y`
  retains its saved-matrix behavior.
- The `WINAMEM` allocation guard has been removed. Available memory and
  allocation success now limit matrix storage; decks specifying WINAMEM
  receive the ordinary unrecognized-PARAM warning.
- Internal matrix scratch data uses checked block records. Regenerate
  checkpoint/restart files with this executable rather than reusing files
  produced before the scratch-format changes.

# Five Repositories

The MYSTRAN project consists of five repositories.

1 - This repository contains the source code and build instructions.

2 - The [MYSTRAN_Documentation](https://github.com/MYSTRANsolver/MYSTRAN_Documentation) repository contains various documents related to the MYSTRAN program.

3 - The [MYSTRAN_Resources](https://github.com/MYSTRANsolver/MYSTRAN_Resources) repository consists of files for MYSTRAN developers.
It also contains information and files related to pre- and post-processors relevant to MYSTRAN.

4 - The [MYSTRAN_Validation](https://github.com/MystranSolver/MYSTRAN_Validation) repository contains models with verified results and code to automatically check a MYSTRAN binary against the expected results; this keeps track of our validation effort and prevents regressions.

5 - The [MYSTRAN_Benchmark](https://github.com/MYSTRANsolver/MYSTRAN_Benchmark) repository contains the original test cases and some utilities used to verify results before the Validation repository started.

# Developmental Goals

- Continue the implementation of the MITC shell elements and shell element buckling capability
- Validation effort (hundreds/thousands of test cases)
- Discover and resolve bugs
- Improve performance


# Ways You Can Help

- Join the MYSTRAN Discord Channel and/or Forum (links below)
- Report bugs and inconsistencies
- Report issues with Documentation
- A large validation  effort is underway. This will require the assistance of the community. Any help would be greatly appreciated.

# Community

- [Join our Discord Channel](https://discord.gg/9k76SkHpHM) - Very active.
- [Join our Forums](https://mystran.com/forums) - Little activity. Mostly for archive purposes.
