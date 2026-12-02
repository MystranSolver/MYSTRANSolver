! ##################################################################################################################################
! Begin MIT license text.
! _______________________________________________________________________________________________________

! Copyright 2022 Dr William R Case, Jr (mystransolver@gmail.com)

! Permission is hereby granted, free of charge, to any person obtaining a copy of the Software and
! associated documentation files (the "Software"), to deal in the Software without restriction, including
! without limitation the rights to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
! copies of the Software, and to permit persons to whom the Software is furnished to do so, subject to
! the following conditions:

! The above copyright notice and this permission notice shall be included in all copies or substantial
! portions of the Software and documentation.

! THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS
! OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
! FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
! AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
! LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
! OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
! THE SOFTWARE.
! _______________________________________________________________________________________________________

! End MIT license text.

   MODULE SMP_UTILS

   USE PENTIUM_II_KIND, ONLY       :  LONG
   USE ISO_C_BINDING, ONLY         :  C_INT

   IMPLICIT NONE

   PRIVATE

   PUBLIC :: GET_PHYSICAL_CORE_COUNT, SET_BLAS_THREADS

   INTERFACE
      FUNCTION PHYSICAL_CORE_COUNT_C () BIND(C, NAME="mystran_physical_core_count") RESULT(NCORES)
         IMPORT :: C_INT
         INTEGER(C_INT) :: NCORES
      END FUNCTION PHYSICAL_CORE_COUNT_C

      FUNCTION SET_BLAS_THREADS_C ( NTHREADS ) BIND(C, NAME="mystran_set_blas_threads") RESULT(STATUS)
         IMPORT :: C_INT
         INTEGER(C_INT), VALUE :: NTHREADS
         INTEGER(C_INT) :: STATUS
      END FUNCTION SET_BLAS_THREADS_C
   END INTERFACE

   CONTAINS

      FUNCTION GET_PHYSICAL_CORE_COUNT () RESULT(NCORES)

      USE ISO_FORTRAN_ENV, ONLY       :  ERROR_UNIT
#ifdef _OPENMP
      USE OMP_LIB, ONLY               :  OMP_GET_NUM_PROCS
#endif

      INTEGER(LONG)                   :: NCORES

! **********************************************************************************************************************************
      NCORES = INT(PHYSICAL_CORE_COUNT_C(), LONG)
      IF (NCORES > 0) RETURN

#ifdef _OPENMP
      NCORES = MAX(1_LONG, INT(OMP_GET_NUM_PROCS(), LONG))
      NCORES = NCORES/2 + MOD(NCORES, 2_LONG)
      WRITE(ERROR_UNIT,'(A,I0)') ' *WARNING: PHYSICAL CORE COUNT UNAVAILABLE; USING OPENMP HALF-PROCESSOR ESTIMATE: ', NCORES
#else
      NCORES = 1
      WRITE(ERROR_UNIT,'(A)') ' *WARNING: PHYSICAL CORE COUNT UNAVAILABLE AND OPENMP DISABLED; USING 1.'
#endif

      END FUNCTION GET_PHYSICAL_CORE_COUNT


      SUBROUTINE SET_BLAS_THREADS ( NTHREADS )

      USE IOUNT1, ONLY                :  SC1

      INTEGER(LONG), INTENT(IN)       :: NTHREADS
      INTEGER(C_INT)                  :: STATUS

! **********************************************************************************************************************************
      IF (NTHREADS <= 0) THEN
         WRITE(SC1,'(A,I0)') ' *ERROR: SET_BLAS_THREADS REQUIRES A POSITIVE THREAD COUNT, GOT ', NTHREADS
         STOP 1
      ENDIF

      STATUS = SET_BLAS_THREADS_C ( INT(NTHREADS, C_INT) )
      SELECT CASE (STATUS)
      CASE (0)
         CONTINUE
      CASE (1)
         WRITE(SC1,'(A)') ' *WARNING: LINKED BLAS HAS NO SUPPORTED RUNTIME THREAD CONTROL; THREAD REQUEST NOT APPLIED.'
      CASE DEFAULT
         WRITE(SC1,'(A,I0)') ' *ERROR: SET_BLAS_THREADS FAILED WITH STATUS ', STATUS
         STOP 1
      END SELECT

      END SUBROUTINE SET_BLAS_THREADS

   END MODULE SMP_UTILS
