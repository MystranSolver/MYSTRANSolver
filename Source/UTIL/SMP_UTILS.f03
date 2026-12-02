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

   PUBLIC :: GET_PHYSICAL_CORE_COUNT, SET_BLAS_THREADS, FLUSH_SMP_WARNINGS

   TYPE :: SMP_WARNING
      CHARACTER(LEN=200) :: MESSAGE
      LOGICAL :: ERR_WRITTEN
      LOGICAL :: F06_HANDLED
   END TYPE SMP_WARNING

   TYPE(SMP_WARNING), ALLOCATABLE :: PENDING_WARNINGS(:)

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

#ifdef _OPENMP
      USE OMP_LIB, ONLY               :  OMP_GET_NUM_PROCS
#endif

      INTEGER(LONG)                   :: NCORES
      CHARACTER(LEN=200)              :: MESSAGE

! **********************************************************************************************************************************
      NCORES = INT(PHYSICAL_CORE_COUNT_C(), LONG)
      IF (NCORES > 0) RETURN

#ifdef _OPENMP
      NCORES = MAX(1_LONG, INT(OMP_GET_NUM_PROCS(), LONG))
      NCORES = NCORES/2 + MOD(NCORES, 2_LONG)
      WRITE(MESSAGE,9001) NCORES
#else
      NCORES = 1
      WRITE(MESSAGE,9002)
#endif
      CALL REPORT_SMP_WARNING ( MESSAGE )

#ifdef _OPENMP
 9001 FORMAT(' *WARNING    : PHYSICAL CORE COUNT UNAVAILABLE; USING OPENMP HALF-PROCESSOR ESTIMATE: ',I0)
#else
 9002 FORMAT(' *WARNING    : PHYSICAL CORE COUNT UNAVAILABLE AND OPENMP DISABLED; USING 1.')
#endif

      END FUNCTION GET_PHYSICAL_CORE_COUNT


      SUBROUTINE SET_BLAS_THREADS ( NTHREADS )

      USE IOUNT1, ONLY                :  ERR, F06, SC1
      USE SCONTR, ONLY                :  FATAL_ERR
      USE FILE_LIFECYCLE, ONLY        :  OUTA_HERE

      INTEGER(LONG), INTENT(IN)       :: NTHREADS
      INTEGER(C_INT)                  :: STATUS
      LOGICAL                         :: F06_OPEN, ERR_OPEN

! **********************************************************************************************************************************
      IF (NTHREADS <= 0) THEN
         INQUIRE ( UNIT=F06, OPENED=F06_OPEN )
         INQUIRE ( UNIT=ERR, OPENED=ERR_OPEN )
         WRITE(SC1,97010) NTHREADS
         IF (F06_OPEN .AND. F06 /= SC1) WRITE(F06,97010) NTHREADS
         IF (ERR_OPEN .AND. ERR /= SC1 .AND. ERR /= F06) WRITE(ERR,97010) NTHREADS
         FATAL_ERR = FATAL_ERR + 1
         CALL OUTA_HERE ( 'Y', .NOT. F06_OPEN )
      ENDIF

      STATUS = SET_BLAS_THREADS_C ( INT(NTHREADS, C_INT) )
      SELECT CASE (STATUS)
      CASE (0)
         CONTINUE
      CASE (1)
         CALL REPORT_SMP_WARNING ( ' *WARNING    : LINKED BLAS HAS NO SUPPORTED RUNTIME THREAD CONTROL; ' // &
                                   'THREAD REQUEST NOT APPLIED.' )
      CASE DEFAULT
         INQUIRE ( UNIT=F06, OPENED=F06_OPEN )
         INQUIRE ( UNIT=ERR, OPENED=ERR_OPEN )
         WRITE(SC1,97011) STATUS
         IF (F06_OPEN .AND. F06 /= SC1) WRITE(F06,97011) STATUS
         IF (ERR_OPEN .AND. ERR /= SC1 .AND. ERR /= F06) WRITE(ERR,97011) STATUS
         FATAL_ERR = FATAL_ERR + 1
         CALL OUTA_HERE ( 'Y', .NOT. F06_OPEN )
      END SELECT

97010 FORMAT(' *ERROR 97010: SET_BLAS_THREADS REQUIRES A POSITIVE THREAD COUNT, GOT ',I0)
97011 FORMAT(' *ERROR 97011: SET_BLAS_THREADS FAILED WITH STATUS ',I0)

      END SUBROUTINE SET_BLAS_THREADS


      SUBROUTINE REPORT_SMP_WARNING ( MESSAGE )

      USE ISO_FORTRAN_ENV, ONLY       :  ERROR_UNIT
      USE IOUNT1, ONLY                :  ERR, F06
      USE SCONTR, ONLY                :  WARN_ERR
      USE PARAMS, ONLY                :  SUPWARN

      CHARACTER(LEN=*), INTENT(IN)    :: MESSAGE
      LOGICAL                         :: ERR_OPEN, F06_OPEN

      WARN_ERR = WARN_ERR + 1
      INQUIRE ( UNIT=ERR, OPENED=ERR_OPEN )
      INQUIRE ( UNIT=F06, OPENED=F06_OPEN )
      IF (ERR_OPEN) THEN
         WRITE(ERR,'(A)') TRIM(MESSAGE)
      ELSE
         WRITE(ERROR_UNIT,'(A)') TRIM(MESSAGE)
      ENDIF
      IF (F06_OPEN .AND. SUPWARN == 'N' .AND. (F06 /= ERR .OR. .NOT. ERR_OPEN)) WRITE(F06,'(A)') TRIM(MESSAGE)

      IF (.NOT. ERR_OPEN .OR. .NOT. F06_OPEN) THEN
         IF (.NOT. ALLOCATED(PENDING_WARNINGS)) ALLOCATE(PENDING_WARNINGS(0))
         PENDING_WARNINGS = [ PENDING_WARNINGS, SMP_WARNING(MESSAGE, ERR_OPEN, F06_OPEN) ]
      ENDIF

      END SUBROUTINE REPORT_SMP_WARNING


      SUBROUTINE FLUSH_SMP_WARNINGS ( PARAMETERS_READY )

      USE IOUNT1, ONLY                :  ERR, F06
      USE PARAMS, ONLY                :  SUPWARN

      LOGICAL, INTENT(IN)             :: PARAMETERS_READY
      LOGICAL                         :: ERR_OPEN, F06_OPEN
      INTEGER                         :: I

      IF (.NOT. ALLOCATED(PENDING_WARNINGS)) RETURN
      INQUIRE ( UNIT=ERR, OPENED=ERR_OPEN )
      INQUIRE ( UNIT=F06, OPENED=F06_OPEN )
      DO I=1,SIZE(PENDING_WARNINGS)
         IF (ERR_OPEN .AND. .NOT. PENDING_WARNINGS(I)%ERR_WRITTEN) THEN
            WRITE(ERR,'(A)') TRIM(PENDING_WARNINGS(I)%MESSAGE)
            PENDING_WARNINGS(I)%ERR_WRITTEN = .TRUE.
         ENDIF
         IF (PARAMETERS_READY .AND. F06_OPEN .AND. .NOT. PENDING_WARNINGS(I)%F06_HANDLED) THEN
            IF (SUPWARN == 'N' .AND. (F06 /= ERR .OR. .NOT. ERR_OPEN)) THEN
               WRITE(F06,'(A)') TRIM(PENDING_WARNINGS(I)%MESSAGE)
            ENDIF
            PENDING_WARNINGS(I)%F06_HANDLED = .TRUE.
         ENDIF
      ENDDO
      IF (ALL(PENDING_WARNINGS%ERR_WRITTEN) .AND. ALL(PENDING_WARNINGS%F06_HANDLED)) DEALLOCATE(PENDING_WARNINGS)

      END SUBROUTINE FLUSH_SMP_WARNINGS

   END MODULE SMP_UTILS
