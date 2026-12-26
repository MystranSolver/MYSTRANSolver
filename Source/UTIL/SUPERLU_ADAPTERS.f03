! ##################################################################################################################################
! Begin MIT license text.
! _______________________________________________________________________________________________________

! Copyright 2022 Dr William R Case, Jr (mystransolver@gmail.com)

! Permission is hereby granted, free of charge, to any person obtaining a copy of this software and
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

   MODULE SUPERLU_ADAPTERS

   USE SPARSE_FORMAT_CONVERSION, ONLY :  SPARSE_CRS_SPARSE_CCS
   USE PENTIUM_II_KIND, ONLY : SPARSE_INDEX
   USE ISO_C_BINDING, ONLY : C_INT, C_DOUBLE, C_PTR, C_ASSOCIATED, C_INT64_T

   IMPLICIT NONE

   PRIVATE

   PUBLIC :: FBS_SUPRLU_FACTORED, SYM_MAT_DECOMP_SUPRLU, FREE_SUPRLU

#ifdef MYSTRAN_ILP64
   INTEGER, PARAMETER :: C_SPARSE_INDEX = C_INT64_T
#else
   INTEGER, PARAMETER :: C_SPARSE_INDEX = C_INT
#endif
   INTERFACE
      SUBROUTINE C_FORTRAN_DGSSV ( IOPT, N, NNZ, NRHS, A, ROWIND, COLPTR, B, LDB, FACTORS, INFO ) &
                                 BIND(C, NAME='mys_superlu_dgssv')
         IMPORT :: C_INT, C_DOUBLE, C_PTR, C_SPARSE_INDEX
         INTEGER(C_INT), INTENT(IN) :: IOPT, N, NRHS, LDB, ROWIND(*)
         INTEGER(C_SPARSE_INDEX), INTENT(IN) :: NNZ, COLPTR(*)
         REAL(C_DOUBLE), INTENT(IN) :: A(*)
         REAL(C_DOUBLE), INTENT(INOUT) :: B(*)
         TYPE(C_PTR), INTENT(INOUT) :: FACTORS
         INTEGER(C_INT), INTENT(OUT) :: INFO
      END SUBROUTINE C_FORTRAN_DGSSV
   END INTERFACE

   CONTAINS

      SUBROUTINE FREE_SUPRLU

      USE PENTIUM_II_KIND, ONLY : LONG, DOUBLE, SPARSE_INDEX
      USE SuperLU_STUF, ONLY : SLU_FACTORS, SLU_INFO

      INTEGER(LONG) :: I_DUMMY(1)
      INTEGER(SPARSE_INDEX) :: OFFSET_DUMMY(1)
      REAL(DOUBLE) :: D_DUMMY(1)

      SLU_INFO = 0
      IF (.NOT. C_ASSOCIATED(SLU_FACTORS)) RETURN
      I_DUMMY = 0
      D_DUMMY = 0
      OFFSET_DUMMY = 0
      CALL C_FORTRAN_DGSSV ( 3, 0, 0_SPARSE_INDEX, 1, D_DUMMY, I_DUMMY, OFFSET_DUMMY, D_DUMMY, 0, SLU_FACTORS, SLU_INFO )

      END SUBROUTINE FREE_SUPRLU

      SUBROUTINE FBS_SUPRLU_FACTORED ( CALLING_SUBR, NROWS, RHS_COL, INFO )
      USE PENTIUM_II_KIND, ONLY: LONG, DOUBLE, SPARSE_INDEX
      USE IOUNT1, ONLY: ERR, F06
      USE SCONTR, ONLY: FATAL_ERR
      USE PARAMS, ONLY: CRS_CCS
      USE SuperLU_STUF, ONLY: SLU_FACTORS
      USE FILE_LIFECYCLE, ONLY: OUTA_HERE
      CHARACTER(*), INTENT(IN) :: CALLING_SUBR
      INTEGER(LONG), INTENT(IN) :: NROWS
      REAL(DOUBLE), INTENT(INOUT) :: RHS_COL(NROWS)
      INTEGER(LONG), INTENT(INOUT) :: INFO
      CHARACTER(*), PARAMETER :: SUBR_NAME = 'FBS_SUPRLU'
      INTEGER(LONG) :: I_DUMMY(1)
      INTEGER(SPARSE_INDEX) :: OFFSET_DUMMY(1)
      REAL(DOUBLE) :: D_DUMMY(1)


! **********************************************************************************************************************************

      IF (CRS_CCS == 'CRS' .OR. CRS_CCS == 'CCS') THEN

          I_DUMMY = 0
          OFFSET_DUMMY = 0
          D_DUMMY = 0
          CALL C_FORTRAN_DGSSV( 2, NROWS, 0_SPARSE_INDEX, 1, D_DUMMY, I_DUMMY, OFFSET_DUMMY, RHS_COL, NROWS, SLU_FACTORS, INFO )

      ELSE

         WRITE(ERR,933) SUBR_NAME, 'CRS_CCS'
         WRITE(F06,933) SUBR_NAME, 'CRS_CCS'
         FATAL_ERR = FATAL_ERR + 1
         CALL OUTA_HERE ( 'Y' )

      ENDIF

      IF (INFO .EQ. 0) THEN
!        WRITE (SC1,9904) ICOL, TRIM(SUBR_NAME)
!        WRITE (F06,9904) ICOL, TRIM(SUBR_NAME)
      ELSE
         WRITE( * ,*) 'INFO FROM SUPERLU TRIANGULAR SOLVE = ', INFO
         WRITE(ERR,9903) INFO, TRIM(SUBR_NAME), TRIM(CALLING_SUBR)
         WRITE(F06,9903) INFO, TRIM(SUBR_NAME), TRIM(CALLING_SUBR)
         FATAL_ERR = FATAL_ERR + 1
         CALL OUTA_HERE ( 'Y' )
      ENDIF



      RETURN

!***********************************************************************************************************************************
  932 FORMAT(' *ERROR   932: PROGRAMMING ERROR IN SUBROUTINE ',A                                                                   &
                    ,/,14X,' PARAMETER ', A, ' MUST BE EITHER "SYM" OR "NONSYM" BUT VALUE IS ',A)

  933 FORMAT(' *ERROR   933: PROGRAMMING ERROR IN SUBROUTINE ',A                                                                   &
                    ,/,14X,' PARAMETER ', A, ' MUST BE EITHER "CRS" OR "CCS" BUT VALUE IS ',A)

 9903 FORMAT(' *ERROR  9903: SUPERLU SPARSE SOLVER HAS FAILED WITH INFO = ', I11,' IN SUBR ', A, ' CALLED BY SUBR ', A)

 9904 FORMAT(' SUPERLU SPARSE SOLVER SUCCESSFUL FOR CASE ', I8,' IN SUBR ', A)

!***********************************************************************************************************************************

      END SUBROUTINE FBS_SUPRLU_FACTORED


      SUBROUTINE SYM_MAT_DECOMP_SUPRLU ( CALLING_SUBR, MATIN_NAME, MATIN_SET, NROWS, NTERMS, I_MATIN, J_MATIN, MATIN, INFO )

! Decomposes a symmetric band matrix into triangular factors. The input matrix, MATIN, is stored in CRS sparse format

      USE PENTIUM_II_KIND, ONLY       :  BYTE, LONG, DOUBLE, SPARSE_INDEX
      USE IOUNT1, ONLY                :  ERR, F06, SC1
      USE SCONTR, ONLY                :  BLNK_SUB_NAM, FATAL_ERR
      USE TIMDAT, ONLY                :  TSEC
      USE CONSTANTS_1, ONLY           :  ZERO
      USE PARAMS, ONLY                :  CRS_CCS, SPARSTOR, BAILOUT
      USE SuperLU_STUF, ONLY          :  SLU_FACTORS

      USE FILE_LIFECYCLE, ONLY   :  OUTA_HERE
      USE DIAGNOSTICS_MEMORY_REPORTING, ONLY:  GET_GRID_AND_COMP

      IMPLICIT NONE

      CHARACTER(LEN=LEN(BLNK_SUB_NAM)):: SUBR_NAME = 'SYM_MAT_DECOMP_SUPRLU'

      CHARACTER(LEN=*), INTENT(IN)    :: CALLING_SUBR      ! The subr that called this subr (used for output error purposes)
      CHARACTER(LEN=*), INTENT(IN)    :: MATIN_NAME        ! Name of matrix to be decomposed
      CHARACTER(LEN=*), INTENT(IN)    :: MATIN_SET         ! Set designator for the input matrix. If it corresponds to a MYSTRAN
!                                                            displ set (e.g. 'L ' set) then error messages about singulatities
!                                                            can reference the grid/comp that is singular (otherwise the row/col
!                                                            where the singularity occurs is referenced). If it is not a MYSTRAN
!                                                            set designator it should be blank
      INTEGER(LONG)                   :: I                 ! DO loop index
      INTEGER(LONG), INTENT(IN)       :: NROWS             ! Number of rows in sparse matrix MATIN
      INTEGER(SPARSE_INDEX), INTENT(IN) :: NTERMS          ! Number of nonzeros in sparse matrix MATIN
      INTEGER(SPARSE_INDEX), INTENT(IN) :: I_MATIN(NROWS+1) ! Indicators of number of nonzero terms in rows of matrix MATIN
      INTEGER(LONG), INTENT(IN)       :: J_MATIN(NTERMS)   ! Col numberts of nonzero terms in matrix MATIN

      INTEGER(LONG), INTENT(INOUT)    :: INFO              ! Output from SuperLU routine


      INTEGER(LONG)                   :: COMPV             ! Component number (1-6) of a grid DOF
      INTEGER(LONG)                   :: GRIDV             ! Grid number

      REAL(DOUBLE) , INTENT(IN)       :: MATIN(NTERMS)
      REAL(DOUBLE)                    :: DUM_COL(NROWS)    ! Temp variable for solving equations
      INTEGER(SPARSE_INDEX), ALLOCATABLE :: CCS_OFFSETS(:)
      INTEGER(LONG), ALLOCATABLE       :: CCS_ROWS(:)
      REAL(DOUBLE), ALLOCATABLE        :: CCS_VALUES(:)
      INTEGER(LONG)                   :: ALLOC_STAT



! **********************************************************************************************************************************

      DO I=1,NROWS                                         ! Need a null col of loads when SuperLU is called to factor KLL
         DUM_COL(I) = ZERO                                 ! (only because it appears in the calling list)
      ENDDO

      IF      (SPARSTOR == 'SYM   ') THEN

         write(f06,*) ' Code not written for sparse SuperLU decomp when SPARSTOR = SYM'
         stop

      ELSE IF (SPARSTOR == 'NONSYM') THEN

         IF      (CRS_CCS == 'CRS') THEN                ! Use MATIN stored in Compressed Row Storage (CRS) format

            CALL C_FORTRAN_DGSSV( 1, NROWS, NTERMS, 1, MATIN, J_MATIN, I_MATIN, DUM_COL, NROWS, SLU_FACTORS, INFO )

         ELSE IF (CRS_CCS == 'CCS') THEN                ! Use MATIN stored in Compressed Col Storage (CCS) format

            ALLOCATE ( CCS_OFFSETS(NROWS+1), CCS_ROWS(NTERMS), CCS_VALUES(NTERMS), STAT=ALLOC_STAT )
            IF (ALLOC_STAT /= 0) THEN
               WRITE(ERR,9905) TRIM(MATIN_NAME), ALLOC_STAT
               WRITE(F06,9905) TRIM(MATIN_NAME), ALLOC_STAT
               FATAL_ERR = FATAL_ERR + 1
               CALL OUTA_HERE ( 'Y' )
            ENDIF
            CALL SPARSE_CRS_SPARSE_CCS ( NROWS, NROWS, NTERMS, MATIN_NAME, I_MATIN, J_MATIN, MATIN, &
                                         'CCS1', CCS_OFFSETS, CCS_ROWS, CCS_VALUES, 'Y' )
            CALL C_FORTRAN_DGSSV( 1, NROWS, NTERMS, 1, CCS_VALUES, CCS_ROWS, CCS_OFFSETS, DUM_COL, NROWS, SLU_FACTORS, INFO )
            DEALLOCATE ( CCS_OFFSETS, CCS_ROWS, CCS_VALUES )

         ELSE

            WRITE(ERR,933) SUBR_NAME, 'CRS_CCS'
            WRITE(F06,933) SUBR_NAME, 'CRS_CCS'
            FATAL_ERR = FATAL_ERR + 1
            CALL OUTA_HERE ( 'Y' )

         ENDIF


      ELSE                                              ! Error - incorrect CRS_CCS

         WRITE(ERR,932) SUBR_NAME, 'SPARSTOR'
         WRITE(F06,932) SUBR_NAME, 'SPARSTOR'
         FATAL_ERR = FATAL_ERR + 1
         CALL OUTA_HERE ( 'Y' )

      ENDIF


      IF (INFO == 0) THEN

         WRITE (SC1,9902) MATIN_NAME, SUBR_NAME
         WRITE (F06,9902) MATIN_NAME, SUBR_NAME

      ELSE IF (INFO < 0) THEN                              ! Illegal value of an argument to SuperLU

         WRITE(SC1,9903) INFO, TRIM(SUBR_NAME), TRIM(CALLING_SUBR)
         WRITE(ERR,9903) INFO, TRIM(SUBR_NAME), TRIM(CALLING_SUBR)
         WRITE(F06,9903) INFO, TRIM(SUBR_NAME), TRIM(CALLING_SUBR)
         FATAL_ERR = FATAL_ERR + 1
         CALL OUTA_HERE ( 'Y' )

      ELSE IF (INFO > 0) THEN                              ! Singular matrix, memory error, or other.

        CALL GET_GRID_AND_COMP ( MATIN_SET, INFO, GRIDV, COMPV  )

        WRITE(ERR,981) MATIN_NAME, INFO
        WRITE(F06,981) MATIN_NAME, INFO
        IF ((GRIDV > 0) .AND. (COMPV > 0)) THEN
          WRITE(ERR,9811) GRIDV, COMPV, CALLING_SUBR
          WRITE(F06,9811) GRIDV, COMPV, CALLING_SUBR
        ELSE
          WRITE(ERR,9812) INFO, CALLING_SUBR
          WRITE(F06,9812) INFO, CALLING_SUBR
        ENDIF

      ENDIF

      ! This should also use BAILOUT_CHECK like SYM_MAT_DECOMP_LAPACK does, however we need to
      ! build an array of the diagonal values of the U factor. SLU_FACTORS is a pointer to the
      ! structure containing L, U, perm_c, perm_r. See superlu/FORTRAN/c_fortran_dgssv.c. We
      ! may need to look up the permutations to find the corresponding rows of U.
      !
      ! It still respects the BAILOUT parameter when SuperLU reports an error while processing
      ! the matrix which seems to work in a similar way.

      IF ((INFO > 0)) THEN
                                                           ! If BAILOUT >= 0 then quit. Otherwise, continue processing.
        IF (BAILOUT >= 0) THEN
          FATAL_ERR = FATAL_ERR + 1
          WRITE(ERR,99999) BAILOUT
          WRITE(F06,99999) BAILOUT
          CALL OUTA_HERE ( 'Y' )
        ENDIF

      ENDIF




      RETURN

!***********************************************************************************************************************************
  932 FORMAT(' *ERROR   932: PROGRAMMING ERROR IN SUBROUTINE ',A                                                                   &
                    ,/,14X,' PARAMETER ', A, ' MUST BE EITHER "SYM" OR "NONSYM" BUT VALUE IS ',A)

  933 FORMAT(' *ERROR   933: PROGRAMMING ERROR IN SUBROUTINE ',A                                                                   &
                    ,/,14X,' PARAMETER ', A, ' MUST BE EITHER "CRS" OR "CCS" BUT VALUE IS ',A)

  981 FORMAT(' *ERROR   981: THE FACTORIZATION OF THE MATRIX ',A,' BY SUPERLU HAD ERROR WITH INFO = ', I12, '.')

 9811 FORMAT('               THIS IS FOR ROW AND COL IN THE MATRIX FOR GRID POINT ',I8,' COMP ',I3,'. THE CALLING SUBR WAS: ',A,/)

 9812 FORMAT('               THIS IS FOR ROW AND COL ',I8,' IN THE MATRIX. THE CALLING SUBR WAS: ',A,/)

 9902 FORMAT(' SUPERLU FACTORIZATION OF MATRIX ', A, ' SUCCEEDED IN SUBR ', A)

 9903 FORMAT(' *ERROR  9903: SUPERLU SPARSE SOLVER HAS FAILED WITH INFO = ', I12,' IN SUBR ', A, ' CALLED BY SUBR ', A)
 9905 FORMAT(' *ERROR: FAILED TO ALLOCATE WIDE CCS MATRIX FOR ',A,' (STAT=',I0,').')

99999 FORMAT(/,' PROCESSING TERMINATED DUE TO ABOVE MESSAGES AND BULK DATA PARAMETER BAILOUT = ',I7)

!***********************************************************************************************************************************

      END SUBROUTINE SYM_MAT_DECOMP_SUPRLU




   END MODULE SUPERLU_ADAPTERS
