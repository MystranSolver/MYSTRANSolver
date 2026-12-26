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

   MODULE MASS_MATRIX_ASSEMBLY

   USE ELEMENT_TRANSFORMATIONS, ONLY:  ELEM_TRANSFORM_LBG
   USE PENTIUM_II_KIND, ONLY       :  LONG, DOUBLE, SPARSE_INDEX
   USE ASSEMBLY_PATTERN, ONLY      :  GRID_PAIR_PATTERN, PATTERN_INIT, PATTERN_ADD_ELEM, PATTERN_NTERM, PATTERN_FILL, PATTERN_FREE,   &
                                      CSR_SLOT, COMPACT_CSR

   IMPLICIT NONE

   PRIVATE

   PUBLIC :: EMP, MGGC_MASS_MATRIX, SPARSE_MGG

! DOF types used by subr FILTER_MASS_MATRIX. Each type has its own scale for the diagonal test since the types have different units.

   INTEGER(LONG), PARAMETER        :: MASS_DOF_TRAN    = 1 ! Translational DOF (components 1-3 of a physical grid)
   INTEGER(LONG), PARAMETER        :: MASS_DOF_ROT     = 2 ! Rotational DOF (components 4-6 of a physical grid)
   INTEGER(LONG), PARAMETER        :: MASS_DOF_SCALAR  = 3 ! Scalar point DOF
   INTEGER(LONG), PARAMETER        :: MASS_DOF_NTYPES  = 3 ! Number of DOF types

! Terms in element and CONM2 mass matrices smaller than MASS_FILTER_TOL relative to their diagonal terms are treated as roundoff
! (see subr FILTER_MASS_MATRIX). The factor allows for several ulps of roundoff from coordinate transformations.
! The machine precision is used directly (EPSILON(1.0D0) is the same as LAPACK DLAMCH('P'), the default for EPSIL(1)) rather than
! EPSIL(1), so that a small PARAM EPSIL 1 (used to keep tiny terms elsewhere) does not disable this filter.

   REAL(DOUBLE), PARAMETER         :: MASS_FILTER_FAC  = 100.0D0
   REAL(DOUBLE), PARAMETER         :: MASS_FILTER_TOL  = MASS_FILTER_FAC*EPSILON(1.0D0)

   CONTAINS

      SUBROUTINE EMP

! Element mass processor

! EMP generates the portion of the G-set mass matrix due to element mass, MGGE, directly in compressed row storage. Subr EMP_SYMBOLIC
! first finds the exact pattern of MGGE and allocates it with sorted col numbers in each row. Each nonzero element mass term is then
! added into its slot. Only terms on and above the diagonal are kept if PARAM SPARSTOR = SYM. Assembled terms that are exactly zero
! (from cancellation of element contributions) are removed in subr SPARSE_MGG.

      USE PENTIUM_II_KIND, ONLY       :  BYTE, LONG, DOUBLE, SPARSE_INDEX
      USE IOUNT1, ONLY                :  ERR, F06, SC1, WRT_BUG, WRT_ERR
      USE SCONTR, ONLY                :  BLNK_SUB_NAM, ELDT_BUG_ME_BIT, ELDT_F22_ME_BIT, IBIT, LINKNO, MBUG, MELDOF, NDOFG, NELE, &
                                         NGRID, NSUB
      USE DEBUG_PARAMETERS, ONLY      :  DEBUG
      USE CONSTANTS_1, ONLY           :  ZERO
      USE PARAMS, ONLY                :  SPARSTOR
      USE DOF_TABLES, ONLY            :  TDOF, TDOF_ROW_START
      USE MODEL_STUF, ONLY            :  AGRID, ELDT, ELDOF, ELGP, GRID_ID, NUM_EMG_FATAL_ERRS, ME, OELDT, PLY_NUM, TYPE
      USE SPARSE_MATRICES, ONLY       :  I_MGGE, J_MGGE, MGGE
      USE ELEMENT_TRANSFORMATIONS, ONLY:  ELEM_TRANSFORM_LBG

      USE EMG_MOD, ONLY               :  EMG
      USE TEMP_FILE_WRITERS, ONLY     :  WRITE_FIJFIL
      USE DOF_ARRAY_INDEXING, ONLY    :  GET_ARRAY_ROW_NUM, GET_GRID_NUM_COMPS
      USE DOF_NUMBERING, ONLY         :  TDOF_COL_NUM
      USE FILE_LIFECYCLE, ONLY        :  OUTA_HERE
      USE PROGRESS_COUNTERS, ONLY     :  COUNTER_INIT, COUNTER_PROGRESS

      IMPLICIT NONE

      CHARACTER, PARAMETER            :: CR13 = CHAR(13)   ! This causes a carriage return simulating the "+" action in a FORMAT
      CHARACTER(LEN=LEN(BLNK_SUB_NAM)):: SUBR_NAME = 'EMP'
      CHARACTER( 1*BYTE)              :: OPT(6)            ! Option flags for subr EMG (to tell it what to calc)

      INTEGER(LONG)                   :: EDOF(MELDOF)      ! A list of the G-set DOF's for an elem
      INTEGER(LONG)                   :: EDOF_ROW_NUM      ! Row number in array EDOF
      INTEGER(LONG)                   :: G_SET_COL_NUM     ! Col no. in array TDOF where G-set DOF's are kept
      INTEGER(LONG)                   :: I,J,K             ! DO loop indices
      INTEGER(LONG)                   :: I1                ! Intermediate variable resulting from an IAND operation
      INTEGER(LONG)                   :: IDUM              ! Dummy variable used when flipping DOF's
      INTEGER(LONG)                   :: IERROR            ! Local error indicator
      INTEGER(LONG)                   :: IGRID             ! Internal grid ID
      INTEGER(LONG)                   :: KSTART            ! Used in deciding whether to process all elem mass terms or only
!                                                            the ones on and above the diagonal (controlled by param SPARSTOR)
      INTEGER(LONG)                   :: MGG_ROW           ! A row no. in MGG
      INTEGER(LONG)                   :: MGG_ROWJ          ! Another row no. in MGG
      INTEGER(LONG)                   :: MGG_COL           ! A col no. in MGG
      INTEGER(LONG)                   :: NUM_COMPS         ! 6 if GRID is a physical grid, 1 if a scalar point
      INTEGER(LONG)                   :: ROW_NUM_START     ! DOF number where TDOF data begins for a grid
      INTEGER(LONG)                   :: TDOF_ROW_NUM      ! Row number in array TDOF
      INTEGER(SPARSE_INDEX)           :: POS               ! Slot in MGGE where a term is added

      REAL(DOUBLE)                    :: DQE(MELDOF,NSUB)  ! Dummy array in call to ELEM_TRANSFORM_LBG

      INTRINSIC                       :: IAND

! **********************************************************************************************************************************
! Null dummy array DQE used in call to ELEM_TRANSFORM_LBG

      DO I=1,MELDOF
         DO J=1,NSUB
            DQE(I,J) = ZERO
         ENDDO
      ENDDO

! Set up the option flags for EMG:

      OPT(1) = 'Y'                                         ! OPT(1) is for calc of ME
      OPT(2) = 'N'                                         ! OPT(2) is for calc of PTE
      OPT(3) = 'N'                                         ! OPT(3) is for calc of SEi, STEi
      OPT(4) = 'N'                                         ! OPT(4) is for calc of KE-linear
      OPT(5) = 'N'                                         ! OPT(5) is for calc of PPE
      OPT(6) = 'N'                                         ! OPT(6) is for calc of KE-diff stiff

! Find the pattern of MGGE and allocate it

      CALL EMP_SYMBOLIC ( OPT )

! Process the elements:

      IF ((DEBUG(10) == 22) .OR. (DEBUG(10) == 23) .OR. (DEBUG(10) == 32) .OR. (DEBUG(10) == 33)) THEN
         CALL DUMPEMS ( '0', 0, 0, 0, 0, 0_SPARSE_INDEX )
      ENDIF

      CALL TDOF_COL_NUM ( 'G ',  G_SET_COL_NUM )
      IERROR = 0
      CALL COUNTER_INIT('     Calculating mass matrix. Process elem   ', NELE)
      elems:DO I=1,NELE

         DO J=0,MBUG-1
            WRT_BUG(J) = 0
         ENDDO

         IF (LINKNO == 1) THEN                             ! Only want element mass matrix, ME, written to BUG file in LINK 1
            I1 = IAND(ELDT(I),IBIT(ELDT_BUG_ME_BIT))       ! WRT_BUG(3): printed output of ME
            IF (I1 > 0) THEN
               WRT_BUG(3) = 1
            ENDIF
         ENDIF

         IF ((DEBUG(10) == 22) .OR. (DEBUG(10) == 23) .OR. (DEBUG(10) == 32) .OR. (DEBUG(10) == 33)) THEN
            WRITE(F06,14001)
         ENDIF

         NUM_EMG_FATAL_ERRS = 0
         PLY_NUM = 0
         CALL EMG ( I   , OPT, 'N', SUBR_NAME, 'Y' )       ! 'Y' means write to BUG file
         IF (NUM_EMG_FATAL_ERRS /=0) THEN
            IERROR = IERROR + NUM_EMG_FATAL_ERRS
            CYCLE elems
         ENDIF

         I1 = IAND(OELDT,IBIT(ELDT_F22_ME_BIT))            ! Do we need to write elem mass matrices to F22 files
         IF (I1 > 0) THEN
            CALL WRITE_FIJFIL ( 2, 0 )
         ENDIF

         EDOF_ROW_NUM = 0                                  ! Generate element DOF'S
         DO J = 1,ELGP
            CALL GET_ARRAY_ROW_NUM ( 'GRID_ID', SUBR_NAME, NGRID, GRID_ID, AGRID(J), IGRID )
            ROW_NUM_START = TDOF_ROW_START(IGRID)
            CALL GET_GRID_NUM_COMPS ( IGRID, NUM_COMPS, SUBR_NAME )
            DO K = 1,NUM_COMPS
               TDOF_ROW_NUM       = ROW_NUM_START + K - 1
               EDOF_ROW_NUM       = EDOF_ROW_NUM + 1
               EDOF(EDOF_ROW_NUM) = TDOF(TDOF_ROW_NUM, G_SET_COL_NUM)
            ENDDO
         ENDDO

! Transform ME from local at the elem ends to basic at elem ends to global at elem ends to global at grids.

         IF ((TYPE(1:4) /= 'ELAS') .AND. (TYPE /= 'USERIN  '))THEN
            CALL ELEM_TRANSFORM_LBG ( 'ME', ME, DQE )
         ENDIF

! Remove roundoff-level terms from ME (must be the same as in subr EMP_SYMBOLIC)

         CALL FILTER_ELEM_MASS_MATRIX

! Add the element mass matrix, ME, into MGGE. J ranges over rows, K over cols of elem mass matrix, ME

mgg_rows:DO J = 1,ELDOF
            MGG_ROWJ  = EDOF(J)
            IF ((DEBUG(10) == 22) .OR. (DEBUG(10) == 23) .OR. (DEBUG(10) == 32) .OR. (DEBUG(10) == 33)) THEN
               WRITE(F06,*)
            ENDIF

            IF (SPARSTOR == 'SYM') THEN                    ! Set KSTART depending on SPARSTOR
               KSTART = J                                  ! Process only upper right portion of ME
            ELSE
               KSTART = 1                                  ! Process all of ME
            ENDIF

mgg_cols:   DO K = KSTART,ELDOF
               MGG_ROW  = MGG_ROWJ                         ! Make sure we have correct row num. It may have been flipped w/ col
               MGG_COL  = EDOF(K)
               IF (ME(J,K) == ZERO) THEN
                  CYCLE mgg_cols
               ENDIF

               IF (SPARSTOR == 'SYM') THEN                 ! If 'SYM', Flip MGG_COL,MGG_ROW if MGG_COL < MGG_ROW
                  IF (MGG_COL < MGG_ROW) THEN
                     IDUM    = MGG_ROW
                     MGG_ROW = MGG_COL
                     MGG_COL = IDUM
                  ENDIF
               ENDIF

               POS = CSR_SLOT ( I_MGGE, J_MGGE, MGG_ROW, MGG_COL )
               MGGE(POS) = MGGE(POS) + ME(J,K)

               IF ((DEBUG(10) == 22) .OR. (DEBUG(10) == 23) .OR. (DEBUG(10) == 32) .OR. (DEBUG(10) == 33)) THEN
                  CALL DUMPEMS ( 'A', J, K, MGG_ROW, MGG_COL, POS )
               ENDIF

            ENDDO mgg_cols

         ENDDO mgg_rows
         CALL COUNTER_PROGRESS(I)

      ENDDO elems

      WRITE(SC1,*) CR13

! Debug output:

      IF((DEBUG(10) == 21) .OR. (DEBUG(10) == 22) .OR. (DEBUG(10) == 23) .OR.                                                     &
         (DEBUG(10) == 31) .OR. (DEBUG(10) == 32) .OR. (DEBUG(10) == 33)) THEN
         WRITE(F06,1260)
         DO MGG_ROW=1,NDOFG
            DO POS=I_MGGE(MGG_ROW),I_MGGE(MGG_ROW+1)-1
               WRITE(F06,1261) MGG_ROW, POS, J_MGGE(POS), MGGE(POS)
            ENDDO
         ENDDO
         WRITE(F06,*)
      ENDIF

! Quit if IERROR > 0

      IF (IERROR > 0) THEN
         WRITE(ERR,9876) IERROR
         WRITE(F06,9876) IERROR
         CALL OUTA_HERE ( 'Y' )                                    ! IERROR is count of all subr EMG errors, so quit
      ENDIF


      RETURN

! **********************************************************************************************************************************
 1260 FORMAT(/,'          ROW              POS     MGGE COL          MGGE')

 1261 FORMAT(1X,I12,1X,I16,1X,I12,3X,1ES21.14)

 9876 FORMAT(/,' PROCESSING ABORTED DUE TO ABOVE ',I8,' ELEMENT GENERATION ERRORS')

14001 FORMAT(' ******************************************************************************************************************&
&******')

! **********************************************************************************************************************************

! ##################################################################################################################################

      CONTAINS

! ##################################################################################################################################

      SUBROUTINE DUMPEMS ( WHAT, J, K, MGG_ROW, MGG_COL, POS )

! Prints out info on the assembly of the element mass matrix in subr EMP

      USE MODEL_STUF, ONLY            :  EID

      IMPLICIT NONE

      CHARACTER(1*BYTE), INTENT(IN)   :: WHAT              ! '0' writes the header, 'A' writes one assembled term
      INTEGER(LONG)    , INTENT(IN)   :: J                 ! Row number of elem mass matrix term, ME(J,K)
      INTEGER(LONG)    , INTENT(IN)   :: K                 ! Col number of elem mass matrix term, ME(J,K)
      INTEGER(LONG)    , INTENT(IN)   :: MGG_COL           ! Col number of MGG matrix where ME(J,K) goes
      INTEGER(LONG)    , INTENT(IN)   :: MGG_ROW           ! Row number of MGG matrix where ME(J,K) goes
      INTEGER(SPARSE_INDEX), INTENT(IN) :: POS             ! Slot in MGGE where the term was added

      CHARACTER(LEN=*), PARAMETER     :: HDR = "(4X,'ELEM       J       K MGG_ROW MGG_COL          POS         SUM')"
      CHARACTER(LEN=*), PARAMETER     :: ROW = "(1X,'A',I6,I8,I8,I8,I8,I13,1ES12.3)"

! **********************************************************************************************************************************
      IF      (WHAT == '0') THEN
         WRITE(F06,HDR)
      ELSE IF (WHAT == 'A') THEN
         WRITE(F06,ROW) EID, J, K, MGG_ROW, MGG_COL, POS, MGGE(POS)
      ENDIF

      RETURN

      END SUBROUTINE DUMPEMS

      END SUBROUTINE EMP

! ##################################################################################################################################

      SUBROUTINE EMP_SYMBOLIC ( OPT )

! Finds the exact pattern of the G-set element mass matrix, MGGE, and allocates MGGE in CRS form with that pattern, sorted col
! numbers in each row and zero values. The element mass matrices are generated, transformed and filtered as in subr EMP, but only to
! find which terms are nonzero (see module ASSEMBLY_PATTERN). Sets LTERM_MGGE and NTERM_MGGE to the number of terms.

      USE PENTIUM_II_KIND, ONLY       :  BYTE, LONG, DOUBLE, SPARSE_INDEX
      USE IOUNT1, ONLY                :  ERR, F06, SC1, WRT_BUG
      USE SCONTR, ONLY                :  BLNK_SUB_NAM, LTERM_MGGE, MELDOF, NELE, NSUB, NTERM_MGGE
      USE PARAMS, ONLY                :  SUPINFO
      USE CONSTANTS_1, ONLY           :  ZERO
      USE MODEL_STUF, ONLY            :  NUM_EMG_FATAL_ERRS, ME, PLY_NUM, TYPE
      USE SPARSE_MATRICES, ONLY       :  I_MGGE, J_MGGE

      USE EMG_MOD, ONLY               :  EMG
      USE FILE_LIFECYCLE, ONLY        :  OUTA_HERE
      USE LINK1_WORKSPACE_LIFECYCLE, ONLY:  ALLOCATE_L1_MGG
      USE PROGRESS_COUNTERS, ONLY     :  COUNTER_INIT, COUNTER_PROGRESS

      IMPLICIT NONE

      CHARACTER, PARAMETER            :: CR13 = CHAR(13)   ! This causes a carriage return simulating the "+" action in a FORMAT
      CHARACTER(LEN=LEN(BLNK_SUB_NAM)):: SUBR_NAME = 'EMP_SYMBOLIC'
      CHARACTER( 1*BYTE), INTENT(IN)  :: OPT(6)            ! Option flags for subr EMG, as set up in subr EMP

      INTEGER(LONG)                   :: I                 ! DO loop index
      INTEGER(LONG)                   :: IERROR            ! Count of EMG errors

      REAL(DOUBLE)                    :: DQE(MELDOF,NSUB)  ! Dummy array in call to ELEM_TRANSFORM_LBG

      TYPE(GRID_PAIR_PATTERN)         :: PAT               ! Pattern of MGGE

! **********************************************************************************************************************************
      DQE = ZERO

      CALL PATTERN_INIT ( PAT )

      IERROR = 0
      CALL COUNTER_INIT('     Mass matrix pattern. Process elem       ', NELE)
elems:DO I=1,NELE

         WRT_BUG = 0
         NUM_EMG_FATAL_ERRS = 0
         PLY_NUM = 0
         CALL EMG ( I, OPT, 'N', SUBR_NAME, 'N' )          ! 'N' means do not write to BUG file

         IF (NUM_EMG_FATAL_ERRS /= 0) THEN
            IERROR = IERROR + NUM_EMG_FATAL_ERRS
            CYCLE elems
         ENDIF

         IF ((TYPE(1:4) /= 'ELAS') .AND. (TYPE /= 'USERIN  ')) THEN
            CALL ELEM_TRANSFORM_LBG ( 'ME', ME, DQE )
         ENDIF
         CALL FILTER_ELEM_MASS_MATRIX

         CALL PATTERN_ADD_ELEM ( PAT, ME, ZERO, .TRUE. )

         CALL COUNTER_PROGRESS(I)
      ENDDO elems
      WRITE(SC1,*) CR13

      IF (IERROR > 0) THEN
         WRITE(ERR,9876) IERROR
         WRITE(F06,9876) IERROR
         CALL OUTA_HERE ( 'Y' )                            ! IERROR is count of all subr EMG errors, so quit
      ENDIF

! Count the terms and allocate MGGE

      NTERM_MGGE = PATTERN_NTERM ( PAT, 'MASS' )
      LTERM_MGGE = NTERM_MGGE
      WRITE(ERR,3) NTERM_MGGE
      IF (SUPINFO == 'N') WRITE(F06,3) NTERM_MGGE

      CALL ALLOCATE_L1_MGG ( 'MGGE', SUBR_NAME )
      CALL PATTERN_FILL ( PAT, I_MGGE, J_MGGE )
      CALL PATTERN_FREE ( PAT )

      RETURN

! **********************************************************************************************************************************
    3 FORMAT(' *INFORMATION: NUMBER OF TERMS IN THE ASSEMBLED MGGE MASS MATRIX IS                  = ',I12)

 9876 FORMAT(/,' PROCESSING ABORTED DUE TO ABOVE ',I8,' ELEMENT GENERATION ERRORS')

! **********************************************************************************************************************************

      END SUBROUTINE EMP_SYMBOLIC


      SUBROUTINE MGGC_MASS_MATRIX

! Forms the mass matrix, MGGC, for concentrated masses by calling subr MGG_CONM2_PROC to process the concentrated masses

      USE PENTIUM_II_KIND, ONLY       :  BYTE, LONG, DOUBLE, DBL_LONG, SPARSE_INDEX
      USE IOUNT1, ONLY                :  ERR, F06, SC1, WRT_ERR
      USE SCONTR, ONLY                :  NGRID, NTERM_MGGC, BLNK_SUB_NAM
      USE CONSTANTS_1, ONLY           :  ZERO
      USE PARAMS, ONLY                :  ART_MASS, ART_ROT_MASS, ART_TRAN_MASS, SPARSTOR, WTMASS
      USE TIMDAT, ONLY                :  TSEC
      USE MODEL_STUF, ONLY            :  AGRID, GRID_ID, INV_GRID_SEQ
      USE SPARSE_MATRICES, ONLY       :  I_MGGC, J_MGGC, MGGC

      USE LINK1_WORKSPACE_LIFECYCLE, ONLY:  ALLOCATE_L1_MGG
      USE DOF_ARRAY_INDEXING, ONLY    :  ARRAY_SIZE_ERROR_1, GET_GRID_NUM_COMPS
      USE FILE_LIFECYCLE, ONLY        :  REQUIRE_SPARSE_INDEX_SIZE

      IMPLICIT NONE

      CHARACTER, PARAMETER            :: CR13 = CHAR(13)   ! This causes a carriage return simulating the "+" action in a FORMAT
      CHARACTER(LEN=LEN(BLNK_SUB_NAM)):: SUBR_NAME = 'MGGC_MASS_MATRIX'
      CHARACTER( 1*BYTE)              :: MGG_CONM2_NONZERO ! 'Y'/'N' indicator if a nonzero MGG_CONM2 6 x 6 matrix was created

      INTEGER(LONG)                   :: GRID_NUM          ! The actual grid number for which we create a 6 x 6 mass matrix for
!                                                            one CONM2 or 1 element (if one exists for this grid)
      INTEGER(LONG)                   :: DELTA_KTERM_MGGC  ! Coumt of nonzero terms in MGGC array for 1 grid
      INTEGER(SPARSE_INDEX)           :: KTERM_MGGC        ! Coumt of nonzero terms in MGGC array
      INTEGER(LONG)                   :: I,J,K             ! DO loop indices or counters
      INTEGER(LONG)                   :: IJ                ! Index
      INTEGER(LONG)                   :: IROW_START        ! Row number in TDOF where data begins for IGRID
      INTEGER(LONG)                   :: NUM_COMPS         ! Number of displ components (1 for SPOINT, 6 for physical grid)
      INTEGER(LONG)                   :: KSTART            ! Used in deciding whether to process all elem mass terms or only
!                                                            the ones on and above the diagonal (controlled by param SPARSTOR)
      INTEGER(LONG)                   :: MGGC_COL_NUM      ! A calculated col number for a nonzero term in MGG arrays
      INTEGER(LONG), PARAMETER        :: CONM2_DOF_TYPE(6) = (/ MASS_DOF_TRAN, MASS_DOF_TRAN, MASS_DOF_TRAN,                      &
                                                                MASS_DOF_ROT , MASS_DOF_ROT , MASS_DOF_ROT  /)
!                                                            DOF types of the rows of MGG_CONM2, for subr FILTER_MASS_MATRIX


      REAL(DOUBLE)                    :: MGG_CONM2(6,6)    ! 6 X 6 mass matrix in global coords for one CONM2



! **********************************************************************************************************************************
! Initialize

      CALL REQUIRE_SPARSE_INDEX_SIZE ( 'MGGC', 36_DBL_LONG*NGRID, 'concentrated mass storage' )
      NTERM_MGGC = 36_SPARSE_INDEX*NGRID                   ! Max possible NTERM_MGGC. Will be set to actual later by count nonzeros
      CALL ALLOCATE_L1_MGG ( 'MGGC', SUBR_NAME )

      KTERM_MGGC = 0
      I_MGGC(1)  = 1
      IROW_START = 1
i_do1:DO I=1,NGRID

         GRID_NUM = GRID_ID(INV_GRID_SEQ(I))               ! GRID_NUM's are in TDOFI order (internal DOF order)
         CALL MGG_CONM2_PROC ( I, GRID_NUM, MGG_CONM2, MGG_CONM2_NONZERO )
         CALL GET_GRID_NUM_COMPS ( INV_GRID_SEQ(I), NUM_COMPS, SUBR_NAME ) ! GRID rows are in ID order, I is in DOF order

! Filter the CONM2 terms (which may contain roundoff from coordinate transformations), then add the artificial mass terms
! (PARAM ART_MASS). Artificial mass is user-specified and not transformed, so it is only subject to the exact zero test below.

         IF (MGG_CONM2_NONZERO == 'Y') THEN
            CALL FILTER_MASS_MATRIX ( INT(6,LONG), CONM2_DOF_TYPE, MGG_CONM2 )
         ENDIF

         IF (ART_MASS == 'Y') THEN
            DO J=1,3
               MGG_CONM2(J,J) = MGG_CONM2(J,J) + ART_TRAN_MASS
            ENDDO
            DO J=4,6
               MGG_CONM2(J,J) = MGG_CONM2(J,J) + ART_ROT_MASS
            ENDDO
            MGG_CONM2_NONZERO = 'Y'
         ENDIF

         IF (MGG_CONM2_NONZERO == 'Y') THEN
            DO J=1,NUM_COMPS
               DELTA_KTERM_MGGC = 0

               IF (SPARSTOR == 'SYM') THEN                 ! Set KSTART depending on SPARSTOR
                  KSTART = J                               ! Process only upper right portion of MGG_CONM2
               ELSE
                  KSTART = 1                               ! Process all of MGG_CONM2
               ENDIF
               DO K=KSTART,NUM_COMPS
                  IF (MGG_CONM2(J,K) /= ZERO) THEN
                     MGGC_COL_NUM       = IROW_START + K - 1
                     KTERM_MGGC         = KTERM_MGGC + 1
                     DELTA_KTERM_MGGC   = DELTA_KTERM_MGGC + 1
                     IF (KTERM_MGGC > NTERM_MGGC) CALL ARRAY_SIZE_ERROR_1 ( SUBR_NAME, KTERM_MGGC, 'MGGC' )
                      J_MGGC(KTERM_MGGC) = MGGC_COL_NUM
                        MGGC(KTERM_MGGC) = MGG_CONM2(J,K)
                  ENDIF
               ENDDO
               IJ = IROW_START + J - 1                     ! G-set row; earlier SPOINTs have 1 DOF
               I_MGGC(IJ+1) = I_MGGC(IJ) + DELTA_KTERM_MGGC
            ENDDO

         ELSE

            DO J=1,NUM_COMPS
               IJ = IROW_START + J - 1
               I_MGGC(IJ+1) = I_MGGC(IJ)
            ENDDO

         ENDIF

         IROW_START = IROW_START + NUM_COMPS

      ENDDO i_do1

      NTERM_MGGC = KTERM_MGGC

! Do not deallocate MGGC arrays - they are needed later in subr SPARSE_MGG



      RETURN

! ##################################################################################################################################

      CONTAINS

! ##################################################################################################################################

      SUBROUTINE MGG_CONM2_PROC ( INT_GRID_ID, GRID_NUM, MGG_CONM2, MGG_CONM2_NONZERO )

! Generates 6 x 6 mass matrix, MGG_CONM2, for one CONM2 for grid GRID_NUM (if there is any CONM2 connected to this grid)

      USE PENTIUM_II_KIND, ONLY       :  BYTE, LONG, DOUBLE, SPARSE_INDEX
      USE IOUNT1, ONLY                :  WRT_ERR, ERR, F06
      USE SCONTR, ONLY                :  NCONM2, NGRID, BLNK_SUB_NAM
      USE TIMDAT, ONLY                :  TSEC
      USE CONSTANTS_1, ONLY           :  ZERO
      USE MODEL_STUF, ONLY            :  CONM2, RCONM2

      IMPLICIT NONE

      CHARACTER(LEN=LEN(BLNK_SUB_NAM)):: SUBR_NAME = 'MGG_CONM2_PROC'
      CHARACTER( 1*BYTE), INTENT(OUT) :: MGG_CONM2_NONZERO ! 'Y'/'N' indicator if a nonzero MGG_CONM2 6 x 6 matrix was created

      INTEGER(LONG), INTENT(IN)       :: INT_GRID_ID       ! The internal grid number for which we create a 6 x 6 mass matrix for
!                                                            one CONM2 (if one exists for this grid)
      INTEGER(LONG), INTENT(IN)       :: GRID_NUM          ! The actual grid number for internal grid ID INT_GRID_ID
      INTEGER(LONG)                   :: I,J,L             ! DO loop indices or counters


      REAL(DOUBLE) , INTENT(OUT)      :: MGG_CONM2(6,6)    ! 6 X 6 mass matrix in global coords for one CONM2



! **********************************************************************************************************************************
! Initialize

      MGG_CONM2_NONZERO = 'N'

      DO I=1,6
         DO J=1,6
            MGG_CONM2(I,J) = ZERO
         ENDDO
      ENDDO

! Artificial mass (PARAM ART_MASS) is not added here. It is added by the caller after the CONM2 terms have been filtered, so that
! the user-specified artificial mass values are never removed by the filter.

! Process CONM2's for this grid

      DO L=1,NCONM2

         IF (CONM2(L,2) == GRID_NUM) THEN

            WRITE(SC1,12345,ADVANCE='NO') CONM2(L,1), INT_GRID_ID, NGRID, CR13
            WRITE(SC1,*) CR13

            MGG_CONM2_NONZERO = 'Y'

            MGG_CONM2(1,1) =  MGG_CONM2(1,1) + RCONM2(L, 1)
            MGG_CONM2(2,2) =  MGG_CONM2(2,2) + RCONM2(L, 1)
            MGG_CONM2(3,3) =  MGG_CONM2(3,3) + RCONM2(L, 1)

            MGG_CONM2(1,5) =  MGG_CONM2(1,5) + RCONM2(L, 1)*RCONM2(L,4)
            MGG_CONM2(1,6) =  MGG_CONM2(1,6) - RCONM2(L, 1)*RCONM2(L,3)

            MGG_CONM2(2,4) =  MGG_CONM2(2,4) - RCONM2(L, 1)*RCONM2(L,4)
            MGG_CONM2(2,6) =  MGG_CONM2(2,6) + RCONM2(L, 1)*RCONM2(L,2)

            MGG_CONM2(3,4) =  MGG_CONM2(3,4) + RCONM2(L, 1)*RCONM2(L,3)
            MGG_CONM2(3,5) =  MGG_CONM2(3,5) - RCONM2(L, 1)*RCONM2(L,2)

            MGG_CONM2(4,4) =  MGG_CONM2(4,4) + RCONM2(L, 5)
            MGG_CONM2(4,5) =  MGG_CONM2(4,5) - RCONM2(L, 6)
            MGG_CONM2(4,6) =  MGG_CONM2(4,6) - RCONM2(L, 8)

            MGG_CONM2(5,5) =  MGG_CONM2(5,5) + RCONM2(L, 7)
            MGG_CONM2(5,6) =  MGG_CONM2(5,6) - RCONM2(L, 9)

            MGG_CONM2(6,6) =  MGG_CONM2(6,6) + RCONM2(L,10)

            DO I=1,6
               DO J=1,I-1
                  MGG_CONM2(I,J) = MGG_CONM2(J,I)
               ENDDO
            ENDDO

         ENDIF

      ENDDO



      RETURN

! **********************************************************************************************************************************
12345 format(5X,'Process mass for CONM2 ',I8,' int G.P. ',I8,' of ',I8,'           ', A)

! **********************************************************************************************************************************

      END SUBROUTINE MGG_CONM2_PROC

      END SUBROUTINE MGGC_MASS_MATRIX


      SUBROUTINE MGGS_MASS_MATRIX

! Forms the sparse scalar mass matrix, MGGS, (for masses defined on Bulk Data CMASS)

      USE PENTIUM_II_KIND, ONLY       :  BYTE, LONG, DOUBLE, SPARSE_INDEX
      USE IOUNT1, ONLY                :  WRT_ERR, ERR, F06
      USE SCONTR, ONLY                :  FATAL_ERR, NCMASS, NDOFG, NGRID, NPMASS, NTERM_MGGS, BLNK_SUB_NAM
      USE CONSTANTS_1, ONLY           :  ZERO
      USE DEBUG_PARAMETERS, ONLY      :  DEBUG
      USE PARAMS, ONLY                :  SPARSTOR, WTMASS
      USE TIMDAT, ONLY                :  TSEC
      USE DOF_TABLES, ONLY            :  TDOF, TDOF_ROW_START
      USE MODEL_STUF, ONLY            :  CMASS, GRID_ID, PMASS, RPMASS
      USE SPARSE_MATRICES, ONLY       :  I_MGGS, J_MGGS, MGGS

      USE LINK1_WORKSPACE_LIFECYCLE, ONLY:  ALLOCATE_L1_MGG
      USE DOF_NUMBERING, ONLY         :  TDOF_COL_NUM
      USE DOF_ARRAY_INDEXING, ONLY    :  ARRAY_SIZE_ERROR_1, GET_ARRAY_ROW_NUM, GET_GRID_NUM_COMPS
      USE FILE_LIFECYCLE, ONLY   :  OUTA_HERE
      USE SORTING, ONLY               :  SORT_INT2_REAL1

      IMPLICIT NONE

      CHARACTER(LEN=LEN(BLNK_SUB_NAM)):: SUBR_NAME = 'MGGS_MASS_MATRIX'
      CHARACTER( 1*BYTE)              :: FOUND             ! 'Y'/'N' indicator of whether we found something

      INTEGER(LONG)                   :: G_SET_COL         ! Col in TDOF where G-set exists
      INTEGER(LONG)                   :: I,J               ! DO loop indices or counters
      INTEGER(LONG)                   :: ICOMP             ! Displ component that a scalar mass is attached to (from array CMASS)
      INTEGER(LONG)                   :: IERROR            ! Local error count
      INTEGER(LONG)                   :: IDOF(NCMASS)      ! G-set DOF number
      INTEGER(SPARSE_INDEX)           :: KTERM_MGGS        ! Count of number of terma going into MGGS
      INTEGER(LONG)                   :: NUM_COMPS         ! Number of displ components (1 for SPOINT, 6 for physical grid)
      INTEGER(LONG)                   :: ROW_NUM           ! Row number in array GRID_ID where SGRID(I) exists
      INTEGER(LONG)                   :: SGRID(NCMASS)     ! Grid number for a scalar mass (from array CMASS)
      INTEGER(LONG)                   :: PMASS_ID(NCMASS)  ! Prop ID for the CMASS that is attached to SGRID(I) (from array PMASS)


      REAL(DOUBLE)                    :: PMASS_VAL(NCMASS) ! Value for the mass attached to SGRID(I)

      INTRINSIC                       :: DABS



! **********************************************************************************************************************************
! Initialize

      IERROR = 0

      NTERM_MGGS = NDOFG+1                                 ! Max possible NTERM_MGGS. Will be set to actual later by nonzero count
      CALL ALLOCATE_L1_MGG ( 'MGGS', SUBR_NAME )

      CALL TDOF_COL_NUM ( 'G ', G_SET_COL )

      DO I=1,NCMASS

         IF (CMASS(I,4) /= 0) THEN                         ! The scalar point is in either col 4 or 6 in CMASS (checked in BD read)
            SGRID(I) = CMASS(I,4)
            ICOMP    = CMASS(I,5)
         ELSE
            SGRID(I) = CMASS(I,6)
            ICOMP    = CMASS(I,7)
         ENDIF
         PMASS_ID(I) = CMASS(I,3)

         ROW_NUM = -1
         CALL GET_ARRAY_ROW_NUM ( 'GRID_ID', SUBR_NAME, NGRID, GRID_ID, SGRID(I), ROW_NUM )
         IF (ROW_NUM /= -1) THEN
            CALL GET_GRID_NUM_COMPS ( ROW_NUM, NUM_COMPS, SUBR_NAME )
            IF ((NUM_COMPS == 1) .AND. (ICOMP == 0)) THEN  ! The component can be 0 or blank for an SPOINT
               ICOMP = 1
            ENDIF
            IF ((ICOMP >= 1) .AND. (ICOMP <= NUM_COMPS)) THEN
               IDOF(I) = TDOF(TDOF_ROW_START(ROW_NUM)+ICOMP-1,G_SET_COL)
            ELSE
               IERROR    = IERROR + 1
               FATAL_ERR = FATAL_ERR + 1
               WRITE(ERR,1602) ICOMP, CMASS(I,1), SGRID(I), NUM_COMPS
               WRITE(F06,1602) ICOMP, CMASS(I,1), SGRID(I), NUM_COMPS
            ENDIF
         ELSE
            IERROR    = IERROR + 1
            FATAL_ERR = FATAL_ERR + 1
            WRITE(ERR,1361) 'GRID OR SPOINT', SGRID(I), 'BULK DATA CMASS ENTRY'
            WRITE(F06,1361) 'GRID OR SPOINT', SGRID(I), 'BULK DATA CMASS ENTRY'
         ENDIF

      ENDDO

! Get mass value at each SGRID (PMASS_VAL array)

i_do1:DO I=1,NCMASS
         FOUND = 'N'
j_do1:   DO J=1,NPMASS
            IF (PMASS_ID(I) == PMASS(J,1)) THEN
               PMASS_VAL(I) = RPMASS(J,1)
               FOUND = 'Y'
               EXIT j_do1
            ENDIF
         ENDDO j_do1
         IF (FOUND == 'N') THEN
            IERROR    = IERROR + 1
            FATAL_ERR = FATAL_ERR + 1
            WRITE(ERR,1601) PMASS_ID(I), CMASS(I,1)
            WRITE(ERR,1601) PMASS_ID(I), CMASS(I,1)
         ENDIF
      ENDDO i_do1

      IF (DEBUG(182) > 0) CALL DEB_MGGS ( 1 )

! Quit if IERROR > 0

      IF (IERROR > 0) THEN
         WRITE(ERR,9999) IERROR
         WRITE(F06,9999) IERROR
         CALL OUTA_HERE ( 'Y' )
      ENDIF

! Sort arrays IDOF, SGRID, PMASS_VAL so that IDOF is in numerical order (G-set DOF order)

      CALL SORT_INT2_REAL1 ( SUBR_NAME, 'IDOF, SGRI, PMASS_VAL', NCMASS, IDOF, SGRID, PMASS_VAL )
      IF (DEBUG(182) > 0) CALL DEB_MGGS ( 2 )

! Formulate sparse matrix MGGS. Note that the MGGS matrix is diagonal since CMASS is attached to only 1 grid/scalar point.
! IDOF is sorted, so all of the masses at a DOF are consecutive. They are added to get the 1 term for that DOF

      KTERM_MGGS = 0
      I_MGGS(1) = 1
      J = 1
i_do2:DO I=1,NDOFG
         I_MGGS(I+1) = I_MGGS(I)
j_do2:   DO
            IF (J > NCMASS)   EXIT j_do2
            IF (IDOF(J) /= I) EXIT j_do2
            IF (I_MGGS(I+1) == I_MGGS(I)) THEN             ! 1st mass at this DOF
               I_MGGS(I+1)        = I_MGGS(I) + 1
               KTERM_MGGS         = KTERM_MGGS + 1
               IF (KTERM_MGGS > NTERM_MGGS) CALL ARRAY_SIZE_ERROR_1 ( SUBR_NAME, NTERM_MGGS, 'MGGS' )
               J_MGGS(KTERM_MGGS) = I                      ! Since MGGS is diagonal
               MGGS(KTERM_MGGS)   = PMASS_VAL(J)
            ELSE                                           ! Another mass at the same DOF
               MGGS(KTERM_MGGS)   = MGGS(KTERM_MGGS) + PMASS_VAL(J)
            ENDIF
            J = J + 1
         ENDDO j_do2
      ENDDO i_do2

      IF (DEBUG(182) > 0) CALL DEB_MGGS ( 3 )

! Reset NTERM_MGGS to what was counted above

      NTERM_MGGS = KTERM_MGGS



      RETURN

! **********************************************************************************************************************************
 1361 FORMAT(' *ERROR  1361: UNDEFINED ',A,I8,' ON ',A)

 1601 FORMAT(' *ERROR  1601: UNDEFINED SCALAR MASS PROPERTY ID = ',I8,' ON CMASS ID ',I8)

 1602 FORMAT(' *ERROR  1602: INVALID COMPONENT NUMBER = ',I8,' ON CMASS ID ',I8,'. FOR GRID OR SPOINT ',I8,                       &
                    ' THE COMPONENT MUST BE FROM 1 TO ',I2)

 9999 FORMAT(' PROCESSING TERMINATED DUE TO ABOVE ',I8,' ERRORS')


! ##################################################################################################################################

      CONTAINS

! ##################################################################################################################################

      SUBROUTINE DEB_MGGS ( WHAT )

      USE PENTIUM_II_KIND, ONLY       :  LONG, SPARSE_INDEX

      IMPLICIT NONE

      INTEGER(LONG), INTENT(IN)       :: WHAT              ! What to print on this call
      INTEGER(SPARSE_INDEX)           :: II                ! DO loop index

! **********************************************************************************************************************************
      IF (WHAT == 1) THEN
         WRITE(F06,1001)
         WRITE(F06,*) 'I, IDOF, SGRID, PMASS_ID before sorting IDOF, SGRID, PMASS_VAL on IDOF'
         DO II=1,NCMASS
            WRITE(F06,1002) II, IDOF(II), SGRID(II), PMASS_ID(II)
         ENDDO
         WRITE(F06,*)
      ENDIF

      IF (WHAT == 2) THEN
         WRITE(F06,*) 'I, IDOF(I), SGRID(I), PMASS_VAL(I) after  sort on IDOF'
         DO II=1,NCMASS
            WRITE(F06,2001) II, IDOF(II), SGRID(II), PMASS_VAL(II)
         ENDDO
         WRITE(F06,*)
      ENDIF

      IF (WHAT == 3) THEN
         WRITE(F06,*) ' Sparse arrays for MGGS'
         DO II=1,NDOFG+1
            WRITE(F06,3001) II, I_MGGS(II)
         ENDDO
         WRITE(F06,*)
         DO II=1,KTERM_MGGS
            WRITE(F06,3002) II, J_MGGS(II), MGGS(II)
         ENDDO
         WRITE(F06,*)
         WRITE(F06,3999)
      ENDIF

! **********************************************************************************************************************************
 1001 FORMAT(' __________________________________________________________________________________________________________________',&
             '_________________'                                                                                               ,//,&
             ' ::::::::::::::::::::::::::::::::::::START DEBUG(182) OUTPUT FROM SUBROUTINE MGGS_MASS_MATRIX::::::::::::::::::::::',&
              ':::::::::::::::::',/)

 1002 format(' In MGGS_MASS_MATRIX: I, IDOF(I), SGRID(I), PMASS_ID(I)  = ',4i8)

 2001 format(' In MGGS_MASS_MATRIX: I, IDOF(I), SGRID(I), PMASS_VAL(I) = ',3i8,1es14.6)

 3001 format(' In MGGS_MASS_MATRIX: I, I_MGGS(I)                       = ',2i8)

 3002 format(' In MGGS_MASS_MATRIX: I, J_MGGS(I), MGGS(I)              = ',2i8,1es14.6)

 3999 FORMAT(' ::::::::::::::::::::::::::::::::::::::::END DEBUG(15) OUTPUT FROM SUBROUTINE CONM2_PROC_1:::::::::::::::::::::::::',&
              ':::::::::::::::::'                                                                                               ,/,&
             ' __________________________________________________________________________________________________________________',&
             '_________________',/)

! **********************************************************************************************************************************

      END SUBROUTINE DEB_MGGS

      END SUBROUTINE MGGS_MASS_MATRIX


      SUBROUTINE SPARSE_MGG

! Add sparse arrays for concentrated masses (array MGGC), scalar masses (array MGGS) and element mass (array MGGE, assembled by subr
! EMP) to get the final sparse G-set mass matrix, MGG, which is written to file LINK1R

      USE PENTIUM_II_KIND, ONLY       :  BYTE, LONG, DOUBLE, SPARSE_INDEX
      USE IOUNT1, ONLY                :  ERR, F06, L1R, L1R_MSG, LINK1R, SC1, WRT_ERR
      USE SCONTR, ONLY                :  BLNK_SUB_NAM, FATAL_ERR, NCMASS, NDOFG, NGRID, NTERM_MGG, NTERM_MGGC, NTERM_MGGE,         &
                                         NTERM_MGGS, WARN_ERR
      USE TIMDAT, ONLY                :  TSEC
      USE DEBUG_PARAMETERS, ONLY      :  DEBUG
      USE CONSTANTS_1, ONLY           :  ZERO, ONE
      USE DOF_TABLES,ONLY             :  TDOF_ROW_START
      USE MODEL_STUF, ONLY            :  GRID_ID
      USE PARAMS, ONLY                :  PRTMASS, SUPINFO, WTMASS
      USE SPARSE_MATRICES, ONLY       :  I2_MGG, I_MGG, J_MGG, MGG, I_MGGC, J_MGGC, MGGC, I_MGGE, J_MGGE, MGGE,                    &
                                         I_MGGS, J_MGGS, MGGS,  SYM_MGGC, SYM_MGGE, SYM_MGGS
      USE SCRATCH_MATRICES, ONLY      :  I_CRS1, J_CRS1, CRS1

      USE FILE_LIFECYCLE, ONLY   :  OUTA_HERE
      USE FILE_LIFECYCLE, ONLY        :  FILE_CLOSE, FILE_OPEN
      USE DOF_ARRAY_INDEXING, ONLY    :  ARRAY_SIZE_ERROR_1, GET_ARRAY_ROW_NUM, GET_GRID_NUM_COMPS
      USE SPARSE_MATRIX_ALGEBRA, ONLY :  MATADD_SSS, MATADD_SSS_NTERM
      USE SCRATCH_MATRIX_LIFECYCLE, ONLY:  ALLOCATE_SCR_CRS_MAT, DEALLOCATE_SCR_MAT
      USE LINK1_WORKSPACE_LIFECYCLE, ONLY:  ALLOCATE_L1_MGG
      USE SPARSE_MATRIX_ALLOCATION, ONLY:  ALLOCATE_SPARSE_MAT
      USE MATRIX_FILE_IO, ONLY        :  WRITE_SPARSE_CRS, WRITE_MATRIX_COUNT
      USE LINK1_LOAD_SUPPORT, ONLY    :  GET_GRID_6X6_MASS

      IMPLICIT NONE

      CHARACTER(LEN=LEN(BLNK_SUB_NAM)):: SUBR_NAME = 'SPARSE_MGG'
      CHARACTER(  1*BYTE)             :: FOUND             ! 'Y' if there is a mass matrix for this grid and 'N' otherwise
      CHARACTER(LEN=LEN(SYM_MGGE))    :: SYM_CRS1          ! 'Y'/'N' Symmetry indicator for scratch matrix CRS1

      INTEGER(LONG)                   :: I,J,K             ! DO loop indices
      INTEGER(SPARSE_INDEX)           :: KT                ! Term index into MGG
      INTEGER(LONG)                   :: IERR              ! Local error count
      INTEGER(LONG)                   :: IGRID             ! Internal grid ID
      INTEGER(LONG)                   :: IK                ! Index for array I_MGGE
      INTEGER(LONG)                   :: MAX_NUM_IN_ROW    ! largest number of terms in any row of the MGG mass matrix
      INTEGER(SPARSE_INDEX)           :: NTERM_CRS1        ! Count of nonzero terms in matrix CRS1
      INTEGER(LONG)                   :: NUM_IN_ROW_I      ! Number of nonzero terms in a row of MGG
      INTEGER(LONG)                   :: NUM_COMPS         ! Number of displ components (1 for SPOINT, 6 for physical grid)
      INTEGER(SPARSE_INDEX)           :: NZERO             ! Count of zero terms removed from MGGE
      INTEGER(LONG)                   :: OUNT(2)           ! File units to write messages to. Input to subr UNFORMATTED_OPEN


      REAL(DOUBLE)                    :: GRID_MGG(6,6)     ! 6 x 6 mass matrix for a grid

      INTRINSIC                       :: DABS



! **********************************************************************************************************************************
! Remove the assembled MGGE terms that are exactly zero (from cancellation of element contributions). Element terms were already
! filtered at the element level (subr EMP).

      NUM_IN_ROW_I = 0
      CALL COMPACT_CSR ( 'MGGE', I_MGGE, J_MGGE, MGGE, ZERO, NZERO, NUM_IN_ROW_I, SUBR_NAME, ZEROS_ONLY=.TRUE. )
      NTERM_MGGE = NTERM_MGGE - NZERO

      WRITE(ERR,146) NTERM_MGGE
      IF (SUPINFO == 'N') THEN
         WRITE(F06,146) NTERM_MGGE
      ENDIF

! Open L1R to write mass.

      OUNT(1) = ERR
      OUNT(2) = F06
      CALL FILE_OPEN ( L1R, LINK1R, OUNT, 'REPLACE', L1R_MSG, 'WRITE_STIME', 'UNFORMATTED', 'WRITE', 'REWIND', 'Y', 'N' )

! *********************************************************************************************************************************
! Call subr to calc MGGS matrix of scalar masses

      IF (NCMASS > 0) THEN
         CALL MGGS_MASS_MATRIX
      ENDIF

! Add MGGC, MGGE and MGGS to get MGG. This is done in 2 steps: add MGGC and MGGE to get temporary CRS1 then add CRS1 to MGGS

!  (1) add MGGC and MGGE to get CRS1 (do not mult by WTMASS here)
!  --------------------------------------------------------------

      CALL MATADD_SSS_NTERM ( NDOFG, 'MGGC', NTERM_MGGC, I_MGGC, J_MGGC, SYM_MGGC, 'MGGE', NTERM_MGGE, I_MGGE, J_MGGE, SYM_MGGE,&
                                     'CRS1' , NTERM_CRS1 )

      CALL ALLOCATE_SCR_CRS_MAT ( 'CRS1', NDOFG, NTERM_CRS1, SUBR_NAME )

      CALL MATADD_SSS ( NDOFG, 'MGGC', NTERM_MGGC, I_MGGC, J_MGGC, MGGC, ONE, 'MGGE', NTERM_MGGE, I_MGGE, J_MGGE, MGGE,            &
                        ONE, 'CRS1', NTERM_CRS1, I_CRS1, J_CRS1, CRS1 )


!  (2) add CRS1 = MGGC + MGGE and MGGS to get CMGG (mult by WTMASS here)
!  ---------------------------------------------------------------------

      IF (NTERM_MGGS > 0) THEN

         SYM_CRS1 = SYM_MGGS
         CALL MATADD_SSS_NTERM ( NDOFG, 'CRS1', NTERM_CRS1, I_CRS1, J_CRS1, SYM_CRS1, 'MGGS', NTERM_MGGS, I_MGGS, J_MGGS, SYM_MGGS,&
                                        'MGG' , NTERM_MGG )

         CALL ALLOCATE_L1_MGG ( 'I2_MGG', SUBR_NAME )
         CALL ALLOCATE_SPARSE_MAT ( 'MGG', NDOFG, NTERM_MGG, SUBR_NAME )

         CALL MATADD_SSS ( NDOFG, 'CRS1', NTERM_CRS1, I_CRS1, J_CRS1, CRS1, WTMASS, 'MGGS', NTERM_MGGS, I_MGGS, J_MGGS, MGGS,      &
                           WTMASS, 'MGG', NTERM_MGG, I_MGG, J_MGG, MGG )

      ELSE

         NTERM_MGG = NTERM_CRS1
         CALL ALLOCATE_L1_MGG ( 'I2_MGG', SUBR_NAME )
         CALL ALLOCATE_SPARSE_MAT ( 'MGG', NDOFG, NTERM_MGG, SUBR_NAME )
         DO I=1,NDOFG+1
            I_MGG(I) = I_CRS1(I)
         ENDDO
         DO KT=1,NTERM_MGG
            J_MGG(KT) = J_CRS1(KT)
              MGG(KT) = WTMASS*CRS1(KT)
         ENDDO


      ENDIF

! Deallocate CRS1

      CALL DEALLOCATE_SCR_MAT ( 'CRS1' )

      IF (PRTMASS(1) >= 2) THEN
         IF (NTERM_MGG > 0) THEN
            IF (ALLOCATED(MGGC)) THEN
               CALL WRITE_SPARSE_CRS (  'Conc mass matrix, MGGC', 'G ', 'G ', NTERM_MGGC, NDOFG, I_MGGC, J_MGGC, MGGC )
            ENDIF
            IF (ALLOCATED(MGGE)) THEN
               CALL WRITE_SPARSE_CRS (  'Elem mass matrix, MGGE', 'G ', 'G ', NTERM_MGGE, NDOFG, I_MGGE, J_MGGE, MGGE )
            ENDIF
            IF (ALLOCATED(MGGS)) THEN
               CALL WRITE_SPARSE_CRS ('Scalar mass matrix, MGGS', 'G ', 'G ', NTERM_MGGS, NDOFG, I_MGGS, J_MGGS, MGGS )
            ENDIF
         ENDIF
      ENDIF

! *********************************************************************************************************************************
! Write row, col, value to L1R for matrix MGG

      KT = 0
      CALL WRITE_MATRIX_COUNT ( L1R, NTERM_MGG )
      IF (NTERM_MGG > 0) THEN
         DO I=1,NDOFG
            NUM_IN_ROW_I = INT(I_MGG(I+1) - I_MGG(I),LONG)
            DO J=1,NUM_IN_ROW_I
               KT = KT + 1
               IF (KT > NTERM_MGG)  CALL ARRAY_SIZE_ERROR_1 ( SUBR_NAME, KT, 'MGG' )
               I2_MGG(KT) = I
               WRITE(L1R) I2_MGG(KT), J_MGG(KT), MGG(KT)
            ENDDO
         ENDDO
      ENDIF

      CALL FILE_CLOSE ( L1R, LINK1R, 'KEEP' )

! Get stats on MGG to write to F06

      IF (NTERM_MGG > 0) THEN

         MAX_NUM_IN_ROW = 0
         DO I=1,NDOFG
            IK = INT(I_MGG(I+1) - I_MGG(I),LONG)
            IF (IK > MAX_NUM_IN_ROW) THEN
               MAX_NUM_IN_ROW = IK
            ENDIF
         ENDDO

         WRITE(ERR,147) NTERM_MGG
         WRITE(ERR,101) MAX_NUM_IN_ROW
         IF (SUPINFO == 'N') THEN
            WRITE(F06,147) NTERM_MGG
            WRITE(F06,101) MAX_NUM_IN_ROW
         ENDIF

      ENDIF

! Debug output (print grid 6x6 mass for every grid)

      IERR = 0
      IF (DEBUG(36) > 0) THEN
         WRITE(F06,1101)
         DO K=1,NGRID
            CALL GET_GRID_NUM_COMPS ( K, NUM_COMPS, SUBR_NAME )
            IF (NUM_COMPS == 6) THEN                       ! Only do output for actual grids, not SPOINT's
               CALL GET_ARRAY_ROW_NUM ( 'GRID_ID', SUBR_NAME, NGRID, GRID_ID, GRID_ID(K), IGRID )
               IF (IGRID == -1) THEN
                  IERR      = IERR + 1
                  FATAL_ERR = FATAL_ERR + 1
                  WRITE(ERR,1314) 'GRID ', GRID_ID(K), ' CANNOT PROCESS GRID FOR DEBUG(36) OUTPUT'
                  WRITE(F06,1314) 'GRID ', GRID_ID(K), ' CANNOT PROCESS GRID FOR DEBUG(36) OUTPUT'
               ENDIF
               CALL GET_GRID_6X6_MASS (  GRID_ID(K), IGRID, FOUND, GRID_MGG )
               WRITE(F06,1102) GRID_ID(K)
               DO I=1,3
                  WRITE(F06,1103) (GRID_MGG(I,J),J=1,6)
               ENDDO
               WRITE(F06,*)
               DO I=4,6
                  WRITE(F06,1103) (GRID_MGG(I,J),J=1,6)
               ENDDO
               WRITE(F06,*)
            ENDIF
         ENDDO
         WRITE(F06,1104)
      ENDIF



      RETURN

! **********************************************************************************************************************************
  146 FORMAT(' *INFORMATION: NUMBER OF NONZERO TERMS IN THE MGGE MASS MATRIX (ELEMS) IS             = ',I12,/)

  147 FORMAT(' *INFORMATION: NUMBER OF NONZERO TERMS IN THE MGG MASS MATRIX (ELEMS + CONM) IS       = ',I12,/)

  101 FORMAT(' *INFORMATION: MAX NUMBER OF NONZERO TERMS IN A ROW OF THE G-SET MASS MATRIX          = ',I12,/)

 1101 FORMAT(' ___________________________________________________________________________________________________________________'&
            ,'________________'                                                                                                ,//,&
             ' ::::::::::::::::::::::::::::::::::::::::START DEBUG(36) OUTPUT FROM SUBROUTINE SPARSE_MGG:::::::::::::::::::::::::',&
              ':::::::::::::::::',/)

 1102 FORMAT('6 x 6 mass matrix for grid ',I8,/,'-----------------------------------')

 1103 FORMAT(3(1ES14.6),2X,3(1ES14.6))

 1104 FORMAT(' :::::::::::::::::::::::::::::::::::::::::END DEBUG(36) OUTPUT FROM SUBROUTINE SPARSE_MGG::::::::::::::::::::::::::',&
             ':::::::::::::::::'                                                                                                ,/,&
             ' ___________________________________________________________________________________________________________________'&
            ,'________________',/)

 1314 FORMAT(' *ERROR  1314: UNDEFINED ',A,I8,A)

! **********************************************************************************************************************************

      END SUBROUTINE SPARSE_MGG

! ##################################################################################################################################

      SUBROUTINE FILTER_ELEM_MASS_MATRIX

! Removes roundoff-level terms from the current element mass matrix ME (after it has been transformed to global coords) using subr
! FILTER_MASS_MATRIX. This must be called identically by subr EMP_SYMBOLIC (which finds the pattern of MGGE) and subr EMP (which
! assembles it), so that every term EMP adds is in the pattern.

! ELAS and USERIN elements are not transformed, and USERIN mass is user-supplied, so their ME is not filtered here (callers only
! skip exact zeros).

      USE MODEL_STUF, ONLY            :  ELDOF, ME, TYPE
      USE SCONTR, ONLY                :  MELDOF

      IMPLICIT NONE

      INTEGER(LONG)                   :: DOF_TYPE(MELDOF)  ! DOF type of each row of ME

! **********************************************************************************************************************************
      IF ((TYPE(1:4) == 'ELAS') .OR. (TYPE == 'USERIN  ')) THEN
         RETURN
      ENDIF

      CALL GET_ELEM_MASS_DOF_TYPES ( DOF_TYPE )
      CALL FILTER_MASS_MATRIX ( ELDOF, DOF_TYPE, ME )

      RETURN

      END SUBROUTINE FILTER_ELEM_MASS_MATRIX

! ##################################################################################################################################

      SUBROUTINE GET_ELEM_MASS_DOF_TYPES ( DOF_TYPE )

! Sets the DOF type (translational, rotational or scalar) of each of the ELDOF DOF's of the current element, in the same order as
! the rows of ME. Uses the number of components of each of the element's grids, in the same way that ELDOF itself is calculated (see
! EMG/EMG1/ELEMENT_DATA_GATHERING.f03).

      USE MODEL_STUF, ONLY            :  BGRID, ELGP
      USE DOF_ARRAY_INDEXING, ONLY    :  GET_GRID_NUM_COMPS

      IMPLICIT NONE

      CHARACTER(LEN=*), PARAMETER     :: SUBR_NAME = 'GET_ELEM_MASS_DOF_TYPES'

      INTEGER(LONG), INTENT(OUT)      :: DOF_TYPE(:)       ! DOF type of each element DOF
      INTEGER(LONG)                   :: I,J               ! DO loop indices
      INTEGER(LONG)                   :: K                 ! Element DOF number
      INTEGER(LONG)                   :: NUM_COMPS         ! 6 if a grid is a physical grid, 1 if a scalar point

! **********************************************************************************************************************************
      K = 0
      DO I=1,ELGP
         CALL GET_GRID_NUM_COMPS ( BGRID(I), NUM_COMPS, SUBR_NAME )
         DO J=1,NUM_COMPS
            K = K + 1
            IF      (NUM_COMPS == 1) THEN
               DOF_TYPE(K) = MASS_DOF_SCALAR
            ELSE IF (J <= 3) THEN
               DOF_TYPE(K) = MASS_DOF_TRAN
            ELSE
               DOF_TYPE(K) = MASS_DOF_ROT
            ENDIF
         ENDDO
      ENDDO

      RETURN

      END SUBROUTINE GET_ELEM_MASS_DOF_TYPES

! ##################################################################################################################################

      SUBROUTINE FILTER_MASS_MATRIX ( N, DOF_TYPE, A )

! Removes roundoff-level terms from a small symmetric mass matrix A (an element mass matrix, or the 6 x 6 CONM2 mass matrix for a
! grid) by setting them to exactly zero. The tests are relative to the matrix's own diagonal terms, so the result does not depend on
! the unit system (or on WTMASS):

!   (1) A diagonal term A(i,i) is set to zero if |A(i,i)| < TOL*DMAX(t), where DMAX(t) is the largest |A(k,k)| over the DOF's k that
!       have the same type t as DOF i (translational, rotational or scalar). Each type has its own scale since the types have
!       different units (e.g. kg vs kg-m^2), whose ratio depends on the length unit and section size.

!   (2) An off-diagonal term A(i,j) is set to zero if either diagonal term A(i,i) or A(j,j) is zero (after test 1), or if
!       |A(i,j)| < TOL*SQRT(|A(i,i)|*|A(j,j)|). A valid (positive semi-definite) mass matrix has |A(i,j)| <= SQRT(A(i,i)*A(j,j)),
!       and a zero diagonal term requires the whole row and column to be zero, so any term remaining there is roundoff.

! TOL = MASS_FILTER_TOL (a multiple of the machine precision, independent of PARAM EPSIL)

      USE CONSTANTS_1, ONLY           :  ZERO

      IMPLICIT NONE

      INTEGER(LONG), INTENT(IN)       :: N                 ! Number of rows/cols of A to process
      INTEGER(LONG), INTENT(IN)       :: DOF_TYPE(:)       ! DOF type of each row of A (MASS_DOF_TRAN/ROT/SCALAR)
      INTEGER(LONG)                   :: I,J               ! DO loop indices

      REAL(DOUBLE), INTENT(INOUT)     :: A(:,:)            ! Mass matrix to filter (rows/cols 1 to N are processed)
      REAL(DOUBLE)                    :: DMAX(MASS_DOF_NTYPES)
!                                                            Largest |diagonal term| for each DOF type
      REAL(DOUBLE)                    :: SQRT_DIAG(N)      ! SQRT(|A(i,i)|) after test 1
      REAL(DOUBLE)                    :: TOL               ! Relative tolerance

      INTRINSIC                       :: DABS, DSQRT, MAX

! **********************************************************************************************************************************
      TOL = MASS_FILTER_TOL

! Test 1: diagonal terms, relative to the largest diagonal term of the same DOF type

      DMAX(:) = ZERO
      DO I=1,N
         DMAX(DOF_TYPE(I)) = MAX( DMAX(DOF_TYPE(I)), DABS(A(I,I)) )
      ENDDO

      DO I=1,N
         IF (DABS(A(I,I)) < TOL*DMAX(DOF_TYPE(I))) THEN
            A(I,I) = ZERO
         ENDIF
         SQRT_DIAG(I) = DSQRT(DABS(A(I,I)))                ! Product of square roots avoids over/underflow of A(i,i)*A(j,j)
      ENDDO

! Test 2: off-diagonal terms, relative to the (filtered) diagonal terms in their row and column

      DO I=1,N
         DO J=1,N
            IF (I == J) CYCLE
            IF ((SQRT_DIAG(I) == ZERO) .OR. (SQRT_DIAG(J) == ZERO)) THEN
               A(I,J) = ZERO
            ELSE IF (DABS(A(I,J)) < TOL*SQRT_DIAG(I)*SQRT_DIAG(J)) THEN
               A(I,J) = ZERO
            ENDIF
         ENDDO
      ENDDO

      RETURN

      END SUBROUTINE FILTER_MASS_MATRIX

   END MODULE MASS_MATRIX_ASSEMBLY
