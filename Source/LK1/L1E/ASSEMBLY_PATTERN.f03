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

   MODULE ASSEMBLY_PATTERN

! Utilities for assembling G-set matrices (stiffness, mass) directly in compressed row storage (CRS). The exact pattern of the
! assembled matrix is first found from the element matrices (a symbolic pass) and accumulated per pair of grids as a 6x6 bit mask of
! components, which needs much less memory than accumulating the terms themselves. The CRS arrays are then allocated with that
! pattern (sorted col numbers in each row) and the element terms are added into their slots, found with function CSR_SLOT.

   USE PENTIUM_II_KIND, ONLY       :  LONG, DOUBLE, DBL_LONG, SPARSE_INDEX

   IMPLICIT NONE

   PRIVATE

   PUBLIC :: GRID_PAIR_PATTERN, PATTERN_INIT, PATTERN_ADD_ELEM, PATTERN_NTERM, PATTERN_FILL, PATTERN_FREE
   PUBLIC :: CSR_SLOT, COMPACT_CSR, DROP_TERM

   TYPE GRID_PAIR_PATTERN
      INTEGER(LONG)                      :: G_SET_COL_NUM  ! Col no. in array TDOF where G-set DOF's are kept
      INTEGER(SPARSE_INDEX)              :: NPAIR = 0      ! Number of grid pairs
      INTEGER(LONG), ALLOCATABLE         :: GBASE(:)       ! First G-set DOF of each internal grid
      INTEGER(LONG), ALLOCATABLE         :: GNC(:)         ! Number of components of each internal grid
      INTEGER(LONG), ALLOCATABLE         :: GCOL(:)        ! Col grid of each grid pair
      INTEGER(SPARSE_INDEX), ALLOCATABLE :: GHEAD(:)       ! First grid pair of each row grid (0 if none)
      INTEGER(SPARSE_INDEX), ALLOCATABLE :: GNEXT(:)       ! Next grid pair with the same row grid (0 at the end)
      INTEGER(DBL_LONG), ALLOCATABLE     :: GMASK(:)       ! Bit 6*(CR-1)+CC-1 is set when term (CR,CC) of a grid pair exists
   END TYPE GRID_PAIR_PATTERN

   CONTAINS

! ##################################################################################################################################

      LOGICAL FUNCTION DROP_TERM ( VAL, EPS1, ZEROS_ONLY )

! Whether an element or assembled term is left out of a matrix: below EPS1 in magnitude, or exactly zero if ZEROS_ONLY

      USE CONSTANTS_1, ONLY           :  ZERO

      IMPLICIT NONE

      REAL(DOUBLE), INTENT(IN)        :: VAL, EPS1
      LOGICAL     , INTENT(IN)        :: ZEROS_ONLY

      IF (ZEROS_ONLY) THEN
         DROP_TERM = (VAL == ZERO)
      ELSE
         DROP_TERM = (DABS(VAL) < EPS1)
      ENDIF

      END FUNCTION DROP_TERM

! ##################################################################################################################################

      SUBROUTINE PATTERN_INIT ( PAT )

! Sets up an empty grid pair pattern for the current G-set DOF numbering

      USE SCONTR, ONLY                :  NGRID
      USE DOF_TABLES, ONLY            :  TDOF, TDOF_ROW_START
      USE DOF_ARRAY_INDEXING, ONLY    :  GET_GRID_NUM_COMPS
      USE DOF_NUMBERING, ONLY         :  TDOF_COL_NUM

      IMPLICIT NONE

      TYPE(GRID_PAIR_PATTERN), INTENT(INOUT) :: PAT
      INTEGER(LONG)                          :: IGRID      ! Internal grid ID
      INTEGER(LONG)                          :: NINIT      ! Initial size of the grid pair lists

      CALL PATTERN_FREE ( PAT )
      CALL TDOF_COL_NUM ( 'G ', PAT%G_SET_COL_NUM )
      ALLOCATE ( PAT%GBASE(NGRID), PAT%GNC(NGRID), PAT%GHEAD(NGRID) )
      DO IGRID=1,NGRID
         CALL GET_GRID_NUM_COMPS ( IGRID, PAT%GNC(IGRID), 'PATTERN_INIT' )
         PAT%GBASE(IGRID) = TDOF(TDOF_ROW_START(IGRID),PAT%G_SET_COL_NUM)
         PAT%GHEAD(IGRID) = 0
      ENDDO

      NINIT = MAX(1024,8*NGRID)
      ALLOCATE ( PAT%GCOL(NINIT), PAT%GNEXT(NINIT), PAT%GMASK(NINIT) )
      PAT%NPAIR = 0

      END SUBROUTINE PATTERN_INIT

! ##################################################################################################################################

      SUBROUTINE PATTERN_ADD_ELEM ( PAT, EM, EPS1, ZEROS_ONLY )

! Adds the terms of the current element's matrix EM (already transformed to global coords at the grids) to the pattern. Terms for
! which function DROP_TERM is true are skipped, and with PARAM SPARSTOR = SYM only terms on and above the diagonal are kept, flipped
! as the numeric assembly does.

      USE IOUNT1, ONLY                :  ERR, F06
      USE SCONTR, ONLY                :  FATAL_ERR, MELDOF, MELGP, NGRID
      USE PARAMS, ONLY                :  SPARSTOR
      USE DOF_TABLES, ONLY            :  TDOF, TDOF_ROW_START
      USE MODEL_STUF, ONLY            :  AGRID, ELDOF, ELGP, GRID_ID
      USE DOF_ARRAY_INDEXING, ONLY    :  GET_ARRAY_ROW_NUM
      USE FILE_LIFECYCLE, ONLY        :  OUTA_HERE

      IMPLICIT NONE

      TYPE(GRID_PAIR_PATTERN), INTENT(INOUT) :: PAT
      REAL(DOUBLE)           , INTENT(IN)    :: EM(:,:)    ! Element matrix
      REAL(DOUBLE)           , INTENT(IN)    :: EPS1       ! Terms below this magnitude are skipped (unless ZEROS_ONLY)
      LOGICAL                , INTENT(IN)    :: ZEROS_ONLY ! Skip only exact zeros

      INTEGER(LONG)                          :: A, B       ! Local (element) grid indices
      INTEGER(LONG)                          :: CR, CC     ! Components of the row and col DOF of a term
      INTEGER(LONG)                          :: IDUM       ! Dummy variable used when flipping row/col
      INTEGER(LONG)                          :: IGRID      ! Internal grid ID
      INTEGER(LONG)                          :: J, K, NN   ! Indices
      INTEGER(LONG)                          :: KSTART     ! First col of EM processed for a row (SPARSTOR)
      INTEGER(LONG)                          :: EDOF(MELDOF)! G-set DOF's of the elem
      INTEGER(LONG)                          :: LJ(MELDOF) ! Local grid index of each elem DOF
      INTEGER(LONG)                          :: LC(MELDOF) ! Component of each elem DOF
      INTEGER(LONG)                          :: LGID(MELGP)! Internal grid ID of each local grid
      INTEGER(DBL_LONG)                      :: LMASK(MELGP,MELGP) ! Masks of the local grid pairs of an elem

      NN = 0
      DO A=1,ELGP
         CALL GET_ARRAY_ROW_NUM ( 'GRID_ID', 'PATTERN_ADD_ELEM', NGRID, GRID_ID, AGRID(A), IGRID )
         LGID(A) = IGRID
         DO K=1,PAT%GNC(IGRID)
            NN = NN + 1
            LJ(NN)   = A
            LC(NN)   = K
            EDOF(NN) = TDOF(TDOF_ROW_START(IGRID)+K-1,PAT%G_SET_COL_NUM)
            IF (EDOF(NN) /= PAT%GBASE(IGRID)+K-1) THEN
               WRITE(ERR,1) AGRID(A)
               WRITE(F06,1) AGRID(A)
               FATAL_ERR = FATAL_ERR + 1
               CALL OUTA_HERE ( 'Y' )
            ENDIF
         ENDDO
      ENDDO

      LMASK(1:ELGP,1:ELGP) = 0
      DO J=1,ELDOF
         IF (SPARSTOR == 'SYM') THEN
            KSTART = J
         ELSE
            KSTART = 1
         ENDIF
         DO K=KSTART,ELDOF
            IF (DROP_TERM(EM(J,K), EPS1, ZEROS_ONLY)) CYCLE
            A  = LJ(J)   ;   CR = LC(J)
            B  = LJ(K)   ;   CC = LC(K)
            IF ((SPARSTOR == 'SYM') .AND. (EDOF(K) < EDOF(J))) THEN
               IDUM = A    ;   A  = B    ;   B  = IDUM
               IDUM = CR   ;   CR = CC   ;   CC = IDUM
            ENDIF
            LMASK(A,B) = IBSET(LMASK(A,B), 6*(CR-1)+CC-1)
         ENDDO
      ENDDO

      DO B=1,ELGP
         DO A=1,ELGP
            IF (LMASK(A,B) /= 0) CALL ADD_GRID_PAIR ( PAT, LGID(A), LGID(B), LMASK(A,B) )
         ENDDO
      ENDDO

    1 FORMAT(' *ERROR: PROGRAMMING ERROR IN SUBROUTINE PATTERN_ADD_ELEM: G-SET DOFS OF GRID ',I0,' ARE NOT CONTIGUOUS')

      END SUBROUTINE PATTERN_ADD_ELEM

! ##################################################################################################################################

      SUBROUTINE ADD_GRID_PAIR ( PAT, GR, GC, MASK )

! Merges MASK into the grid pair (GR,GC), adding the pair if it does not exist yet

      IMPLICIT NONE

      TYPE(GRID_PAIR_PATTERN), INTENT(INOUT) :: PAT
      INTEGER(LONG)    , INTENT(IN)   :: GR, GC            ! Row and col internal grid IDs
      INTEGER(DBL_LONG), INTENT(IN)   :: MASK              ! Component mask to merge
      INTEGER(SPARSE_INDEX)           :: Q                 ! Index into the grid pair lists
      INTEGER(SPARSE_INDEX)           :: NPAIR             ! Number of grid pairs
      INTEGER(SPARSE_INDEX)           :: NEW_SIZE          ! Grown size of the grid pair lists
      INTEGER(LONG), ALLOCATABLE      :: NEW_COL(:)
      INTEGER(SPARSE_INDEX), ALLOCATABLE :: NEW_NEXT(:)
      INTEGER(DBL_LONG), ALLOCATABLE  :: NEW_MASK(:)

      Q = PAT%GHEAD(GR)
      DO WHILE (Q /= 0)
         IF (PAT%GCOL(Q) == GC) THEN
            PAT%GMASK(Q) = IOR(PAT%GMASK(Q), MASK)
            RETURN
         ENDIF
         Q = PAT%GNEXT(Q)
      ENDDO

      NPAIR = PAT%NPAIR
      IF (NPAIR == SIZE(PAT%GCOL,KIND=SPARSE_INDEX)) THEN
         NEW_SIZE = NPAIR + MAX(NPAIR/2, 1_SPARSE_INDEX)
         ALLOCATE ( NEW_COL(NEW_SIZE) )
         NEW_COL(1:NPAIR) = PAT%GCOL
         CALL MOVE_ALLOC ( NEW_COL, PAT%GCOL )
         ALLOCATE ( NEW_NEXT(NEW_SIZE) )
         NEW_NEXT(1:NPAIR) = PAT%GNEXT
         CALL MOVE_ALLOC ( NEW_NEXT, PAT%GNEXT )
         ALLOCATE ( NEW_MASK(NEW_SIZE) )
         NEW_MASK(1:NPAIR) = PAT%GMASK
         CALL MOVE_ALLOC ( NEW_MASK, PAT%GMASK )
      ENDIF

      NPAIR            = NPAIR + 1
      PAT%NPAIR        = NPAIR
      PAT%GCOL(NPAIR)  = GC
      PAT%GMASK(NPAIR) = MASK
      PAT%GNEXT(NPAIR) = PAT%GHEAD(GR)
      PAT%GHEAD(GR)    = NPAIR

      END SUBROUTINE ADD_GRID_PAIR

! ##################################################################################################################################

      FUNCTION PATTERN_NTERM ( PAT, WHAT ) RESULT ( NTERM )

! Number of terms in the pattern. Quits if it does not fit in the CRS index kind of this build.

      USE IOUNT1, ONLY                :  ERR, F06
      USE SCONTR, ONLY                :  FATAL_ERR
      USE FILE_LIFECYCLE, ONLY        :  OUTA_HERE

      IMPLICIT NONE

      TYPE(GRID_PAIR_PATTERN), INTENT(IN) :: PAT
      CHARACTER(LEN=*)       , INTENT(IN) :: WHAT          ! Kind of matrix, for the error message
      INTEGER(SPARSE_INDEX)               :: NTERM
      INTEGER(SPARSE_INDEX)               :: P
      INTEGER(DBL_LONG)                   :: TOTAL         ! Number of terms, counted without overflow

      TOTAL = 0
      DO P=1,PAT%NPAIR
         TOTAL = TOTAL + POPCNT(PAT%GMASK(P))
      ENDDO
      IF (TOTAL > INT(HUGE(0_SPARSE_INDEX),DBL_LONG) - 1) THEN
         WRITE(ERR,1) WHAT, TOTAL, HUGE(0_SPARSE_INDEX) - 1
         WRITE(F06,1) WHAT, TOTAL, HUGE(0_SPARSE_INDEX) - 1
         FATAL_ERR = FATAL_ERR + 1
         CALL OUTA_HERE ( 'Y' )
      ENDIF
      NTERM = INT(TOTAL,SPARSE_INDEX)

    1 FORMAT(' *ERROR: THE G-SET ',A,' MATRIX HAS ',I0,' TERMS. THE LIMIT FOR THIS BUILD IS ',I0)

      END FUNCTION PATTERN_NTERM

! ##################################################################################################################################

      SUBROUTINE PATTERN_FILL ( PAT, IA, JA )

! Expands the grid pair masks into CRS row offsets and sorted col numbers. IA must have NDOFG+1 entries and JA PATTERN_NTERM entries.

      USE SCONTR, ONLY                :  NDOFG, NGRID

      IMPLICIT NONE

      TYPE(GRID_PAIR_PATTERN), INTENT(IN)  :: PAT
      INTEGER(SPARSE_INDEX)  , INTENT(INOUT) :: IA(:)      ! Row offsets
      INTEGER(LONG)          , INTENT(INOUT) :: JA(:)      ! Col numbers

      INTEGER(LONG)                        :: CR, CC       ! Components of the row and col DOF of a term
      INTEGER(LONG)                        :: IGRID        ! Internal grid ID
      INTEGER(LONG)                        :: KEY          ! Insertion sort key
      INTEGER(LONG)                        :: M, N         ! Indices
      INTEGER(LONG)                        :: NNB          ! Number of grids connected to a grid
      INTEGER(LONG)                        :: ROW          ! A G-set DOF
      INTEGER(SPARSE_INDEX)                :: P, POS       ! Indices into the grid pair lists and the CRS arrays
      INTEGER(DBL_LONG)                    :: BITS         ! Mask bits for one row component
      INTEGER(DBL_LONG)                    :: MSK          ! Insertion sort payload
      INTEGER(LONG), ALLOCATABLE           :: NB_KEY(:)    ! First G-set DOF of the col grids of one row grid
      INTEGER(DBL_LONG), ALLOCATABLE       :: NB_MASK(:)   ! Masks of the col grids of one row grid

      IA(1) = 1
      IA(2:NDOFG+1) = 0
      DO IGRID=1,NGRID
         P = PAT%GHEAD(IGRID)
         DO WHILE (P /= 0)
            DO CR=1,PAT%GNC(IGRID)
               ROW = PAT%GBASE(IGRID) + CR - 1
               IA(ROW+1) = IA(ROW+1) + POPCNT(IAND(SHIFTR(PAT%GMASK(P),6*(CR-1)),63_DBL_LONG))
            ENDDO
            P = PAT%GNEXT(P)
         ENDDO
      ENDDO
      DO ROW=1,NDOFG
         IA(ROW+1) = IA(ROW) + IA(ROW+1)
      ENDDO

      ALLOCATE ( NB_KEY(64), NB_MASK(64) )
      DO IGRID=1,NGRID
         NNB = 0
         P = PAT%GHEAD(IGRID)
         DO WHILE (P /= 0)
            IF (NNB == SIZE(NB_KEY)) CALL GROW_NB
            NNB = NNB + 1
            NB_KEY(NNB)  = PAT%GBASE(PAT%GCOL(P))
            NB_MASK(NNB) = PAT%GMASK(P)
            P = PAT%GNEXT(P)
         ENDDO

         DO N=2,NNB                                        ! Insertion sort of the col grids by first G-set DOF
            KEY = NB_KEY(N)
            MSK = NB_MASK(N)
            M = N - 1
            DO WHILE (M >= 1)
               IF (NB_KEY(M) <= KEY) EXIT
               NB_KEY(M+1)  = NB_KEY(M)
               NB_MASK(M+1) = NB_MASK(M)
               M = M - 1
            ENDDO
            NB_KEY(M+1)  = KEY
            NB_MASK(M+1) = MSK
         ENDDO

         DO CR=1,PAT%GNC(IGRID)
            ROW = PAT%GBASE(IGRID) + CR - 1
            POS = IA(ROW)
            DO N=1,NNB
               BITS = IAND(SHIFTR(NB_MASK(N),6*(CR-1)),63_DBL_LONG)
               DO CC=1,6
                  IF (BTEST(BITS,CC-1)) THEN
                     JA(POS) = NB_KEY(N) + CC - 1
                     POS = POS + 1
                  ENDIF
               ENDDO
            ENDDO
         ENDDO
      ENDDO

      CONTAINS

      SUBROUTINE GROW_NB

      INTEGER(LONG), ALLOCATABLE      :: NEW_KEY(:)
      INTEGER(DBL_LONG), ALLOCATABLE  :: NEW_MASK(:)

      ALLOCATE ( NEW_KEY(2*SIZE(NB_KEY)), NEW_MASK(2*SIZE(NB_KEY)) )
      NEW_KEY(1:SIZE(NB_KEY))   = NB_KEY
      NEW_MASK(1:SIZE(NB_MASK)) = NB_MASK
      CALL MOVE_ALLOC ( NEW_KEY, NB_KEY )
      CALL MOVE_ALLOC ( NEW_MASK, NB_MASK )

      END SUBROUTINE GROW_NB

      END SUBROUTINE PATTERN_FILL

! ##################################################################################################################################

      SUBROUTINE PATTERN_FREE ( PAT )

      IMPLICIT NONE

      TYPE(GRID_PAIR_PATTERN), INTENT(INOUT) :: PAT

      IF (ALLOCATED(PAT%GBASE)) DEALLOCATE ( PAT%GBASE )
      IF (ALLOCATED(PAT%GNC  )) DEALLOCATE ( PAT%GNC   )
      IF (ALLOCATED(PAT%GHEAD)) DEALLOCATE ( PAT%GHEAD )
      IF (ALLOCATED(PAT%GCOL )) DEALLOCATE ( PAT%GCOL  )
      IF (ALLOCATED(PAT%GNEXT)) DEALLOCATE ( PAT%GNEXT )
      IF (ALLOCATED(PAT%GMASK)) DEALLOCATE ( PAT%GMASK )
      PAT%NPAIR = 0

      END SUBROUTINE PATTERN_FREE

! ##################################################################################################################################

      FUNCTION CSR_SLOT ( IA, JA, ROW, COL ) RESULT ( POS )

! Finds the slot of term (ROW,COL) in CRS arrays whose rows have sorted col numbers. The term must be in the pattern.

      USE IOUNT1, ONLY                :  ERR, F06
      USE SCONTR, ONLY                :  FATAL_ERR
      USE FILE_LIFECYCLE, ONLY        :  OUTA_HERE

      IMPLICIT NONE

      INTEGER(SPARSE_INDEX), INTENT(IN) :: IA(:)           ! Row offsets
      INTEGER(LONG)        , INTENT(IN) :: JA(:)           ! Col numbers
      INTEGER(LONG)        , INTENT(IN) :: ROW, COL        ! Term to find
      INTEGER(SPARSE_INDEX)             :: POS             ! Slot of the term
      INTEGER(SPARSE_INDEX)             :: LO, HI          ! Search bounds

      LO = IA(ROW)
      HI = IA(ROW+1) - 1
      DO WHILE (LO <= HI)
         POS = LO + (HI - LO)/2
         IF      (JA(POS) < COL) THEN
            LO = POS + 1
         ELSE IF (JA(POS) > COL) THEN
            HI = POS - 1
         ELSE
            RETURN
         ENDIF
      ENDDO

      WRITE(ERR,1) ROW, COL
      WRITE(F06,1) ROW, COL
      FATAL_ERR = FATAL_ERR + 1
      CALL OUTA_HERE ( 'Y' )
      POS = 0

    1 FORMAT(' *ERROR: PROGRAMMING ERROR IN SUBROUTINE CSR_SLOT: TERM (',I0,',',I0,') IS NOT IN THE ASSEMBLED PATTERN')

      END FUNCTION CSR_SLOT

! ##################################################################################################################################

      SUBROUTINE COMPACT_CSR ( NAME, IA, JA, VA, EPS1, NZERO, NUM_MAX, CALLING_SUBR, ZEROS_ONLY )

! Removes the terms for which function DROP_TERM is true from CRS arrays in place, then shrinks JA and VA to the retained size.
! NUM_MAX is raised to the largest number of retained terms in a row.

      USE IOUNT1, ONLY                :  ERR, F06
      USE SCONTR, ONLY                :  FATAL_ERR, NDOFG
      USE CONSTANTS_1, ONLY           :  ONEPP6, ZERO
      USE DIAGNOSTICS_MEMORY_REPORTING, ONLY:  ALLOCATED_MEMORY
      USE FILE_LIFECYCLE, ONLY        :  OUTA_HERE

      IMPLICIT NONE

      CHARACTER(LEN=*)     , INTENT(IN)    :: NAME         ! Name of the matrix
      CHARACTER(LEN=*)     , INTENT(IN)    :: CALLING_SUBR ! Name of the calling subr
      INTEGER(SPARSE_INDEX), INTENT(INOUT) :: IA(:)        ! Row offsets
      INTEGER(LONG)        , ALLOCATABLE, INTENT(INOUT) :: JA(:)  ! Col numbers
      REAL(DOUBLE)         , ALLOCATABLE, INTENT(INOUT) :: VA(:)  ! Values
      REAL(DOUBLE)         , INTENT(IN)    :: EPS1         ! A small number to compare real zero
      INTEGER(SPARSE_INDEX), INTENT(OUT)   :: NZERO        ! Number of terms removed
      INTEGER(LONG)        , INTENT(INOUT) :: NUM_MAX      ! Largest number of terms in a row
      LOGICAL, OPTIONAL    , INTENT(IN)    :: ZEROS_ONLY   ! Remove only exact zeros (default .FALSE.)

      LOGICAL                              :: ZONLY
      INTEGER(LONG)                        :: R            ! Row number
      INTEGER(LONG)                        :: IERR         ! STAT of ALLOCATE
      INTEGER(SPARSE_INDEX)                :: P, Q         ! Old and new slots
      INTEGER(SPARSE_INDEX)                :: OLD_START    ! Old start of the current row
      INTEGER(SPARSE_INDEX)                :: NKEEP        ! Number of retained terms
      INTEGER(LONG)        , ALLOCATABLE   :: NEW_JA(:)
      REAL(DOUBLE)         , ALLOCATABLE   :: NEW_VA(:)
      REAL(DOUBLE)                         :: MB, CURRENT_MB

      ZONLY = .FALSE.
      IF (PRESENT(ZEROS_ONLY)) ZONLY = ZEROS_ONLY

      Q = 1
      OLD_START = IA(1)
      DO R=1,NDOFG
         P = OLD_START
         OLD_START = IA(R+1)
         IA(R) = Q
         DO P=P,OLD_START-1
            IF (.NOT. DROP_TERM(VA(P), EPS1, ZONLY)) THEN
               JA(Q) = JA(P)
               VA(Q) = VA(P)
               Q = Q + 1
            ENDIF
         ENDDO
         NUM_MAX = MAX(NUM_MAX, INT(Q - IA(R),LONG))
      ENDDO
      IA(NDOFG+1) = Q
      NKEEP = Q - 1
      NZERO = (OLD_START - 1) - NKEEP

      IF (SIZE(VA,KIND=SPARSE_INDEX) > MAX(NKEEP,1_SPARSE_INDEX)) THEN
         ALLOCATE ( NEW_JA(MAX(NKEEP,1_SPARSE_INDEX)), STAT=IERR )
         IF (IERR /= 0) CALL ALLOC_FAIL
         NEW_JA(1:NKEEP) = JA(1:NKEEP)
         CALL MOVE_ALLOC ( NEW_JA, JA )
         ALLOCATE ( NEW_VA(MAX(NKEEP,1_SPARSE_INDEX)), STAT=IERR )
         IF (IERR /= 0) CALL ALLOC_FAIL
         NEW_VA(1:NKEEP) = VA(1:NKEEP)
         CALL MOVE_ALLOC ( NEW_VA, VA )
         MB = (REAL(STORAGE_SIZE(IA)/8,DOUBLE)*REAL(NDOFG+1,DOUBLE)                                                                &
            +  REAL(STORAGE_SIZE(JA)/8 + STORAGE_SIZE(VA)/8,DOUBLE)*REAL(MAX(NKEEP,1_SPARSE_INDEX),DOUBLE))/ONEPP6
         CALL ALLOCATED_MEMORY ( NAME, ZERO, 'DEALLOC', 'Y', CURRENT_MB, CALLING_SUBR )
         CALL ALLOCATED_MEMORY ( NAME, MB  , 'ALLOC'  , 'Y', CURRENT_MB, CALLING_SUBR )
      ENDIF

      CONTAINS

      SUBROUTINE ALLOC_FAIL
      WRITE(ERR,'(A,A,A,I0,A,A,A,I0,A)') ' *ERROR: CANNOT SHRINK ', NAME, ' TO ', NKEEP, ' TERMS IN ', TRIM(CALLING_SUBR), &
                                        ' (STAT=', IERR, ')'
      WRITE(F06,'(A,A,A,I0,A,A,A,I0,A)') ' *ERROR: CANNOT SHRINK ', NAME, ' TO ', NKEEP, ' TERMS IN ', TRIM(CALLING_SUBR), &
                                        ' (STAT=', IERR, ')'
      FATAL_ERR = FATAL_ERR + 1
      CALL OUTA_HERE ( 'Y' )
      END SUBROUTINE ALLOC_FAIL

      END SUBROUTINE COMPACT_CSR

   END MODULE ASSEMBLY_PATTERN
