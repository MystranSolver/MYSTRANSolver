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

   MODULE OP2_SOLID_MERGE

! One OP2 stress (or strain) block per solid family, as in MSC Nastran.

! MYSTRAN recovers solid results one MYSTRAN element type at a time: HEXA8 then HEXA20, PENTA6 then PENTA15, TETRA4 then TETRA10.
! In the OP2 a first and a second order solid have the same element type (67 CHEXA, 68 CPENTA, 39 CTETRA) and the same record, so
! writing them as they come gives 2 blocks with identical headers. MSC writes 1 block per type with the elements in ID order, and
! a reader (pyNastran) takes a second identical block for something else and fails.

! So the element records of the solids are not written to the OP2 directly:

!    1) SOLID_STAGE_OPEN gives the calling subr a scratch unit. It writes the records there with the same WRITE statement
!       it would use for the OP2
!    2) SOLID_STAGE_CLOSE reads them back and merges them, in element ID order, with what is already held for that type
!    3) SOLID_STAGE_FLUSH writes one block per type (table header, then the records) to the OP2. It is called when all
!       element types of a subcase (or mode) have been processed, before the table is closed

   USE PENTIUM_II_KIND, ONLY       :  BYTE, LONG, DOUBLE

   IMPLICIT NONE

   PRIVATE

   PUBLIC :: SOLID_STAGE_OPEN, SOLID_STAGE_CLOSE, SOLID_STAGE_FLUSH

   INTEGER(LONG), PARAMETER        :: NFAM          = 3                   ! Number of solid families
   INTEGER(LONG), PARAMETER        :: FAM_TYPE(NFAM) = (/ 39, 67, 68 /)   ! Their MSC element types: CTETRA, CHEXA, CPENTA

   TYPE STAGED_BLOCK
      INTEGER(LONG), ALLOCATABLE   :: WORDS(:)             ! The element records held, one after the other, in element ID order
      INTEGER(LONG)                :: NELEM       = 0      ! Number of element records held
      INTEGER(LONG)                :: NUM_WIDE    = 0      ! Words per element record
      INTEGER(LONG)                :: ISUBCASE    = 0      ! Data for the table header
      INTEGER(LONG)                :: DEVICE_CODE = 0
      INTEGER(LONG)                :: STRESS_CODE = 0
      INTEGER(LONG)                :: FIELD5      = 0
      REAL(DOUBLE)                 :: FIELD6      = 0.D0
      CHARACTER(LEN=128)           :: TITLE       = ' '
      CHARACTER(LEN=128)           :: SUBTITLE    = ' '
      CHARACTER(LEN=128)           :: LABEL       = ' '
   END TYPE STAGED_BLOCK

   TYPE(STAGED_BLOCK), SAVE        :: BLOCK(NFAM)

   INTEGER(LONG), SAVE             :: SCR         = -1     ! Scratch unit

   CONTAINS

! ##################################################################################################################################

      SUBROUTINE SOLID_STAGE_OPEN ( UNIT_NUM )

      IMPLICIT NONE

      INTEGER(LONG), INTENT(OUT)      :: UNIT_NUM          ! Unit to write the element records to

      OPEN ( NEWUNIT=SCR, STATUS='SCRATCH', ACCESS='STREAM', FORM='UNFORMATTED', ACTION='READWRITE' )
      UNIT_NUM = SCR

      END SUBROUTINE SOLID_STAGE_OPEN

! ##################################################################################################################################

      SUBROUTINE SOLID_STAGE_CLOSE ( ELEMENT_TYPE, NUM_WIDE, NELEM, ISUBCASE, DEVICE_CODE, STRESS_CODE, TITLE, SUBTITLE, LABEL,    &
                                     FIELD5_INT_MODE, FIELD6_EIGENVALUE )

      IMPLICIT NONE

      INTEGER(LONG), INTENT(IN)       :: ELEMENT_TYPE      ! MSC element type: 39, 67 or 68
      INTEGER(LONG), INTENT(IN)       :: NUM_WIDE          ! Words per element record
      INTEGER(LONG), INTENT(IN)       :: NELEM             ! Number of element records written to the scratch unit
      INTEGER(LONG), INTENT(IN)       :: ISUBCASE, DEVICE_CODE, STRESS_CODE, FIELD5_INT_MODE
      REAL(DOUBLE),  INTENT(IN)       :: FIELD6_EIGENVALUE
      CHARACTER(LEN=128), INTENT(IN)  :: TITLE, SUBTITLE, LABEL

      INTEGER(LONG), ALLOCATABLE      :: NEW(:), MERGED(:)
      INTEGER(LONG)                   :: IA, IB, IFAM, K, NA, NW

      IFAM = 0
      DO K=1,NFAM
         IF (FAM_TYPE(K) == ELEMENT_TYPE) IFAM = K
      ENDDO

      IF ((IFAM == 0) .OR. (NELEM <= 0)) THEN
         CLOSE ( SCR )
         RETURN
      ENDIF

      NW = NUM_WIDE
      ALLOCATE ( NEW(NW*NELEM) )
      REWIND ( SCR )
      READ ( SCR ) NEW
      CLOSE ( SCR )

      BLOCK(IFAM)%NUM_WIDE    = NUM_WIDE
      BLOCK(IFAM)%ISUBCASE    = ISUBCASE
      BLOCK(IFAM)%DEVICE_CODE = DEVICE_CODE
      BLOCK(IFAM)%STRESS_CODE = STRESS_CODE
      BLOCK(IFAM)%FIELD5      = FIELD5_INT_MODE
      BLOCK(IFAM)%FIELD6      = FIELD6_EIGENVALUE
      BLOCK(IFAM)%TITLE       = TITLE
      BLOCK(IFAM)%SUBTITLE    = SUBTITLE
      BLOCK(IFAM)%LABEL       = LABEL

      NA = BLOCK(IFAM)%NELEM
      IF (NA == 0) THEN

         CALL MOVE_ALLOC ( NEW, BLOCK(IFAM)%WORDS )

      ELSE                                                 ! Merge 2 lists that are each in element ID order (word 1 of a record)

         ALLOCATE ( MERGED(NW*(NA+NELEM)) )
         IA = 1
         IB = 1
         DO K=1,NA+NELEM
            IF      (IA > NA) THEN
               MERGED(NW*(K-1)+1:NW*K) = NEW(NW*(IB-1)+1:NW*IB)
               IB = IB + 1
            ELSE IF (IB > NELEM) THEN
               MERGED(NW*(K-1)+1:NW*K) = BLOCK(IFAM)%WORDS(NW*(IA-1)+1:NW*IA)
               IA = IA + 1
            ELSE IF (BLOCK(IFAM)%WORDS(NW*(IA-1)+1) <= NEW(NW*(IB-1)+1)) THEN
               MERGED(NW*(K-1)+1:NW*K) = BLOCK(IFAM)%WORDS(NW*(IA-1)+1:NW*IA)
               IA = IA + 1
            ELSE
               MERGED(NW*(K-1)+1:NW*K) = NEW(NW*(IB-1)+1:NW*IB)
               IB = IB + 1
            ENDIF
         ENDDO
         CALL MOVE_ALLOC ( MERGED, BLOCK(IFAM)%WORDS )
         DEALLOCATE ( NEW )

      ENDIF

      BLOCK(IFAM)%NELEM = NA + NELEM

      END SUBROUTINE SOLID_STAGE_CLOSE

! ##################################################################################################################################

      SUBROUTINE SOLID_STAGE_FLUSH ( ITABLE )

      USE IOUNT1, ONLY                :  OP2
      USE OP2_STRESS_OUTPUT, ONLY     :  WRITE_OES3_STATIC

      IMPLICIT NONE

      INTEGER(LONG), INTENT(INOUT)    :: ITABLE            ! OP2 subtable counter of the stress or strain table being written

      INTEGER(LONG)                   :: IFAM

      DO IFAM=1,NFAM

         IF (BLOCK(IFAM)%NELEM == 0) CYCLE

         CALL WRITE_OES3_STATIC ( ITABLE, BLOCK(IFAM)%ISUBCASE, BLOCK(IFAM)%DEVICE_CODE, FAM_TYPE(IFAM), BLOCK(IFAM)%NUM_WIDE,     &
                                  BLOCK(IFAM)%STRESS_CODE, BLOCK(IFAM)%TITLE, BLOCK(IFAM)%SUBTITLE, BLOCK(IFAM)%LABEL,             &
                                  BLOCK(IFAM)%FIELD5, BLOCK(IFAM)%FIELD6 )
         WRITE(OP2) BLOCK(IFAM)%NUM_WIDE*BLOCK(IFAM)%NELEM
         WRITE(OP2) BLOCK(IFAM)%WORDS

         DEALLOCATE ( BLOCK(IFAM)%WORDS )
         BLOCK(IFAM)%NELEM = 0

      ENDDO

      END SUBROUTINE SOLID_STAGE_FLUSH

   END MODULE OP2_SOLID_MERGE
