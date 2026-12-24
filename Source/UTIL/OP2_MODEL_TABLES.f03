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

   MODULE OP2_MODEL_TABLES

! Writes the model data tables GEOM1, GEOM2, EPT and MPT to the OP2 file in the MSC Nastran layout, so that a post-processor can
! build the model from the OP2 alone (PARAM,OGEOM,YES, the default; PARAM,OGEOM,NO leaves them out).

! Called once from LINK1, after subr GRID_PROC (so grid coordinates are in the basic system and the coordinate systems have been
! resolved to basic) and after subr ELEM_PROP_MATL_IIDS. That subr replaces the property ID in EDAT, and the material IDs in the
! property arrays, by row numbers; they are converted back to actual IDs here.

! Each table is:   table name, trailer, sub-header, then one record per card type that has entries:
!                      3 key words (as in MSC), then the fixed-length entries one after the other
!                  and a closing (65535,65535,65535) record.

! What is written (layouts as MSC Nastran 2025.2 writes them):

!   GEOM1: GRID           with CP = 0 and the coordinates in the basic system (CD and PS as input)
!          CORD2R/C/S     every CORD1x/CORD2x is written as a CORD2x with RID = 0 (A = origin, B on the z axis, C on the x axis)
!   GEOM2: (a material coordinate system on a shell is written as the angle it gives on the element, see MCID_ANGLE)
!          CQUAD4, CTRIA3, CQUAD8, CTRIA6, CHEXA, CPENTA, CTETRA, CBAR, CBEAM, CBUSH, CROD, CONROD, CELAS1-4, CSHEAR, PLOTEL,
!          CONM2, SPOINT
!   EPT  : PSHELL, PCOMP, PSOLID, PBAR, PBEAM, PROD, PELAS, PSHEAR, PBUSH
!   MPT  : MAT1, MAT2, MAT8, MAT9

   USE PENTIUM_II_KIND, ONLY       :  BYTE, LONG, SINGLE, DOUBLE

   IMPLICIT NONE

   PRIVATE

   PUBLIC :: WRITE_OP2_MODEL_TABLES, OP2_SAVE_INPUT_GEOM

   INTEGER(LONG), ALLOCATABLE      :: BUF(:)               ! The words of the record being built (reals are stored bit for bit)
   INTEGER(LONG)                   :: NBUF      = 0        ! Number of words in BUF
   INTEGER(LONG)                   :: ITABLE    = 0        ! OP2 record counter within a table (-3, -4, ...)
   INTEGER(LONG)                   :: TRAILER   = 0        ! First word of the trailer of the table being written
   CHARACTER(LEN=8)                :: TABNAME   = ' '      ! Name of the table being written
   INTEGER(LONG), ALLOCATABLE      :: TBUF(:)              ! The records of the table being built: number of words, words, ...
   INTEGER(LONG)                   :: NTBUF     = 0        ! Number of words in TBUF
   INTEGER(LONG)                   :: TRL(6)    = 0        ! Words 2-7 of the trailer: one bit for each card type in the table
   INTEGER(LONG), ALLOCATABLE      :: ENT(:)               ! Word of BUF where each entry of the record being built starts
   INTEGER(LONG)                   :: NENT      = 0        ! Number of entries marked in the record being built
   INTEGER(LONG), ALLOCATABLE      :: IN_GRID(:,:)         ! Copy of array GRID  as input  (see subr OP2_SAVE_INPUT_GEOM)
   REAL(DOUBLE) , ALLOCATABLE      :: IN_RGRID(:,:)        ! Copy of array RGRID as input
   INTEGER(LONG), ALLOCATABLE      :: IN_CORD(:,:)         ! Copy of array CORD  as input
   REAL(DOUBLE) , ALLOCATABLE      :: IN_RCORD(:,:)        ! Copy of array RCORD as input
   INTEGER(LONG)                   :: IN_NGRID  = 0
   INTEGER(LONG)                   :: IN_NCORD  = 0

   CONTAINS

! ##################################################################################################################################

      SUBROUTINE WRITE_OP2_MODEL_TABLES

      IMPLICIT NONE

      ALLOCATE ( BUF(4096), TBUF(4096), ENT(1024) )

      CALL WRITE_GEOM1
      CALL WRITE_GEOM2
      CALL WRITE_EPT
      CALL WRITE_MPT

      DEALLOCATE ( BUF, TBUF, ENT )

      END SUBROUTINE WRITE_OP2_MODEL_TABLES

! ##################################################################################################################################
! Record building

      SUBROUTINE PUTI ( IVAL )

      IMPLICIT NONE

      INTEGER(LONG), INTENT(IN)       :: IVAL
      INTEGER(LONG), ALLOCATABLE      :: TMP(:)

      IF (NBUF == SIZE(BUF)) THEN
         ALLOCATE ( TMP(2*SIZE(BUF)) )
         TMP(1:NBUF) = BUF(1:NBUF)
         CALL MOVE_ALLOC ( TMP, BUF )
      ENDIF
      NBUF      = NBUF + 1
      BUF(NBUF) = IVAL

      END SUBROUTINE PUTI

! ----------------------------------------------------------------------------------------------------------------------------------

      SUBROUTINE PUTR ( RVAL )

      IMPLICIT NONE

      REAL(DOUBLE), INTENT(IN)        :: RVAL
      INTEGER(LONG)                   :: IDUM

      CALL PUTI ( TRANSFER( REAL(RVAL,SINGLE), IDUM ) )

      END SUBROUTINE PUTR

! ----------------------------------------------------------------------------------------------------------------------------------

      SUBROUTINE NEW_ENTRY

! Marks the start of an entry in the record being built. Subr END_REC puts the marked entries in order of their first word
! (the ID), which is the order MSC writes them in

      IMPLICIT NONE

      INTEGER(LONG), ALLOCATABLE      :: TMP(:)

      IF (NENT == SIZE(ENT)) THEN
         ALLOCATE ( TMP(2*SIZE(ENT)) )
         TMP(1:NENT) = ENT(1:NENT)
         CALL MOVE_ALLOC ( TMP, ENT )
      ENDIF
      NENT      = NENT + 1
      ENT(NENT) = NBUF + 1

      END SUBROUTINE NEW_ENTRY

! ----------------------------------------------------------------------------------------------------------------------------------

      SUBROUTINE BEGIN_TABLE ( TABLE_NAME, TRAILER1 )

! Starts a table. Its records are kept in TBUF until subr END_TABLE, because the trailer in the table header has a bit for each
! card type that is in the table

      IMPLICIT NONE

      CHARACTER(LEN=8), INTENT(IN)    :: TABLE_NAME
      INTEGER(LONG), INTENT(IN)       :: TRAILER1          ! First word of the trailer (101 for GEOM1, 102 for GEOM2, ...)

      TABNAME = TABLE_NAME
      TRAILER = TRAILER1
      TRL(:)  = 0
      NTBUF   = 0

      END SUBROUTINE BEGIN_TABLE

! ----------------------------------------------------------------------------------------------------------------------------------

      SUBROUTINE BEGIN_REC ( KEY1, KEY2, KEY3 )

      IMPLICIT NONE

      INTEGER(LONG), INTENT(IN)       :: KEY1, KEY2, KEY3  ! The 3 words MSC uses to identify the card type

      NBUF = 0
      NENT = 0
      CALL PUTI ( KEY1 )
      CALL PUTI ( KEY2 )
      CALL PUTI ( KEY3 )

      END SUBROUTINE BEGIN_REC

! ----------------------------------------------------------------------------------------------------------------------------------

      SUBROUTINE END_REC

! Closes the record being built and adds it to the table. A card type with no entries adds nothing.
! Trailer: the 2nd key word of a card type is its bit number. Bit 1 is the highest of the 16 bits of trailer word 2, bit 17
! the highest of word 3, and so on (as in the MSC Nastran 2025.2 files)

      IMPLICIT NONE

      INTEGER(LONG)                   :: I, J, K
      INTEGER(LONG)                   :: IBIT              ! Bit number of this card type
      INTEGER(LONG)                   :: N1, N2            ! First and last word of an entry
      INTEGER(LONG), ALLOCATABLE      :: IDX(:)            ! Entry numbers in order of ID
      INTEGER(LONG), ALLOCATABLE      :: SRT(:)            ! The record with its entries in order
      INTEGER(LONG), ALLOCATABLE      :: TMP(:)

      IF (NBUF > 3) THEN

         IF (NENT > 1) THEN                                ! Put the entries in order of ID (insertion sort; keeps equal IDs in order)
            ALLOCATE ( IDX(NENT), SRT(NBUF) )
            DO I=1,NENT
               IDX(I) = I
            ENDDO
            DO I=2,NENT
               K = IDX(I)
               J = I - 1
               DO WHILE (J >= 1)
                  IF (BUF(ENT(IDX(J))) <= BUF(ENT(K))) EXIT
                  IDX(J+1) = IDX(J)
                  J = J - 1
               ENDDO
               IDX(J+1) = K
            ENDDO
            SRT(1:3) = BUF(1:3)
            K = 3
            DO I=1,NENT
               N1 = ENT(IDX(I))
               IF (IDX(I) < NENT) THEN
                  N2 = ENT(IDX(I)+1) - 1
               ELSE
                  N2 = NBUF
               ENDIF
               IF (N2 >= N1) THEN
                  SRT(K+1:K+N2-N1+1) = BUF(N1:N2)
                  K = K + N2 - N1 + 1
               ENDIF
            ENDDO
            BUF(1:NBUF) = SRT(1:NBUF)
            DEALLOCATE ( IDX, SRT )
         ENDIF

         IBIT = BUF(2)
         IF ((IBIT >= 1) .AND. (IBIT <= 96)) THEN
            K = (IBIT-1)/16 + 1
            TRL(K) = IOR( TRL(K), ISHFT(1, 15-MOD(IBIT-1,16)) )
         ENDIF

         IF (NTBUF + NBUF + 1 > SIZE(TBUF)) THEN
            ALLOCATE ( TMP(MAX(2*SIZE(TBUF), NTBUF+NBUF+1)) )
            TMP(1:NTBUF) = TBUF(1:NTBUF)
            CALL MOVE_ALLOC ( TMP, TBUF )
         ENDIF
         TBUF(NTBUF+1)              = NBUF
         TBUF(NTBUF+2:NTBUF+1+NBUF) = BUF(1:NBUF)
         NTBUF = NTBUF + 1 + NBUF

      ENDIF
      NBUF = 0
      NENT = 0

      END SUBROUTINE END_REC

! ----------------------------------------------------------------------------------------------------------------------------------

      SUBROUTINE END_TABLE

! Writes the table. A table with no record is not written at all, as in MSC (e.g. no MPT for a model of springs only)

      USE IOUNT1, ONLY                :  OP2

      IMPLICIT NONE

      INTEGER(LONG)                   :: K, N

      IF (NTBUF == 0) RETURN

      WRITE(OP2) 2
      WRITE(OP2) TABNAME
      WRITE(OP2) -1
      WRITE(OP2) 7
      WRITE(OP2) TRAILER, TRL(1:6)
      WRITE(OP2) -2
      WRITE(OP2) 1
      WRITE(OP2) 0
      WRITE(OP2) 2
      WRITE(OP2) TABNAME
      ITABLE = -3
      WRITE(OP2) ITABLE
      WRITE(OP2) 1
      WRITE(OP2) 0

      K = 0
      DO WHILE (K < NTBUF)
         N = TBUF(K+1)
         WRITE(OP2) N
         WRITE(OP2) TBUF(K+2:K+1+N)
         ITABLE = ITABLE - 1
         WRITE(OP2) ITABLE
         WRITE(OP2) 1
         WRITE(OP2) 0
         K = K + 1 + N
      ENDDO

      WRITE(OP2) 3
      WRITE(OP2) 65535, 65535, 65535
      ITABLE = ITABLE - 1
      WRITE(OP2) ITABLE
      WRITE(OP2) 1
      WRITE(OP2) 0
      WRITE(OP2) 0
      NTBUF = 0

      END SUBROUTINE END_TABLE

! ##################################################################################################################################
! Actual material ID from the row number in MATL (0 if none)

      FUNCTION ACTUAL_MID ( IROW )

      USE SCONTR, ONLY                :  NMATL
      USE MODEL_STUF, ONLY            :  MATL

      IMPLICIT NONE

      INTEGER(LONG), INTENT(IN)       :: IROW
      INTEGER(LONG)                   :: ACTUAL_MID

      ACTUAL_MID = 0
      IF ((IROW >= 1) .AND. (IROW <= NMATL)) THEN
         ACTUAL_MID = MATL(IROW,1)
      ENDIF

      END FUNCTION ACTUAL_MID

! ##################################################################################################################################

      SUBROUTINE OP2_SAVE_INPUT_GEOM

! Keeps a copy of the grids and coordinate systems as they were input. It must be called before subr GRID_PROC, which replaces
! the grid coordinates by basic coordinates, sets CP to 0 and replaces the coordinate system data by transformation matrices.
! MSC Nastran writes GEOM1 as input: GRID with CP and the coordinates in CP, CORD1x with its grids, CORD2x with RID and A, B, C

      USE SCONTR, ONLY                :  NCORD, NGRID
      USE MODEL_STUF, ONLY            :  CORD, GRID, RCORD, RGRID

      IMPLICIT NONE

      IF (ALLOCATED(IN_GRID )) DEALLOCATE ( IN_GRID  )
      IF (ALLOCATED(IN_RGRID)) DEALLOCATE ( IN_RGRID )
      IF (ALLOCATED(IN_CORD )) DEALLOCATE ( IN_CORD  )
      IF (ALLOCATED(IN_RCORD)) DEALLOCATE ( IN_RCORD )

      ALLOCATE ( IN_GRID(MAX(NGRID,1),6), IN_RGRID(MAX(NGRID,1),3), IN_CORD(MAX(NCORD,1),5), IN_RCORD(MAX(NCORD,1),9) )
      IN_NGRID = NGRID
      IN_NCORD = NCORD
      IF (NGRID > 0) THEN
         IN_GRID (1:NGRID,1:6) = GRID (1:NGRID,1:6)
         IN_RGRID(1:NGRID,1:3) = RGRID(1:NGRID,1:3)
      ENDIF
      IF (NCORD > 0) THEN
         IN_CORD (1:NCORD,1:5) = CORD (1:NCORD,1:5)
         IN_RCORD(1:NCORD,1:9) = RCORD(1:NCORD,1:9)
      ENDIF

      END SUBROUTINE OP2_SAVE_INPUT_GEOM

! ##################################################################################################################################

      SUBROUTINE WRITE_GEOM1

! Written from the copy of the input made by subr OP2_SAVE_INPUT_GEOM

      IMPLICIT NONE

      INTEGER(LONG)                   :: I, J, K
      INTEGER(LONG)                   :: KEYS1(3,3)        ! The record keys for CORD1R, CORD1C, CORD1S
      INTEGER(LONG)                   :: KEYS2(3,3)        ! The record keys for CORD2R, CORD2C, CORD2S

      KEYS1(:,1) = (/ 1801, 18,  5 /)
      KEYS1(:,2) = (/ 1701, 17,  6 /)
      KEYS1(:,3) = (/ 1901, 19,  7 /)
      KEYS2(:,1) = (/ 2101, 21,  8 /)
      KEYS2(:,2) = (/ 2001, 20,  9 /)
      KEYS2(:,3) = (/ 2201, 22, 10 /)

      CALL BEGIN_TABLE ( 'GEOM1   ', 101 )

! CORD1R, CORD1C, CORD1S:  CID, type (1,2,3), 1, G1, G2, G3          (IN_CORD col 1 is 11, 12, 13)

      DO K=1,3
         CALL BEGIN_REC ( KEYS1(1,K), KEYS1(2,K), KEYS1(3,K) )
         DO I=1,IN_NCORD
            IF (IN_CORD(I,1) /= 10+K) CYCLE
            CALL NEW_ENTRY
            CALL PUTI ( IN_CORD(I,2) )
            CALL PUTI ( K )
            CALL PUTI ( 1 )
            CALL PUTI ( IN_CORD(I,3) )
            CALL PUTI ( IN_CORD(I,4) )
            CALL PUTI ( IN_CORD(I,5) )
         ENDDO
         CALL END_REC
      ENDDO

! CORD2R, CORD2C, CORD2S:  CID, type (1,2,3), 2, RID, A(3), B(3), C(3) as input     (IN_CORD col 1 is 21, 22, 23)

      DO K=1,3
         CALL BEGIN_REC ( KEYS2(1,K), KEYS2(2,K), KEYS2(3,K) )
         DO I=1,IN_NCORD
            IF (IN_CORD(I,1) /= 20+K) CYCLE
            CALL NEW_ENTRY
            CALL PUTI ( IN_CORD(I,2) )
            CALL PUTI ( K )
            CALL PUTI ( 2 )
            CALL PUTI ( IN_CORD(I,3) )
            DO J=1,9
               CALL PUTR ( IN_RCORD(I,J) )
            ENDDO
         ENDDO
         CALL END_REC
      ENDDO

! GRID:  ID, CP, X1, X2, X3 (in CP), CD, PS, SEID

      CALL BEGIN_REC ( 4501, 45, 1 )
      DO I=1,IN_NGRID
         IF (IN_GRID(I,6) == 1) CYCLE                      ! Scalar point
         CALL NEW_ENTRY
         CALL PUTI ( IN_GRID(I,1) )
         CALL PUTI ( IN_GRID(I,2) )
         DO J=1,3
            CALL PUTR ( IN_RGRID(I,J) )
         ENDDO
         CALL PUTI ( IN_GRID(I,3) )
         CALL PUTI ( IN_GRID(I,4) )
         CALL PUTI ( 0 )
      ENDDO
      CALL END_REC

      CALL END_TABLE

      END SUBROUTINE WRITE_GEOM1

! ##################################################################################################################################

      SUBROUTINE WRITE_GEOM2

      USE SCONTR, ONLY                :  NBAROFF, NBUSHOFF, NCONM2, NELE, NGRID, NVVEC
      USE MODEL_STUF, ONLY            :  BAROFF, BUSHOFF, CONM2, EDAT, EPNT, ETYPE, GRID, PBAR, PBEAM, PBUSH, PELAS, PROD,         &
                                         PSHEAR, PSOLID, RCONM2, RPELAS, RPROD, VVEC
      USE CONSTANTS_1, ONLY           :  ZERO, HALF

      IMPLICIT NONE

      INTEGER(LONG)                   :: EP                ! Where the data for an element starts in EDAT
      INTEGER(LONG)                   :: I, J, K
      INTEGER(LONG)                   :: IPASS             ! 1 for CROD/CELAS1/CELAS3, 2 for CONROD/CELAS2/CELAS4
      INTEGER(LONG)                   :: IPID              ! Row number of the property
      INTEGER(LONG)                   :: KOFF              ! Offset key
      INTEGER(LONG)                   :: KV                ! V vector key
      INTEGER(LONG)                   :: NNODE             ! Number of grids of the element, and of the record written

      CALL BEGIN_TABLE ( 'GEOM2   ', 102 )

! CBAR:  EID, PID, GA, GB, X1, X2, X3 (or G0, 0, 0), flag (1 = vector, in the global system of GA; 2 = grid), PA, PB, W1A..W3B
! CBEAM: EID, PID, GA, GB, SA, SB, then as CBAR

      DO K=1,2
         IF (K == 1) CALL BEGIN_REC ( 2408, 24, 180 )
         IF (K == 2) CALL BEGIN_REC ( 5408, 54, 261 )
         DO I=1,NELE
            IF ((K == 1) .AND. (ETYPE(I) /= 'BAR     ')) CYCLE
            IF ((K == 2) .AND. (ETYPE(I) /= 'BEAM    ')) CYCLE
            EP = EPNT(I)
            CALL PUTI ( EDAT(EP) )
            IF (K == 1) CALL PUTI ( PBAR (EDAT(EP+1),1) )
            IF (K == 2) CALL PUTI ( PBEAM(EDAT(EP+1),1) )
            CALL PUTI ( EDAT(EP+2) )
            CALL PUTI ( EDAT(EP+3) )
            IF (K == 2) THEN
               CALL PUTI ( 0 )
               CALL PUTI ( 0 )
            ENDIF
            KV = EDAT(EP+4)
            IF (KV > 0) THEN
               CALL PUTI ( KV )
               CALL PUTI ( 0 )
               CALL PUTI ( 0 )
               CALL PUTI ( 2 )
            ELSE
               DO J=1,3
                  IF ((KV < 0) .AND. (-KV <= NVVEC)) THEN
                     CALL PUTR ( VVEC(-KV,J) )
                  ELSE
                     CALL PUTR ( ZERO )
                  ENDIF
               ENDDO
               CALL PUTI ( 1 )
            ENDIF
            CALL PUTI ( EDAT(EP+5) )
            CALL PUTI ( EDAT(EP+6) )
            KOFF = EDAT(EP+7)
            DO J=1,6
               IF ((KOFF > 0) .AND. (KOFF <= NBAROFF)) THEN
                  CALL PUTR ( BAROFF(KOFF,J) )
               ELSE
                  CALL PUTR ( ZERO )
               ENDIF
            ENDDO
         ENDDO
         CALL END_REC
      ENDDO

! CBUSH:  EID, PID, GA, GB, X1, X2, X3 (or G0, 0, 0), flag (-1 = CID, 1 = vector, 2 = grid), CID, S, OCID, S1, S2, S3

      CALL BEGIN_REC ( 2608, 26, 60 )
      DO I=1,NELE
         IF (ETYPE(I) /= 'BUSH    ') CYCLE
         EP = EPNT(I)
         CALL PUTI ( EDAT(EP) )
         CALL PUTI ( PBUSH(EDAT(EP+1),1) )
         CALL PUTI ( EDAT(EP+3) )
         CALL PUTI ( EDAT(EP+4) )
         KV = EDAT(EP+5)
         IF (EDAT(EP+6) /= -99) THEN                       ! Orientation by CID
            CALL PUTI ( 0 )
            CALL PUTI ( 0 )
            CALL PUTI ( 0 )
            CALL PUTI ( -1 )
            CALL PUTI ( EDAT(EP+6) )
         ELSE IF (KV > 0) THEN                             ! Orientation by grid G0
            CALL PUTI ( KV )
            CALL PUTI ( 0 )
            CALL PUTI ( 0 )
            CALL PUTI ( 2 )
            CALL PUTI ( -1 )
         ELSE IF ((KV < 0) .AND. (-KV <= NVVEC)) THEN      ! Orientation by vector
            DO J=1,3
               CALL PUTR ( VVEC(-KV,J) )
            ENDDO
            CALL PUTI ( 1 )
            CALL PUTI ( -1 )
         ELSE                                              ! No orientation given
            CALL PUTI ( 0 )
            CALL PUTI ( 0 )
            CALL PUTI ( 0 )
            CALL PUTI ( -1 )
            CALL PUTI ( -1 )
         ENDIF
         KOFF = EDAT(EP+8)
         IF (EDAT(EP+7) == -1) THEN                        ! OCID = -1: the location is S along the element
            IF ((KOFF > 0) .AND. (KOFF <= NBUSHOFF)) THEN
               CALL PUTR ( BUSHOFF(KOFF,1) )
            ELSE
               CALL PUTR ( HALF )
            ENDIF
            CALL PUTI ( -1 )
            DO J=1,3
               CALL PUTR ( ZERO )
            ENDDO
         ELSE                                              ! The location is the vector S1, S2, S3 in system OCID
            CALL PUTR ( HALF )
            CALL PUTI ( EDAT(EP+7) )
            DO J=1,3
               IF ((KOFF > 0) .AND. (KOFF <= NBUSHOFF)) THEN
                  CALL PUTR ( BUSHOFF(KOFF,J) )
               ELSE
                  CALL PUTR ( ZERO )
               ENDIF
            ENDDO
         ENDIF
      ENDDO
      CALL END_REC

! CROD:   EID, PID, G1, G2
! CONROD: EID, G1, G2, MID, A, J, C, NSM      (kept by MYSTRAN as a ROD whose PROD has ID = -EID)

      DO IPASS=1,2
         IF (IPASS == 1) CALL BEGIN_REC ( 3001, 30, 48 )
         IF (IPASS == 2) CALL BEGIN_REC ( 1601, 16, 47 )
         DO I=1,NELE
            IF (ETYPE(I) /= 'ROD     ') CYCLE
            EP   = EPNT(I)
            IPID = EDAT(EP+1)
            IF      ((IPASS == 1) .AND. (PROD(IPID,1) > 0)) THEN
               CALL PUTI ( EDAT(EP) )
               CALL PUTI ( PROD(IPID,1) )
               CALL PUTI ( EDAT(EP+2) )
               CALL PUTI ( EDAT(EP+3) )
            ELSE IF ((IPASS == 2) .AND. (PROD(IPID,1) < 0)) THEN
               CALL PUTI ( EDAT(EP) )
               CALL PUTI ( EDAT(EP+2) )
               CALL PUTI ( EDAT(EP+3) )
               CALL PUTI ( ACTUAL_MID( PROD(IPID,2) ) )
               DO J=1,4
                  CALL PUTR ( RPROD(IPID,J) )
               ENDDO
            ENDIF
         ENDDO
         CALL END_REC
      ENDDO

! CELAS1: EID, PID, G1, G2, C1, C2          CELAS2: EID, K, G1, G2, C1, C2, GE, S
! CELAS3: EID, PID, S1, S2                  CELAS4: EID, K, S1, S2

      CALL BEGIN_REC ( 601, 6, 73 )
      DO I=1,NELE
         IF (ETYPE(I) /= 'ELAS1   ') CYCLE
         EP = EPNT(I)
         CALL PUTI ( EDAT(EP) )
         CALL PUTI ( PELAS(EDAT(EP+1),1) )
         DO J=2,5
            CALL PUTI ( EDAT(EP+J) )
         ENDDO
      ENDDO
      CALL END_REC

      CALL BEGIN_REC ( 701, 7, 74 )
      DO I=1,NELE
         IF (ETYPE(I) /= 'ELAS2   ') CYCLE
         EP   = EPNT(I)
         IPID = EDAT(EP+1)
         CALL PUTI ( EDAT(EP) )
         CALL PUTR ( RPELAS(IPID,1) )
         DO J=2,5
            CALL PUTI ( EDAT(EP+J) )
         ENDDO
         CALL PUTR ( RPELAS(IPID,2) )
         CALL PUTR ( RPELAS(IPID,3) )
      ENDDO
      CALL END_REC

      CALL BEGIN_REC ( 801, 8, 75 )
      DO I=1,NELE
         IF (ETYPE(I) /= 'ELAS3   ') CYCLE
         EP = EPNT(I)
         CALL PUTI ( EDAT(EP) )
         CALL PUTI ( PELAS(EDAT(EP+1),1) )
         CALL PUTI ( EDAT(EP+2) )
         CALL PUTI ( EDAT(EP+3) )
      ENDDO
      CALL END_REC

      CALL BEGIN_REC ( 901, 9, 76 )
      DO I=1,NELE
         IF (ETYPE(I) /= 'ELAS4   ') CYCLE
         EP = EPNT(I)
         CALL PUTI ( EDAT(EP) )
         CALL PUTR ( RPELAS(EDAT(EP+1),1) )
         CALL PUTI ( EDAT(EP+2) )
         CALL PUTI ( EDAT(EP+3) )
      ENDDO
      CALL END_REC

! CONM2:  EID, G, CID, M, X1, X2, X3, I11, I21, I22, I31, I32, I33   (as input: subr CONM2_PROC_1 has not run yet)

      CALL BEGIN_REC ( 1501, 15, 64 )
      DO I=1,NCONM2
         DO J=1,3
            CALL PUTI ( CONM2(I,J) )
         ENDDO
         DO J=1,10
            CALL PUTR ( RCONM2(I,J) )
         ENDDO
      ENDDO
      CALL END_REC

! CQUAD4, CTRIA3, CQUAD8, CTRIA6

      CALL WRITE_SHELLS ( 'QUAD4', 4, 2958, 51, 177 )
      CALL WRITE_SHELLS ( 'TRIA3', 3, 5959, 59, 282 )
      CALL WRITE_SHELLS ( 'QUAD8', 8, 4701, 47, 326 )
      CALL WRITE_SHELLS ( 'TRIA6', 6, 4801, 48, 327 )

! CSHEAR:  EID, PID, G1, G2, G3, G4

      CALL BEGIN_REC ( 3101, 31, 61 )
      DO I=1,NELE
         IF (ETYPE(I) /= 'SHEAR   ') CYCLE
         EP = EPNT(I)
         CALL PUTI ( EDAT(EP) )
         CALL PUTI ( PSHEAR(EDAT(EP+1),1) )
         DO J=2,5
            CALL PUTI ( EDAT(EP+J) )
         ENDDO
      ENDDO
      CALL END_REC

! PLOTEL:  EID, G1, G2

      CALL BEGIN_REC ( 5201, 52, 11 )
      DO I=1,NELE
         IF (ETYPE(I) /= 'PLOTEL  ') CYCLE
         EP = EPNT(I)
         CALL PUTI ( EDAT(EP) )
         CALL PUTI ( EDAT(EP+2) )
         CALL PUTI ( EDAT(EP+3) )
      ENDDO
      CALL END_REC

! CHEXA (20 grid slots), CPENTA (15), CTETRA (10):  EID, PID, grids (the slots of mid-side grids not used are 0)

      DO K=1,3
         IF (K == 1) CALL BEGIN_REC ( 7308, 73, 253 )
         IF (K == 2) CALL BEGIN_REC ( 4108, 41, 280 )
         IF (K == 3) CALL BEGIN_REC ( 5508, 55, 217 )
         DO I=1,NELE
            NNODE = 0
            IF      (K == 1) THEN
               IF (ETYPE(I) == 'HEXA8   ') NNODE =  8
               IF (ETYPE(I) == 'HEXA20  ') NNODE = 20
            ELSE IF (K == 2) THEN
               IF (ETYPE(I) == 'PENTA6  ') NNODE =  6
               IF (ETYPE(I) == 'PENTA15 ') NNODE = 15
            ELSE
               IF (ETYPE(I) == 'TETRA4  ') NNODE =  4
               IF (ETYPE(I) == 'TETRA10 ') NNODE = 10
            ENDIF
            IF (NNODE == 0) CYCLE
            EP = EPNT(I)
            CALL PUTI ( EDAT(EP) )
            CALL PUTI ( PSOLID(EDAT(EP+1),1) )
            DO J=1,25 - 5*K                                ! 20, 15, 10 slots
               IF (J <= NNODE) THEN
                  CALL PUTI ( EDAT(EP+1+J) )
               ELSE
                  CALL PUTI ( 0 )
               ENDIF
            ENDDO
         ENDDO
         CALL END_REC
      ENDDO

! SPOINT:  the scalar point IDs

      CALL BEGIN_REC ( 5551, 49, 105 )
      DO I=1,NGRID
         IF (GRID(I,6) == 1) THEN
            CALL PUTI ( GRID(I,1) )
         ENDIF
      ENDDO
      CALL END_REC

      CALL END_TABLE

      END SUBROUTINE WRITE_GEOM2

! ##################################################################################################################################
! One record of shell elements. The words in EDAT for a shell with NNODE grids are:
!    EID, PID row, the NNODE grids, material angle key, MCID key, offset key, PSHELL (1) / PCOMP (2) key, grid thickness key

      SUBROUTINE WRITE_SHELLS ( NAME, NNODE, KEY1, KEY2, KEY3 )

      USE SCONTR, ONLY                :  NELE, NMATANGLE, NPLATEOFF, NPLATETHICK
      USE MODEL_STUF, ONLY            :  EDAT, EPNT, ETYPE, MATANGLE, PCOMP, PLATEOFF, PLATETHICK, PSHEL
      USE CONSTANTS_1, ONLY           :  ZERO, ONE

      IMPLICIT NONE

      CHARACTER(LEN=5), INTENT(IN)    :: NAME              ! First 5 characters of the element type (QUAD4K is a QUAD4)
      INTEGER(LONG), INTENT(IN)       :: NNODE             ! Number of grids
      INTEGER(LONG), INTENT(IN)       :: KEY1, KEY2, KEY3  ! Record keys

      INTEGER(LONG)                   :: EP                ! Where the data for an element starts in EDAT
      INTEGER(LONG)                   :: I, J
      INTEGER(LONG)                   :: IPID              ! Row number of the property
      INTEGER(LONG)                   :: KANG, KMCID       ! The 2 material angle keys
      INTEGER(LONG)                   :: KOFF, KTHK        ! Offset key and grid thickness key
      INTEGER(LONG)                   :: NCORNER           ! Number of corner grids

      REAL(DOUBLE)                    :: THETA             ! Material angle (deg)
      REAL(DOUBLE)                    :: THICK(4)          ! Corner thicknesses (-1. = not given)
      REAL(DOUBLE)                    :: ZOFFS

      NCORNER = 4
      IF ((NNODE == 3) .OR. (NNODE == 6)) NCORNER = 3

      CALL BEGIN_REC ( KEY1, KEY2, KEY3 )

      DO I=1,NELE

         IF (ETYPE(I)(1:5) /= NAME) CYCLE
         EP = EPNT(I)

         IPID  = EDAT(EP+1)
         KANG  = EDAT(EP+NNODE+2)
         KMCID = EDAT(EP+NNODE+3)
         KOFF  = EDAT(EP+NNODE+4)
         KTHK  = EDAT(EP+NNODE+6)

         THETA = ZERO
         IF      (KMCID > 0) THEN                          ! Material direction given by coord system -KANG: MSC writes the
            CALL MCID_ANGLE ( -KANG, NNODE, EDAT(EP+2:EP+5), THETA )   ! angle it makes on this element
         ELSE IF ((KANG > 0) .AND. (KANG <= NMATANGLE)) THEN
            THETA = MATANGLE(KANG)
         ENDIF

         ZOFFS = ZERO
         IF ((KOFF > 0) .AND. (KOFF <= NPLATEOFF)) THEN
            ZOFFS = PLATEOFF(KOFF)
         ENDIF

         THICK(1:4) = -ONE
         IF ((KTHK > 0) .AND. (KTHK+NCORNER-1 <= NPLATETHICK)) THEN
            DO J=1,NCORNER
               THICK(J) = PLATETHICK(KTHK+J-1)
            ENDDO
         ENDIF

         CALL PUTI ( EDAT(EP) )
         IF (EDAT(EP+NNODE+5) == 2) THEN
            CALL PUTI ( PCOMP(IPID,1) )
         ELSE
            CALL PUTI ( PSHEL(IPID,1) )
         ENDIF
         DO J=1,NNODE
            CALL PUTI ( EDAT(EP+1+J) )
         ENDDO

         IF      (NNODE == 4) THEN                         ! CQUAD4: THETA, ZOFFS, 0, TFLAG, T1-T4
            CALL PUTR ( THETA )
            CALL PUTR ( ZOFFS )
            CALL PUTI ( 0 )
            CALL PUTI ( 0 )
            DO J=1,4
               CALL PUTR ( THICK(J) )
            ENDDO
         ELSE IF (NNODE == 3) THEN                         ! CTRIA3: THETA, ZOFFS, 0, 0, TFLAG, T1-T3
            CALL PUTR ( THETA )
            CALL PUTR ( ZOFFS )
            CALL PUTI ( 0 )
            CALL PUTI ( 0 )
            CALL PUTI ( 0 )
            DO J=1,3
               CALL PUTR ( THICK(J) )
            ENDDO
         ELSE IF (NNODE == 8) THEN                         ! CQUAD8: T1-T4, THETA, ZOFFS
            DO J=1,4
               CALL PUTR ( THICK(J) )
            ENDDO
            CALL PUTR ( THETA )
            CALL PUTR ( ZOFFS )
         ELSE                                              ! CTRIA6: THETA, ZOFFS, T1-T3
            CALL PUTR ( THETA )
            CALL PUTR ( ZOFFS )
            DO J=1,3
               CALL PUTR ( THICK(J) )
            ENDDO
         ENDIF

      ENDDO

      CALL END_REC

      END SUBROUTINE WRITE_SHELLS

! ##################################################################################################################################
! For a shell whose material direction is given by a coordinate system, MSC does not keep the system ID in GEOM2: it writes the
! angle THETA that the x axis of that system makes on the element. Checked on MSC 2025.2 files (27 decks with CQUAD8 or CTRIA6,
! 13 with CQUAD4 or CTRIA3; flat, curved and distorted elements), where this reproduces every angle:
!    normal N   = (G2-G1) x (G3-G1) for a triangle,   (G3-G1) x (G4-G2) for a quadrilateral
!    THETA      = angle, about N, from the projection of G1->G2 on the plane normal to N to the projection of the x axis of MCID

      SUBROUTINE MCID_ANGLE ( MCID, NNODE, GIDS, THETA )

      USE SCONTR, ONLY                :  NCORD, NGRID
      USE MODEL_STUF, ONLY            :  CORD, GRID_ID, RCORD, RGRID
      USE CONSTANTS_1, ONLY           :  ZERO, ONE, CONV_RAD_DEG
      USE DOF_ARRAY_INDEXING, ONLY    :  GET_ARRAY_ROW_NUM

      IMPLICIT NONE

      INTEGER(LONG), INTENT(IN)       :: MCID              ! Coordinate system ID
      INTEGER(LONG), INTENT(IN)       :: NNODE             ! 3, 4, 6 or 8
      INTEGER(LONG), INTENT(IN)       :: GIDS(4)           ! The first 4 words after the property (the corner grids come first)
      REAL(DOUBLE), INTENT(OUT)       :: THETA             ! Angle in degrees

      INTEGER(LONG)                   :: I, J, IROW
      INTEGER(LONG)                   :: NCORNER           ! 3 or 4
      REAL(DOUBLE)                    :: X(3,4)            ! Basic coords of the corner grids
      REAL(DOUBLE)                    :: XM(3)             ! x axis of MCID in basic
      REAL(DOUBLE)                    :: XC(3)             ! Mean of the corner grids
      REAL(DOUBLE)                    :: ZM(3)             ! z axis of MCID in basic
      REAL(DOUBLE)                    :: VN(3), EX(3), EY(3), P(3), A(3), B(3)
      REAL(DOUBLE)                    :: RMAG

      THETA = ZERO

      NCORNER = 4
      IF ((NNODE == 3) .OR. (NNODE == 6)) NCORNER = 3

      X  = ZERO
      XC = ZERO
      DO J=1,NCORNER
         CALL GET_ARRAY_ROW_NUM ( 'GRID_ID', 'MCID_ANGLE', NGRID, GRID_ID, GIDS(J), IROW )
         IF (IROW < 1) RETURN
         X(:,J) = RGRID(IROW,1:3)
         XC     = XC + X(:,J)/NCORNER
      ENDDO

! Direction of the "x axis" of MCID in basic. Rectangular system: its x axis. Cylindrical system: the radial direction at the
! mean of the corner grids (checked on MSC 2025.2 files). Spherical system: the radial direction there (no MSC file to check)

      XM = (/ ONE, ZERO, ZERO /)
      DO I=1,NCORD
         IF (CORD(I,2) == MCID) THEN
            XM = (/ RCORD(I,4), RCORD(I,7), RCORD(I,10) /)
            IF (MOD(CORD(I,1),10) /= 1) THEN
               P  = XC - RCORD(I,1:3)
               IF (MOD(CORD(I,1),10) == 2) THEN
                  ZM = (/ RCORD(I,6), RCORD(I,9), RCORD(I,12) /)
                  P  = P - DOT_PRODUCT(P,ZM)*ZM
               ENDIF
               RMAG = DSQRT(DOT_PRODUCT(P,P))
               IF (RMAG > ZERO) XM = P/RMAG
            ENDIF
            EXIT
         ENDIF
      ENDDO

      IF (NCORNER == 3) THEN
         A = X(:,2) - X(:,1)
         B = X(:,3) - X(:,1)
      ELSE
         A = X(:,3) - X(:,1)
         B = X(:,4) - X(:,2)
      ENDIF
      VN = (/ A(2)*B(3) - A(3)*B(2), A(3)*B(1) - A(1)*B(3), A(1)*B(2) - A(2)*B(1) /)
      RMAG = DSQRT(DOT_PRODUCT(VN,VN))
      IF (RMAG == ZERO) RETURN
      VN = VN/RMAG

      EX = X(:,2) - X(:,1)
      EX = EX - DOT_PRODUCT(EX,VN)*VN
      RMAG = DSQRT(DOT_PRODUCT(EX,EX))
      IF (RMAG == ZERO) RETURN
      EX = EX/RMAG
      EY = (/ VN(2)*EX(3) - VN(3)*EX(2), VN(3)*EX(1) - VN(1)*EX(3), VN(1)*EX(2) - VN(2)*EX(1) /)

      P = XM - DOT_PRODUCT(XM,VN)*VN
      IF (DOT_PRODUCT(P,P) == ZERO) RETURN
      THETA = CONV_RAD_DEG*DATAN2( DOT_PRODUCT(P,EY), DOT_PRODUCT(P,EX) )
      IF (THETA == ZERO) THETA = ZERO                      ! DATAN2 can return -0.0; MSC writes 0.0

      END SUBROUTINE MCID_ANGLE

! ##################################################################################################################################

      SUBROUTINE WRITE_EPT

      USE SCONTR, ONLY                :  MPCOMP0, MPCOMP_PLIES, MRPCOMP0, MRPCOMP_PLIES, NPBAR, NPBEAM, NPBUSH, NPCOMP, NPELAS,    &
                                         NPROD, NPSHEAR, NPSHEL, NPSOLID
      USE MODEL_STUF, ONLY            :  PBAR, PBEAM, PBUSH, PCOMP, PELAS, PROD, PSHEAR, PSHEL, PSOLID, RPBAR, RPBEAM, RPBUSH,     &
                                         RPCOMP, RPELAS, RPROD, RPSHEAR, RPSHEL
      USE CONSTANTS_1, ONLY           :  ZERO, ONE

      IMPLICIT NONE

      INTEGER(LONG)                   :: FT                ! Failure theory code
      INTEGER(LONG)                   :: I, J, K
      INTEGER(LONG)                   :: IDUM
      LOGICAL                         :: TAPER             ! .TRUE. for a PBEAM whose end B differs from end A
      INTEGER(LONG)                   :: NPLIES
      INTEGER(LONG), PARAMETER        :: BLANK_Z = 570435385  ! The word MSC Nastran 2025.2 writes for a blank Z1 or Z2 on PSHELL

      REAL(DOUBLE)                    :: TS_T              ! Transverse shear thickness ratio

      CALL BEGIN_TABLE ( 'EPT     ', 105 )

! PBAR:  PID, MID, A, I1, I2, J, NSM, FE, C1, C2, D1, D2, E1, E2, F1, F2, K1, K2, I12   (a PBARL is kept by MYSTRAN as a PBAR)

      CALL BEGIN_REC ( 52, 20, 181 )
      DO I=1,NPBAR
         CALL NEW_ENTRY
         CALL PUTI ( PBAR(I,1) )
         CALL PUTI ( ACTUAL_MID( PBAR(I,2) ) )
         DO J=1,5
            CALL PUTR ( RPBAR(I,J) )
         ENDDO
         CALL PUTR ( ZERO )
         DO J=6,16
            CALL PUTR ( RPBAR(I,J) )
         ENDDO
      ENDDO
      CALL END_REC

! PELAS:  PID, K, GE, S     (the PELAS with a negative ID belong to CELAS2/CELAS4, whose values go on the element record)

      CALL BEGIN_REC ( 302, 3, 46 )
      DO I=1,NPELAS
         IF (PELAS(I,1) <= 0) CYCLE
         CALL NEW_ENTRY
         CALL PUTI ( PELAS(I,1) )
         DO J=1,3
            CALL PUTR ( RPELAS(I,J) )
         ENDDO
      ENDDO
      CALL END_REC

! PROD:  PID, MID, A, J, C, NSM     (the PROD with a negative ID belong to CONROD)

      CALL BEGIN_REC ( 902, 9, 29 )
      DO I=1,NPROD
         IF (PROD(I,1) <= 0) CYCLE
         CALL NEW_ENTRY
         CALL PUTI ( PROD(I,1) )
         CALL PUTI ( ACTUAL_MID( PROD(I,2) ) )
         DO J=1,4
            CALL PUTR ( RPROD(I,J) )
         ENDDO
      ENDDO
      CALL END_REC

! PSHEAR:  PID, MID, T, NSM, F1, F2

      CALL BEGIN_REC ( 1002, 10, 42 )
      DO I=1,NPSHEAR
         CALL NEW_ENTRY
         CALL PUTI ( PSHEAR(I,1) )
         CALL PUTI ( ACTUAL_MID( PSHEAR(I,2) ) )
         DO J=1,4
            CALL PUTR ( RPSHEAR(I,J) )
         ENDDO
      ENDDO
      CALL END_REC

! PBUSH:  PID, K1-K6, B1-B6, GE1, SA, ST, EA, ET     (18 words in the MSC Nastran 2025.2 files)

      CALL BEGIN_REC ( 1402, 14, 37 )
      DO I=1,NPBUSH
         CALL NEW_ENTRY
         CALL PUTI ( PBUSH(I,1) )
         DO J=1,12
            CALL PUTR ( RPBUSH(I,J) )
         ENDDO
         CALL PUTR ( RPBUSH(I,13) )                        ! RPBUSH cols 13-18 are GE1-GE6, cols 19-22 the 4 recovery coefficients
         DO J=19,22
            CALL PUTR ( RPBUSH(I,J) )
         ENDDO
      ENDDO
      CALL END_REC

! PSHELL:  PID, MID1, T, MID2, 12I/T**3, MID3, TS/T, NSM, Z1, Z2, MID4

      CALL BEGIN_REC ( 2302, 23, 283 )
      DO I=1,NPSHEL
         CALL NEW_ENTRY
         TS_T = RPSHEL(I,3)
         IF ((PSHEL(I,6) == 1) .AND. (TS_T == ZERO)) THEN  ! Field was blank: the default
            TS_T = 5.D0/6.D0
         ENDIF
         CALL PUTI ( PSHEL(I,1) )
         CALL PUTI ( ACTUAL_MID( PSHEL(I,2) ) )
         CALL PUTR ( RPSHEL(I,1) )
         CALL PUTI ( ACTUAL_MID( PSHEL(I,3) ) )
         CALL PUTR ( RPSHEL(I,2) )
         CALL PUTI ( ACTUAL_MID( PSHEL(I,4) ) )
         CALL PUTR ( TS_T )
         CALL PUTR ( RPSHEL(I,4) )
         IF (IAND(PSHEL(I,7),1) == 0) THEN                 ! Z1 was blank on the PSHELL: MSC writes this word for a blank
            CALL PUTI ( BLANK_Z )
         ELSE
            CALL PUTR ( RPSHEL(I,5) )
         ENDIF
         IF (IAND(PSHEL(I,7),2) == 0) THEN                 ! Z2 was blank
            CALL PUTI ( BLANK_Z )
         ELSE
            CALL PUTR ( RPSHEL(I,6) )
         ENDIF
         CALL PUTI ( ACTUAL_MID( PSHEL(I,5) ) )
      ENDDO
      CALL END_REC

! PSOLID:  PID, MID, CORDM, IN, STRESS, ISOP, FCTN

      CALL BEGIN_REC ( 2402, 24, 281 )
      DO I=1,NPSOLID
         CALL NEW_ENTRY
         CALL PUTI ( PSOLID(I,1) )
         CALL PUTI ( ACTUAL_MID( PSOLID(I,2) ) )
         CALL PUTI ( PSOLID(I,3) )
         CALL PUTI ( MAX(PSOLID(I,4),0) )
         CALL PUTI ( PSOLID(I,5) )                         ! STRESS: 0 for GRID or blank, 1 for GAUSS
         IF ((PSOLID(I,6) == 1) .OR. (PSOLID(I,6) == -3)) THEN   ! ISOP: FULL or 1 (-3 is MYSTRAN's temporary code for 1)
            CALL PUTI ( 1 )
         ELSE                                              ! REDUCED, 0 or blank
            CALL PUTI ( 0 )
         ENDIF
         CALL PUTI ( TRANSFER( 'SMEC', IDUM ) )
      ENDDO
      CALL END_REC

! PCOMP:  PID, number of plies, Z0, NSM, SB, FT, TREF, GE, then MID, T, THETA, SOUT for each ply
! For LAM = SYM, MSC writes the number of plies on the entry as a negative number and only those plies. MYSTRAN has expanded
! the layup to all of its plies (PCOMP col 5), so the first half of them is written
! Failure theory: MSC 1 = HILL, 2 = HOFF, 3 = TSAI, 4 = STRN  (MYSTRAN 1 = HILL, 2 = HOFF, 3 = TSAI, 4 = STRE, 5 = STRN)

      CALL BEGIN_REC ( 2706, 27, 287 )
      DO I=1,NPCOMP
         CALL NEW_ENTRY
         NPLIES = PCOMP(I,5)
         FT     = PCOMP(I,3)
         IF      (FT == 5) THEN
            FT = 4
         ELSE IF (FT == 4) THEN
            FT = 0
         ENDIF
         CALL PUTI ( PCOMP(I,1) )
         IF ((PCOMP(I,4) == 1) .AND. (MOD(NPLIES,2) == 0)) THEN
            NPLIES = NPLIES/2
            CALL PUTI ( -NPLIES )
         ELSE
            CALL PUTI ( NPLIES )
         ENDIF
         CALL PUTR ( RPCOMP(I,1) )
         CALL PUTR ( RPCOMP(I,2) )
         CALL PUTR ( RPCOMP(I,3) )
         CALL PUTI ( FT )
         CALL PUTR ( RPCOMP(I,4) )
         CALL PUTR ( RPCOMP(I,5) )
         DO K=1,NPLIES
            CALL PUTI ( ACTUAL_MID( PCOMP(I,MPCOMP0+MPCOMP_PLIES*(K-1)+1) ) )
            CALL PUTR ( RPCOMP(I,MRPCOMP0+MRPCOMP_PLIES*(K-1)+1) )
            CALL PUTR ( RPCOMP(I,MRPCOMP0+MRPCOMP_PLIES*(K-1)+2) )
            CALL PUTI ( PCOMP(I,MPCOMP0+MPCOMP_PLIES*(K-1)+2) )
         ENDDO
      ENDDO
      CALL END_REC

! PBEAM:  PID, MID, number of segments, constant section flag, 0., then 11 stations of
!            SO, X/XB, A, I1, I2, I12, J, NSM, C1, C2, D1, D2, E1, E2, F1, F2
!         (end A in station 1, end B in station 11, the others zero), then
!            K1, K2, S1, S2, NSIA, NSIB, CWA, CWB, M1A, M2A, M1B, M2B, N1A, N2A, N1B, N2B

      CALL BEGIN_REC ( 5402, 54, 262 )
      DO I=1,NPBEAM
         CALL NEW_ENTRY
         CALL PUTI ( PBEAM(I,1) )
         CALL PUTI ( ACTUAL_MID( PBEAM(I,2) ) )
         CALL PUTI ( 1 )
         TAPER = .NOT.ALL( RPBEAM(I,16:21) == RPBEAM(I,1:6) )
         IF (TAPER) THEN                                   ! Word 4: 1 for a constant section, 2 for a tapered one (MSC)
            CALL PUTI ( 2 )
         ELSE
            CALL PUTI ( 1 )
         ENDIF
         CALL PUTR ( ZERO )
         DO K=1,11
            IF      (K == 1) THEN
               CALL PUTR ( ONE )
               CALL PUTR ( ZERO )
               DO J=1,14
                  CALL PUTR ( RPBEAM(I,J) )
               ENDDO
            ELSE IF ((K == 11) .OR. ((K == 2) .AND. TAPER)) THEN  ! Tapered: MSC also has the end B station as station 2
               CALL PUTR ( ONE )
               CALL PUTR ( ONE )
               DO J=16,29                                  ! RPBEAM col 15 is X/XB of this station (end B)
                  CALL PUTR ( RPBEAM(I,J) )
               ENDDO
            ELSE
               DO J=1,16
                  CALL PUTR ( ZERO )
               ENDDO
            ENDIF
         ENDDO
         DO J=30,45
            CALL PUTR ( RPBEAM(I,J) )
         ENDDO
      ENDDO
      CALL END_REC

      CALL END_TABLE

      END SUBROUTINE WRITE_EPT

! ##################################################################################################################################

      SUBROUTINE WRITE_MPT

      USE SCONTR, ONLY                :  NMATL
      USE MODEL_STUF, ONLY            :  MATL, RMATL

      IMPLICIT NONE

      INTEGER(LONG)                   :: I, J

      CALL BEGIN_TABLE ( 'MPT     ', 104 )

! MAT1:  MID, E, G, NU, RHO, A, TREF, GE, ST, SC, SS, MCSID

      CALL BEGIN_REC ( 103, 1, 77 )
      DO I=1,NMATL
         IF (MATL(I,2) /= 1) CYCLE
         CALL NEW_ENTRY
         CALL PUTI ( MATL(I,1) )
         DO J=1,10
            CALL PUTR ( RMATL(I,J) )
         ENDDO
         CALL PUTI ( 0 )
      ENDDO
      CALL END_REC

! MAT2:  MID, G11, G12, G13, G22, G23, G33, RHO, A1, A2, A12, TREF, GE, ST, SC, SS, MCSID, 6 words (zero)
!        (23 words in the MSC Nastran 2025.2 files)

      CALL BEGIN_REC ( 203, 2, 78 )
      DO I=1,NMATL
         IF (MATL(I,2) /= 2) CYCLE
         CALL NEW_ENTRY
         CALL PUTI ( MATL(I,1) )
         DO J=1,15
            CALL PUTR ( RMATL(I,J) )
         ENDDO
         DO J=1,7
            CALL PUTI ( 0 )
         ENDDO
      ENDDO
      CALL END_REC

! MAT8:  MID, E1, E2, NU12, G12, G1Z, G2Z, RHO, A1, A2, TREF, XT, XC, YT, YC, S, GE, F12, STRN

      CALL BEGIN_REC ( 2503, 25, 288 )
      DO I=1,NMATL
         IF (MATL(I,2) /= 8) CYCLE
         CALL NEW_ENTRY
         CALL PUTI ( MATL(I,1) )
         DO J=1,18
            CALL PUTR ( RMATL(I,J) )
         ENDDO
      ENDDO
      CALL END_REC

! MAT9:  MID, G11 ... G66 (21 terms), RHO, A1-A6, TREF, GE, 25 words (zero)     (56 words in the MSC Nastran 2025.2 files)

      CALL BEGIN_REC ( 2603, 26, 300 )
      DO I=1,NMATL
         IF (MATL(I,2) /= 9) CYCLE
         CALL NEW_ENTRY
         CALL PUTI ( MATL(I,1) )
         DO J=1,30
            CALL PUTR ( RMATL(I,J) )
         ENDDO
         DO J=1,25
            CALL PUTI ( 0 )
         ENDDO
      ENDDO
      CALL END_REC

      CALL END_TABLE

      END SUBROUTINE WRITE_MPT

   END MODULE OP2_MODEL_TABLES
