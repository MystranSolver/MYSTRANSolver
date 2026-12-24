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

      MODULE CC_OUTPUT_DESCRIBERS

      USE PENTIUM_II_KIND, ONLY         :  BYTE, LONG
      USE SCONTR, ONLY                  :  CC_CMD_DESCRIBERS

      IMPLICIT NONE

      SAVE

      ! The following are the default values for the Case Control command
      ! describers.  These are used to check the values in parens () in Case
      ! Control entries to see if they are valid for MYSTRAN.  The ones below
      ! are ones MYSTRAN honors.  If other values are encountered in the user's
      !  Case Control, warning messages are written to the MYSTRAN output file.

      CHARACTER(LEN(CC_CMD_DESCRIBERS)) :: ACCE_SORT = 'SORT1   '
      LOGICAL                           :: ACCE_F06  = .TRUE.
      CHARACTER(LEN(CC_CMD_DESCRIBERS)) :: ACCE_MAG  = 'MAG     '

      CHARACTER(LEN(CC_CMD_DESCRIBERS)) :: DISP_SORT = 'SORT1   '
      LOGICAL                           :: DISP_F06  = .TRUE.
      CHARACTER(LEN(CC_CMD_DESCRIBERS)) :: DISP_MAG  = 'MAG     '

      CHARACTER(LEN(CC_CMD_DESCRIBERS)) :: GPFO_SORT = 'SORT1   '
      LOGICAL                           :: GPFO_F06  = .TRUE.

      CHARACTER(LEN(CC_CMD_DESCRIBERS)) :: MPCF_SORT = 'SORT1   '
      LOGICAL                           :: MPCF_F06  = .TRUE.
      CHARACTER(LEN(CC_CMD_DESCRIBERS)) :: MPCF_MAG  = 'MAG     '

      CHARACTER(LEN(CC_CMD_DESCRIBERS)) :: OLOA_SORT = 'SORT1   '
      LOGICAL                           :: OLOA_F06  = .TRUE.
      CHARACTER(LEN(CC_CMD_DESCRIBERS)) :: OLOA_MAG  = 'MAG     '

      CHARACTER(LEN(CC_CMD_DESCRIBERS)) :: SPCF_SORT = 'SORT1   '
      LOGICAL                           :: SPCF_F06  = .TRUE.
      CHARACTER(LEN(CC_CMD_DESCRIBERS)) :: SPCF_MAG  = 'MAG     '

      CHARACTER(LEN(CC_CMD_DESCRIBERS)) :: FORC_SORT = 'SORT1   '
      LOGICAL                           :: FORC_F06  = .TRUE.
      CHARACTER(LEN(CC_CMD_DESCRIBERS)) :: FORC_MAG  = 'MAG     '
      CHARACTER(LEN(CC_CMD_DESCRIBERS)) :: FORC_LOC  = 'CENTER  '

      CHARACTER(LEN(CC_CMD_DESCRIBERS)) :: STRN_SORT = 'SORT1   '
      LOGICAL                           :: STRN_F06  = .TRUE.
      CHARACTER(LEN(CC_CMD_DESCRIBERS)) :: STRN_MAG  = 'MAG     '
      CHARACTER(LEN(CC_CMD_DESCRIBERS)) :: STRN_OPT  = 'VONMISES'
      CHARACTER(LEN(CC_CMD_DESCRIBERS)) :: STRN_CUR  = 'STRCUR  '
      CHARACTER(LEN(CC_CMD_DESCRIBERS)) :: STRN_LOC  = 'CENTER  '

      CHARACTER(LEN(CC_CMD_DESCRIBERS)) :: STRE_SORT = 'SORT1   '
      LOGICAL                           :: STRE_F06  = .TRUE.
      CHARACTER(LEN(CC_CMD_DESCRIBERS)) :: STRE_MAG  = 'MAG     '
      CHARACTER(LEN(CC_CMD_DESCRIBERS)) :: STRE_OPT  = 'VONMISES'
      CHARACTER(LEN(CC_CMD_DESCRIBERS)) :: STRE_LOC  = 'CENTER  '

! Device code of each output request, by subcase, for the OP2 result headers: 1 PRINT (or no option), 2 PLOT, 4 PUNCH, added up.
! Col 1 DISP, 2 OLOAD, 3 SPCF, 4 MPCF, 5 GPFORCE, 6 FORCE, 7 STRESS, 8 STRAIN, 9 ACCEL. Row = internal subcase number.
! Set by subr SET_OP2_DEVICE when Case Control is read; read with function OP2_DEVICE_CODE

      INTEGER(LONG), ALLOCATABLE        :: OP2_DEV(:,:)
      INTEGER(LONG), ALLOCATABLE        :: OP2_SET(:,:)        ! Set ID of each request (-1 for ALL), same rows and cols

      CONTAINS

! ##################################################################################################################################
      FUNCTION OP2_DEVICE_CODE ( KIND_NUM, ISUBCASE )

! Device code for the header of an OP2 result block: KIND_NUM is the col of OP2_DEV (see above), ISUBCASE the subcase ID

      USE PENTIUM_II_KIND, ONLY       :  LONG
      USE SCONTR, ONLY                :  NSUB
      USE MODEL_STUF, ONLY            :  SCNUM

      IMPLICIT NONE

      INTEGER(LONG), INTENT(IN)       :: KIND_NUM, ISUBCASE
      INTEGER(LONG)                   :: OP2_DEVICE_CODE
      INTEGER(LONG)                   :: I

      OP2_DEVICE_CODE = 1
      IF (.NOT.ALLOCATED(OP2_DEV)) RETURN
      IF (.NOT.ALLOCATED(SCNUM))   RETURN
      IF ((KIND_NUM < 1) .OR. (KIND_NUM > SIZE(OP2_DEV,2))) RETURN
      DO I=1,MIN(NSUB,SIZE(SCNUM),SIZE(OP2_DEV,1))
         IF (SCNUM(I) == ISUBCASE) THEN
            IF (OP2_DEV(I,KIND_NUM) > 0) OP2_DEVICE_CODE = OP2_DEV(I,KIND_NUM)
            EXIT
         ENDIF
      ENDDO

      END FUNCTION OP2_DEVICE_CODE

! ##################################################################################################################################
      FUNCTION OP2_REQUEST_SET ( KIND_NUM, ISUBCASE )

! Set ID of an output request (-1 for ALL): KIND_NUM is the col of OP2_SET (see above), ISUBCASE the subcase ID

      USE PENTIUM_II_KIND, ONLY       :  LONG
      USE SCONTR, ONLY                :  NSUB
      USE MODEL_STUF, ONLY            :  SCNUM

      IMPLICIT NONE

      INTEGER(LONG), INTENT(IN)       :: KIND_NUM, ISUBCASE
      INTEGER(LONG)                   :: OP2_REQUEST_SET
      INTEGER(LONG)                   :: I

      OP2_REQUEST_SET = -1
      IF (.NOT.ALLOCATED(OP2_SET)) RETURN
      IF (.NOT.ALLOCATED(SCNUM))   RETURN
      IF ((KIND_NUM < 1) .OR. (KIND_NUM > SIZE(OP2_SET,2))) RETURN
      DO I=1,MIN(NSUB,SIZE(SCNUM),SIZE(OP2_SET,1))
         IF (SCNUM(I) == ISUBCASE) THEN
            OP2_REQUEST_SET = OP2_SET(I,KIND_NUM)
            EXIT
         ENDIF
      ENDDO

      END FUNCTION OP2_REQUEST_SET

      END MODULE CC_OUTPUT_DESCRIBERS
