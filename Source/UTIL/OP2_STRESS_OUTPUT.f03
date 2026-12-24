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

   MODULE OP2_STRESS_OUTPUT

   USE OP2_GEOMETRY_OUTPUT, ONLY :  END_OP2_TABLE, WRITE_ITABLE, WRITE_TABLE_HEADER, OP2_MSC_LOAD_SET, OP2_MSC_HEADER_TEXT

   IMPLICIT NONE

   PRIVATE

   PUBLIC :: SET_OST_TABLE_NAME, SET_OES_TABLE_NAME, SET_OESC_TABLE_NAME, WRITE_OES3_STATIC, GET_STRESS_CODE

   CONTAINS

!==================================================================================================
      SUBROUTINE SET_OST_TABLE_NAME (ETYPE, TABLE_NAME, ITABLE)
      ! strain table writer
      USE PENTIUM_II_KIND, ONLY        :  BYTE, LONG
      CHARACTER(8*BYTE), INTENT(IN)    :: ETYPE          ! name of element type
      CHARACTER(8*BYTE), INTENT(INOUT) :: TABLE_NAME     ! name of the op2 table name
      INTEGER(LONG),INTENT(INOUT)      :: ITABLE         ! the subtable
      CALL SET_OES_OST_TABLE_NAME (ETYPE, TABLE_NAME, ITABLE, "OSTR1X  ", "OSTR1X  ")
      END SUBROUTINE SET_OST_TABLE_NAME
!==================================================================================================

      SUBROUTINE SET_OES_TABLE_NAME (ETYPE, TABLE_NAME, ITABLE)
      ! stress table writer
      USE PENTIUM_II_KIND, ONLY        :  BYTE, LONG
      CHARACTER(8*BYTE), INTENT(IN)    :: ETYPE          ! name of element type
      CHARACTER(8*BYTE), INTENT(INOUT) :: TABLE_NAME     ! name of the op2 table name
      INTEGER(LONG),INTENT(INOUT)      :: ITABLE         ! the subtable
      IF (ETYPE == 'ELAS4   ') RETURN                      ! No stress block is written for CELAS4 (as MSC), so open no table for it
      CALL SET_OES_OST_TABLE_NAME (ETYPE, TABLE_NAME, ITABLE, "OES1X1  ", "OES1X1  ")   ! MSC: bars are in OES1X1 too
      END SUBROUTINE SET_OES_TABLE_NAME
!==================================================================================================

      SUBROUTINE SET_OES_OST_TABLE_NAME (ETYPE, TABLE_NAME, ITABLE, TABLE_NAME_BAR, TABLE_NAME_SHELL_SOLID)
      ! initializes the OES/OST table name
      ! updates ITABLE and TABLE_NAME
      !
      ! TODO: mak sure the TABLE_NAME_NEW is correct...
      !
      USE PENTIUM_II_KIND, ONLY        :  BYTE, LONG
      USE IOUNT1, ONLY                 :  ERR

      CHARACTER(8*BYTE), INTENT(IN)    :: ETYPE          ! name of element type
      CHARACTER(8*BYTE), INTENT(INOUT) :: TABLE_NAME     ! name of the op2 table name
      CHARACTER(8*BYTE), INTENT(IN)    :: TABLE_NAME_BAR ! name of table for bars
      CHARACTER(8*BYTE), INTENT(IN)    :: TABLE_NAME_SHELL_SOLID ! name of table for shells and solids
      INTEGER(LONG),INTENT(INOUT)      :: ITABLE         ! the subtable
      CHARACTER(8*BYTE)                :: TABLE_NAME_NEW ! name of the op2 table name
      LOGICAL                          :: RETURN_FLAG    ! return from the subroutine early

 1    FORMAT("*DEBUG:      OUTPUT2_WRITE_STRESS: ", A)
 2    FORMAT("*DEBUG:      OUTPUT2_WRITE_STRESS: ", A, "; TABLE_NAME= ", A,";ITABLE=", I8)
 3    FORMAT("*DEBUG:      OUTPUT2_WRITE_STRESS: ", A, " ",A)
      RETURN_FLAG = .TRUE.
      IF      ((ETYPE == 'BAR     ') .OR. (ETYPE == 'BEAM    ')) THEN
        TABLE_NAME_NEW= TABLE_NAME_BAR !"OES1X   "
        RETURN_FLAG = .FALSE.
      ELSE IF ((ETYPE == 'ELAS1   ') .OR. (ETYPE == 'ELAS2   ') .OR. (ETYPE == 'ELAS3   ') .OR. (ETYPE == 'ELAS4   ') .OR.         &
               (ETYPE == 'BUSH    ') .OR. (ETYPE == 'ROD     ') .OR.                                                               &
               (ETYPE == 'TRIA3   ') .OR. (ETYPE == 'QUAD4   ') .OR. (ETYPE == 'SHEAR   ') .OR.                                    &
               (ETYPE == 'TRIA6   ') .OR. (ETYPE == 'QUAD8   ') .OR.                                                                  &
               (ETYPE == 'HEXA8   ') .OR. (ETYPE == 'PENTA6  ') .OR. (ETYPE == 'TETRA4  ') .OR.                                    &
               (ETYPE == 'HEXA20  ') .OR. (ETYPE == 'PENTA15 ') .OR. (ETYPE == 'TETRA10 ')) THEN
        TABLE_NAME_NEW= TABLE_NAME_SHELL_SOLID !"OES1X1  "
        WRITE(ERR,3) "OES1X1 found",ETYPE
        RETURN_FLAG = .FALSE.
      ELSE
        WRITE(ERR,3) "ERROR STATE",ETYPE
        ! we're now in an error state
        ! also let's close the old table
        TABLE_NAME_NEW= "OES ERR "
        IF (ITABLE < -1) THEN
          WRITE(ERR,2) "closing stress table", TABLE_NAME,ITABLE
          CALL END_OP2_TABLE(ITABLE)   ! close the previous
        ENDIF
!        WRITE(ERR,2) "invalidated tableA",TABLE_NAME,ITABLE
        ITABLE = 0
      ENDIF

      IF (RETURN_FLAG) THEN
        !WRITE(ERR,1) "early return"
        TABLE_NAME = TABLE_NAME_NEW
      ELSE
        !WRITE(ERR,1) "will write table header"
        IF (TABLE_NAME /= TABLE_NAME_NEW) THEN
        ! first let's find out if we need to close off the previous table
          IF (ITABLE < -1) THEN
            WRITE(ERR,2) "closing stress table",TABLE_NAME,ITABLE
            CALL END_OP2_TABLE(ITABLE)   ! close the previous
          ENDIF
          ! we're now at the beginning
          TABLE_NAME = TABLE_NAME_NEW
          ITABLE = -1
          WRITE(ERR,2) "will create stress table",TABLE_NAME,ITABLE
        ENDIF

        ! if we started/restarted, we need to write the TABLE_NAME
        IF (ITABLE == -1) THEN
          WRITE(ERR,2) "creating stress table",TABLE_NAME,ITABLE
          CALL WRITE_TABLE_HEADER(TABLE_NAME)
          ITABLE = -3
        ENDIF
      ENDIF

100   END SUBROUTINE SET_OES_OST_TABLE_NAME


! ##################################################################################################################################
      SUBROUTINE SET_OESC_TABLE_NAME(TABLE_NAME, ITABLE)
      ! initializes the OES1C table name
      ! updates ITABLE and TABLE_NAME
      !
      ! TODO: mak sure the TABLE_NAME_NEW is correct...
      !
      USE PENTIUM_II_KIND, ONLY        :  BYTE, LONG
      !USE IOUNT1, ONLY                 :  ERR

      !CHARACTER(8*BYTE), INTENT(IN)    :: ETYPE          ! name of element type
      CHARACTER(8*BYTE), INTENT(INOUT) :: TABLE_NAME     ! name of the op2 table name
      !CHARACTER(8*BYTE)                :: TABLE_NAME_NEW ! name of the op2 table name
      INTEGER(LONG)                    :: ITABLE         ! the subtable
      !LOGICAL                          :: RETURN_FLAG    ! return from the subroutine early
      IF (ITABLE == 0) THEN
          CALL WRITE_TABLE_HEADER(TABLE_NAME)
          ITABLE = -3
      ENDIF
      END SUBROUTINE SET_OESC_TABLE_NAME

! ##################################################################################################################################
      SUBROUTINE WRITE_OES3_STATIC(ITABLE, ISUBCASE, DEVICE_CODE, ELEM_TYPE, NUM_WIDE, STRESS_CODE, &
                                   TITLE, SUBTITLE, LABEL, FIELD5_INT_MODE, FIELD6_EIGENVALUE)
!
!      Parameters
!      ==========
!      op2 : file int
!         the file pointer
!      itable : int
!         the subtable number
!          - starts as -3, -5, ...
!          - ends as -4, -6, ...
!      isubcase : int
!         the subcase id (from the bulk data deck)
!      etype : int
!         element type
!      num_wide : int
!         the number of fields in each element
!      stress_code : int
!         0 : stress???
!         1 : strain???
!
      USE PENTIUM_II_KIND, ONLY       :  BYTE, LONG, DOUBLE
      USE SCONTR, ONLY                :  SOL_NAME
      USE NONLINEAR_PARAMS, ONLY      :  LOAD_ISTEP
      IMPLICIT NONE
      INTEGER(LONG), INTENT(INOUT) :: ITABLE               ! an OP2 subtable counter
      INTEGER(LONG), INTENT(IN) :: ISUBCASE                ! the subcase ID
      INTEGER(LONG), INTENT(IN) :: DEVICE_CODE             ! PLOT, PRINT, PUNCH flag
      INTEGER(LONG), INTENT(IN) :: ELEM_TYPE               ! the element type ID
      INTEGER(LONG), INTENT(IN) :: NUM_WIDE                ! the number of words per element
      INTEGER(LONG), INTENT(IN) :: STRESS_CODE             ! flag for von_mises/max_shear/octehedral and fiber_distance/strain_curvature
      CHARACTER(LEN=128), INTENT(IN) :: TITLE              ! the model TITLE
      CHARACTER(LEN=128), INTENT(IN) :: SUBTITLE           ! the subcase SUBTITLE
      CHARACTER(LEN=128), INTENT(IN) :: LABEL              ! the subcase LABEL
      INTEGER(LONG), INTENT(IN)      :: FIELD5_INT_MODE
      REAL(DOUBLE), INTENT(IN)       :: FIELD6_EIGENVALUE
      INTEGER(LONG)                  :: FORMAT_CODE, ANALYSIS_CODE
      INTEGER(LONG)                  :: S_CODE              ! The stress/strain code written to the OP2 (as MSC Nastran sets it)
!      The analysis code follows the solution type (as for the grid, force and grid point force tables); it used to be
!      1 (static) for every solution, which labelled modal, buckling and nonlinear element results as static.
      ANALYSIS_CODE = 1
      IF      (SOL_NAME(1:5) == 'MODES') THEN
         ANALYSIS_CODE = 2                                  ! real eigenvalues
      ELSE IF ((SOL_NAME(1:8) == 'BUCKLING') .AND. (LOAD_ISTEP == 2)) THEN
         ANALYSIS_CODE = 8                                  ! buckling eigenvectors (the preload pass is static)
         IF ((ELEM_TYPE >= 95) .AND. (ELEM_TYPE <= 98)) THEN  ! Ply tables (types 95-98): MSC Nastran 2025.2 labels them with
            ANALYSIS_CODE = 2                               ! analysis code 2 in a buckling subcase (its other tables have 8)
         ENDIF
      ELSE IF (SOL_NAME(1:8) == 'NLSTATIC') THEN
         ANALYSIS_CODE = 10                                 ! nonlinear statics
      ENDIF

      ! LSDVMN
      !FIELD5 = 0

!      static is real
      FORMAT_CODE = 1
      CALL MSC_STRESS_CODE ( ELEM_TYPE, STRESS_CODE, S_CODE )
      CALL WRITE_OES3(ITABLE, ANALYSIS_CODE, ISUBCASE, DEVICE_CODE, FORMAT_CODE, ELEM_TYPE, NUM_WIDE, S_CODE,            &
                      TITLE, LABEL, SUBTITLE, FIELD5_INT_MODE, FIELD6_EIGENVALUE)
      END SUBROUTINE WRITE_OES3_STATIC

! ##################################################################################################################################
      SUBROUTINE MSC_STRESS_CODE ( ELEM_TYPE, STRESS_CODE, S_CODE )
!     The stress/strain code (word 11 of the table header) as MSC Nastran writes it (checked on MSC 2025.2 OP2 files). A reader
!     such as pyNastran uses it to decide what the table holds, so it has to be the same for the same content:
!
!                                             stress     strain
!        shells (CQUAD4, CTRIA3, CQUAD8, CTRIA6)   1     11 (curvatures) or 15 (fiber distances)
!        solids                                    1     11
!        (shells and solids: 1 less with the max shear option, see the end of this subr)
!        composite plies                           0     14
!        rods, bars, springs, bushes, shear panel  0     10
!
!     Bits: 1 = von Mises (0 = max shear), 2 and 8 = strain, 4 = fiber distance (0 = curvature).
!     STRESS_CODE comes from subr GET_STRESS_CODE: only its strain bit and, for shell strains, its fiber distance bit are kept.

      USE PENTIUM_II_KIND, ONLY       :  LONG
      USE CC_OUTPUT_DESCRIBERS, ONLY  :  STRE_OPT, STRN_OPT
      IMPLICIT NONE
      INTEGER(LONG), INTENT(IN)       :: ELEM_TYPE          ! MSC element type number
      INTEGER(LONG), INTENT(IN)       :: STRESS_CODE        ! Code built by the calling subr
      INTEGER(LONG), INTENT(OUT)      :: S_CODE             ! Code to write
      LOGICAL                         :: IS_STRAIN, IS_FIBER

      IS_STRAIN = (IAND(STRESS_CODE,2) /= 0)
      IS_FIBER  = (IAND(STRESS_CODE,4) /= 0)

      SELECT CASE (ELEM_TYPE)
         CASE (33, 74, 64, 75, 144)                         ! CQUAD4, CTRIA3, CQUAD8, CTRIA6, CQUAD4 with corner output
            S_CODE = 1
            IF (IS_STRAIN) THEN
               S_CODE = 11
               IF (IS_FIBER) S_CODE = 15
            ENDIF
         CASE (39, 67, 68)                                  ! CTETRA, CHEXA, CPENTA
            S_CODE = 1
            IF (IS_STRAIN) S_CODE = 11
         CASE (95, 96, 97, 98)                              ! Composite plies of CQUAD4, CQUAD8, CTRIA3, CTRIA6
            S_CODE = 0
            IF (IS_STRAIN) S_CODE = 14
         CASE DEFAULT                                       ! CROD, CONROD, CBAR, CBEAM, CELAS1-4, CBUSH, CSHEAR
            S_CODE = 0
            IF (IS_STRAIN) S_CODE = 10
      END SELECT

!     Shells and solids with the max shear option (STRESS(SHEAR) or (MAXS), STRAIN(SHEAR)): the von Mises bit is off, so
!     shells are 0 for stress and 10 or 14 for strain, solids 0 and 10 (MSC 2025.2 files). Ply codes do not change.
      SELECT CASE (ELEM_TYPE)
         CASE (33, 74, 64, 75, 144, 39, 67, 68)
            IF (IS_STRAIN) THEN
               IF (STRN_OPT(1:8) /= 'VONMISES') S_CODE = S_CODE - 1
            ELSE
               IF (STRE_OPT(1:8) /= 'VONMISES') S_CODE = S_CODE - 1
            ENDIF
      END SELECT

      END SUBROUTINE MSC_STRESS_CODE

! ##################################################################################################################################
      SUBROUTINE WRITE_OES3(ITABLE, ANALYSIS_CODE, ISUBCASE, DEVICE_CODE, FORMAT_CODE, ELEM_TYPE, NUM_WIDE, STRESS_CODE, &
                            TITLE, LABEL, SUBTITLE, FIELD5_INT_MODE, FIELD6_EIGENVALUE)
!      Parameters
!      ==========
!      analysis_code
!        the solution type flag
!      approach_code
!        ???
      USE PENTIUM_II_KIND, ONLY       :  BYTE, LONG, DOUBLE
      USE IOUNT1, ONLY                :  ERR,OP2
      USE SCONTR, ONLY                :  SOL_NAME
      IMPLICIT NONE
      INTEGER(LONG), INTENT(INOUT) :: ITABLE               ! an OP2 subtable counter
      INTEGER(LONG), INTENT(IN) :: ANALYSIS_CODE           ! static, modal, time, freq, etc. flag
      INTEGER(LONG), INTENT(IN) :: ISUBCASE                ! the subcase ID
      INTEGER(LONG), INTENT(IN) :: DEVICE_CODE             ! PLOT, PRINT, PUNCH flag
      INTEGER(LONG), INTENT(IN) :: ELEM_TYPE               ! the element type ID
      INTEGER(LONG), INTENT(IN) :: FORMAT_CODE
      INTEGER(LONG), INTENT(IN) :: NUM_WIDE                ! the number of words per element
      INTEGER(LONG), INTENT(IN) :: STRESS_CODE             ! flag for von_mises/max_shear/octehedral and fiber_distance/strain_curvature

      CHARACTER(LEN=128), INTENT(IN) :: TITLE              ! the model TITLE
      CHARACTER(LEN=128), INTENT(IN) :: SUBTITLE           ! the subcase SUBTITLE
      CHARACTER(LEN=128), INTENT(IN) :: LABEL              ! the subcase LABEL

      CHARACTER(LEN=128) :: TITLE2                 ! the subcase TITLE
      CHARACTER(LEN=128) :: SUBTITLE2              ! the subcase SUBTITLE
      CHARACTER(LEN=128) :: LABEL2                 ! the subcase LABEL

      INTEGER(LONG), INTENT(IN) :: FIELD5_INT_MODE
      REAL(DOUBLE), INTENT(IN)  :: FIELD6_EIGENVALUE
      REAL(DOUBLE)              :: FIELD7
      INTEGER(LONG)             :: APPROACH_CODE
      INTEGER(LONG)             :: TABLE_CODE, LOAD_SET, THERMAL, ACOUSTIC_FLAG
      INTEGER(LONG)             :: WORD14
      TITLE2 = TITLE(1:100)
      SUBTITLE2 = SUBTITLE(1:67)
      LABEL2 = LABEL(1:100)
      CALL OP2_MSC_HEADER_TEXT ( ISUBCASE, TITLE2, SUBTITLE2, LABEL2 )

      CALL WRITE_ITABLE(ITABLE)  ! write the -3, -5, ... subtable header
 1    FORMAT("WRITE_OES3: ITABLE_START=",I8)
      WRITE(ERR,1) ITABLE

      IF ((ANALYSIS_CODE == 1) .OR. (ANALYSIS_CODE == 10)) THEN
        ! statics
        FIELD7 = 0.0
      ELSE
         ! frequency in radians
         FIELD7 = SQRT(ABS(FIELD6_EIGENVALUE))
      ENDIF

      WRITE(OP2) 146
      ! stress/strain only
      TABLE_CODE = 5

      ! Word 8: LOAD set ID in statics, else 0.  Word 7: 0 in modes and buckling.  Word 14: 3 for CQUAD4 with corner output (type 144)
      ! (MSC Nastran 2025.2 files)
      CALL OP2_MSC_LOAD_SET ( ISUBCASE, ANALYSIS_CODE, LOAD_SET )
      IF ((ANALYSIS_CODE == 2) .OR. (ANALYSIS_CODE == 8)) FIELD7 = 0.0   ! Modes and buckling
      WORD14 = 0
      IF (ELEM_TYPE == 144) WORD14 = 3

      ! we're not doing acoustic
      ACOUSTIC_FLAG = 0

      ! not always 0 for stress, but for now
      THERMAL = 0

      APPROACH_CODE = ANALYSIS_CODE * 10 + DEVICE_CODE
2     FORMAT(" APPROACH_CODE=",I4," TABLE_CODE=",I4," ELEM_TYPE=",I4," ISUBCASE=",I4)
      ! 584 bytes
      WRITE(ERR,2) APPROACH_CODE, TABLE_CODE, ELEM_TYPE, ISUBCASE
      WRITE(OP2) APPROACH_CODE, TABLE_CODE, ELEM_TYPE, ISUBCASE, FIELD5_INT_MODE, &
            REAL(FIELD6_EIGENVALUE, 4), REAL(FIELD7, 4),                          &
            LOAD_SET, FORMAT_CODE, NUM_WIDE, &
            STRESS_CODE, ACOUSTIC_FLAG, 0, WORD14, 0, &
            0, 0, 0, 0, 0, &
            0, 0, THERMAL, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, &
            0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, &
            0, 0, 0, 0, &
            TITLE2, SUBTITLE2, LABEL2

      ITABLE = ITABLE - 1        ! flip it to -4, -6, ... so we don't have to do this later
 3    FORMAT("WRITE_OES3: ITABLE_END=",I8)
      WRITE(ERR,3) ITABLE
      CALL WRITE_ITABLE(ITABLE)
      ITABLE = ITABLE - 1
      END SUBROUTINE WRITE_OES3



! ##################################################################################################################################
      SUBROUTINE GET_STRESS_CODE(STRESS_CODE, IS_VON_MISES, IS_STRAIN, IS_FIBER_DISTANCE)
      ! bit description
      ! 1   is_von_mises (vs. is_max_shear)
      ! 2   is_strain (vs is_stress)
      ! 3   is_strain_curvature (vs. is_fiber_distance)
      ! 4   is_strain (vs is_stress)
      ! 5   material coordinate system flag
      ! stress_bits[1] = 0 -> is_max_shear=True       isVonMises=False
      ! stress_bits[1] = 1 -> is_max_shear=False      isVonMises=True
      ! stress_bits[2] = 0 -> is_stress=True        is_strain=False
      ! stress_bits[3] = 0 -> isFiberCurvature=True isFiberDistance=False
      ! stress_bits[4] = 0 -> duplicate of Bit[1] (stress/strain)
      ! stress_bits[5] = 0 -> material coordinate system flag

      ! s_code =  0 -> stress_bits = [0,0,0,0,0]
      ! s_code =  1 -> stress_bits = [0,0,0,0,1]
      ! s_code =  2 -> stress_bits = [0,0,0,1,0]
      ! s_code =  3 -> stress_bits = [0,0,0,1,1]
      ! etc.
      ! s_code = 32 -> stress_bits = [1,1,1,1,1]
      USE PENTIUM_II_KIND, ONLY       :  BYTE, LONG, DOUBLE
      IMPLICIT NONE
      INTEGER(LONG), INTENT(INOUT)          :: STRESS_CODE
      INTEGER(LONG), INTENT(IN)             :: IS_VON_MISES
      INTEGER(LONG), INTENT(IN)             :: IS_STRAIN
      INTEGER(LONG), INTENT(IN)             :: IS_FIBER_DISTANCE
      INTEGER(LONG)                         :: MATERIAL_FLAG
      MATERIAL_FLAG = 0
      STRESS_CODE = IS_VON_MISES + 2*IS_STRAIN + 4*IS_FIBER_DISTANCE + 8*IS_STRAIN + 16*MATERIAL_FLAG
      END SUBROUTINE GET_STRESS_CODE

! ##################################################################################################################################

   END MODULE OP2_STRESS_OUTPUT
