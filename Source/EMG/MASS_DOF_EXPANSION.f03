! #################################################################################################################################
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

   MODULE MASS_DOF_EXPANSION

   IMPLICIT NONE

   PRIVATE

   PUBLIC :: EXPAND_MASS_DOFS

   CONTAINS
      SUBROUTINE EXPAND_MASS_DOFS ( M_1DOF )

! Copies per-node mass values to all 3 of each node's translational DOFs in the element mass matrix ME.

      USE PENTIUM_II_KIND, ONLY       :  DOUBLE, LONG
      USE IOUNT1, ONLY                :  ERR, F06, WRT_ERR
      USE MODEL_STUF, ONLY            :  EID, ELGP, EMG_IFE, EMG_RFE, ERR_SUB_NAM, ME, NUM_EMG_FATAL_ERRS, TYPE
      USE CONSTANTS_1, ONLY           :  ZERO
      USE SCONTR, ONLY                :  BLNK_SUB_NAM, FATAL_ERR, MEFE, SOL_NAME
      USE PARAMS, ONLY                :  COUPMASS

      IMPLICIT NONE

      CHARACTER(LEN=LEN(BLNK_SUB_NAM)):: SUBR_NAME = 'EXPAND_MASS_DOFS'

      INTEGER(LONG)                   :: I,J,L
      INTEGER(LONG)                   :: KI, KJ            ! For converting grid point number to element DOF number

      REAL(DOUBLE), INTENT(INOUT)     :: M_1DOF(ELGP,ELGP)
      REAL(DOUBLE)                    :: TOT, MID_SUM      ! Element mass; sum of the CQUAD8 midside row sums
      REAL(DOUBLE)                    :: RS(ELGP)          ! Row sums of the consistent mass
      LOGICAL                         :: SHELL, LUMPED

! **********************************************************************************************************************************

      ! Shells (CQUAD4, CTRIA3, CTRIA6, CQUAD8) follow MSC Nastran's PARAM COUPMASS:
      !   COUPMASS <= 0 (default -1), lumped mass in every solution:
      !      CQUAD4, CTRIA3, CTRIA6: the row sums of the consistent mass (CTRIA6: corners 0, midsides 1/3 each),
      !      CQUAD8: corners 0; the element mass goes to the midside grids in proportion to their row sums.
      !   COUPMASS > 0, coupled mass: the consistent mass in eigenvalue analysis; row sums (consistent GRAV/RFORCE loads) otherwise.
      ! Other elements (solids) keep the previous rule: SOL 101, 104, 105 must use a lumped mass matrix because GRAV and RFORCE
      ! assume a 6x6 block diagonal structure for MGG; SOL 103 uses the consistent mass because quadratic elements won't solve
      ! with this row sum mass lumping.
      SHELL  = ((TYPE(1:5) == 'QUAD4') .OR. (TYPE(1:5) == 'TRIA3') .OR. (TYPE == 'TRIA6   ') .OR. (TYPE == 'QUAD8   '))
      IF (SHELL) THEN
         LUMPED = (COUPMASS <= 0) .OR. (SOL_NAME(1:5) /= 'MODES')
      ELSE
         LUMPED = (SOL_NAME(1:5) /= 'MODES')
      ENDIF

      IF (LUMPED) THEN
         DO I=1,ELGP
            RS(I) = ZERO
            DO J=1,ELGP
               RS(I) = RS(I) + M_1DOF(I,J)
            ENDDO
         ENDDO
         TOT = SUM(RS)
         IF (SHELL .AND. (COUPMASS <= 0) .AND. (TYPE == 'QUAD8   ')) THEN
            MID_SUM = SUM(RS(5:8))                         ! CQUAD8 lumped as MSC: no mass at the corners
            RS(1:4) = ZERO
            IF (ABS(MID_SUM) > TINY(MID_SUM)) THEN
               RS(5:8) = RS(5:8)*(TOT/MID_SUM)
            ELSE IF (ABS(TOT) <= TINY(TOT)) THEN
               RS(5:8) = ZERO
            ELSE
               FATAL_ERR = FATAL_ERR + 1
               NUM_EMG_FATAL_ERRS = NUM_EMG_FATAL_ERRS + 1
               IF (WRT_ERR > 0) THEN
                  WRITE(ERR,1953) EID, MID_SUM, TOT
                  WRITE(F06,1953) EID, MID_SUM, TOT
               ELSE IF (NUM_EMG_FATAL_ERRS <= MEFE) THEN
                  ERR_SUB_NAM(NUM_EMG_FATAL_ERRS) = SUBR_NAME
                  EMG_IFE(NUM_EMG_FATAL_ERRS,1) = 1953
                  EMG_RFE(NUM_EMG_FATAL_ERRS,1) = MID_SUM
                  EMG_RFE(NUM_EMG_FATAL_ERRS,2) = TOT
               ENDIF
               RETURN
            ENDIF
         ENDIF
         M_1DOF(:,:) = ZERO
         DO I=1,ELGP
            M_1DOF(I,I) = RS(I)
         ENDDO
      ENDIF

      ME(:,:) = ZERO

                                                           ! Copy to all 3 translational DOFs of each node.
      DO I=1,ELGP
         DO J=1,ELGP
            KI = (I-1) * 6
            KJ = (J-1) * 6
            DO L=1,3
               ME(KI + L, KJ + L) = M_1DOF(I,J)
            ENDDO
         ENDDO
      ENDDO

      RETURN


! **********************************************************************************************************************************
 1953 FORMAT(' *ERROR  1953: CQUAD8 ELEMENT ',I8,' HAS ZERO MID-SIDE ROW-SUM MASS (',1ES9.2,')',                               &
             ' WITH NONZERO TOTAL MASS (',1ES9.2,')')

      END SUBROUTINE EXPAND_MASS_DOFS

   END MODULE MASS_DOF_EXPANSION
