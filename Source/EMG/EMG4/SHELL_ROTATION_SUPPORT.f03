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

   MODULE SHELL_ROTATION_SUPPORT

   USE COMPOSITE_SHELL_PREPARATION, ONLY :  GET_PCOMP_SECT_PROPS

   IMPLICIT NONE

   PRIVATE

   PUBLIC :: CALC_K6ROT, CALC_PHI_SQ

   CONTAINS
      SUBROUTINE CALC_K6ROT ()

! Adds the K6ROT drilling penalty stiffness to the element stiffness matrix KE (element coordinate system) for TRIA3 and QUAD4.

! The penalty is the displacement type functional of Hughes and Brezzi ("On drilling degrees of freedom", Comput. Methods Appl.
! Mech. Engrg. 72 (1989) 105-121), which is the form documented for PARAM,K6ROT in MSC Nastran:

!     Integral over A of  G*t * (OMEGA - THETA)**2 dA ,     OMEGA = (1/2)*(dv/dx - du/dy)

! where G*t is the membrane shear stiffness SHELL_A(3,3), THETA is the grid rotation about the element normal and OMEGA is the
! rotation of the membrane displacement field about that normal. The grid-point discretization used here is:

!  1) The integral is evaluated at the grid points only. Grid point i contributes one "spring" of stiffness

!        1.E-6 * K6ROT * G*t * |a x b|

!     on the strain (OMEGA_i - THETA_i), where a and b are the two element sides that meet at grid i and OMEGA_i is the rotation
!     of the displacement field at that corner. |a x b| is the whole element area for a parallelogram and twice the area for a
!     triangle. So the THETA-THETA terms are diagonal and there is exactly one constraint per drilling DOF.

!  2) OMEGA_i is exact for any linear displacement field, so constant strain states and in-plane rigid body motion of an element
!     of any shape give no penalty force. (The earlier MYSTRAN formulation averaged the rotations of the 2 sides, which is only
!     the same thing when the sides are perpendicular.)

!  3) A warped QUAD4 is treated on its mean plane, with THETA the rotation about the mean plane normal. The in-plane displacements
!     of the mean plane corners are obtained from the grid point translations with the same transformation that is used for the
!     warped membrane (transpose of BMEAN, see subr ELMGM2 / CALC_BMEANT), which keeps the 6 rigid body modes of the element.

!  4) At a grid that has a grid point normal (SNORM Bulk Data entry, or generated with PARAM SNORM; MITC4+ QUAD4 and TRIA3 only)
!     the spring acts on the rotation about that normal instead (subr GRID_NORMAL_ROW). This is what makes MSC Nastran nearly
!     independent of K6ROT on curved and warped meshes: the drilling direction is common to all elements at the grid, so the
!     penalty no longer restrains the bending rotations of the neighbouring elements. Checked against MSC Nastran 2025.2 (MITC
!     Set 8): thin twisted beam within 0.23 % of MSC for K6ROT = 0 to 10000 (CQUAD4) and 0.7-1.5 % for K6ROT = 100 to 10000
!     (CTRIA3), with exactly 6 rigid body modes on free-free curved, warped and offset patches.

      USE PENTIUM_II_KIND, ONLY       :  LONG, DOUBLE
      USE MODEL_STUF, ONLY            :  TYPE, ELGP, HBAR, INTL_MID, XEL, SHELL_A, KE, BGRID, GRID_SNORM, TE
      USE PARAMS, ONLY                :  K6ROT, QUAD4TYP
      USE CONSTANTS_1, ONLY           :  ZERO, ONE, TWO, HALF
      USE VECTOR_GEOMETRY, ONLY       :  CROSS

      IMPLICIT NONE

      INTEGER(LONG)                   :: I,J,M,N
      INTEGER(LONG)                   :: NXT                  ! Next grid going around the element
      INTEGER(LONG)                   :: PRV                  ! Previous grid going around the element

      REAL(DOUBLE)                    :: A(3)                 ! Vector from a grid to the next grid
      REAL(DOUBLE)                    :: B(3)                 ! Vector from a grid to the previous grid
      REAL(DOUBLE)                    :: AXB(3)               ! A x B
      REAL(DOUBLE)                    :: AREA2                ! |A x B|
      REAL(DOUBLE)                    :: BMEAN(12,8)          ! Mean plane corner forces to grid point forces (warped QUAD4)
      REAL(DOUBLE)                    :: BR(6*ELGP)           ! Row matrix: (OMEGA_i - THETA_i) = BR * element displacements
      REAL(DOUBLE)                    :: BF(12)               ! Same for the flat mean plane QUAD4 with DOFs u, v, theta per grid
      REAL(DOUBLE)                    :: D13(3), D24(3)       ! QUAD4 diagonals
      REAL(DOUBLE)                    :: HB                   ! Half the distance of grid 2 above grid 1 measured along KV
      REAL(DOUBLE)                    :: IV(3), JV(3), KV(3)  ! Unit vectors of the mean plane system (in element coords)
      REAL(DOUBLE)                    :: KF(12,12)            ! Penalty stiffness of the flat mean plane QUAD4
      REAL(DOUBLE)                    :: MAG                  ! Vector magnitude
      REAL(DOUBLE)                    :: PEN                  ! 1.E-6 * K6ROT * G*t
      REAL(DOUBLE)                    :: TM(12,24)            ! Mean plane DOFs (u, v, theta) from the 24 element DOFs
      REAL(DOUBLE)                    :: V12(3)               ! Vector from grid 1 to grid 2
      REAL(DOUBLE)                    :: XGP(ELGP,3)          ! Grid point coords in element coord system, including warp
      REAL(DOUBLE)                    :: XM(4), YM(4)         ! Mean plane coords of the QUAD4 grids
      REAL(DOUBLE)                    :: L12, L23, L34, L41   ! Mean plane side lengths
      REAL(DOUBLE)                    :: SIN_TH1, COS_TH1, SIN_TH2, COS_TH2, SIN_GAM, COS_GAM, CTN_TH1, CTN_TH2, DELTA1, DELTA2
      REAL(DOUBLE)                    :: GN(3,4)              ! Grid point normal at each corner (element coords)
      LOGICAL                         :: USEG(4)              ! Corner uses the grid point normal

! **********************************************************************************************************************************
                                                              ! No K6ROT for shells that only use MID1.
      IF (INTL_MID(2) <= 0)  RETURN
      IF (K6ROT <= ZERO)     RETURN

      PEN = 1.0D-6*K6ROT*SHELL_A(3,3)

! Corners whose grid has a grid point normal (SNORM entry or PARAM SNORM) that differs from the normal of the element formula get
! the drilling penalty about the grid point normal instead (see GRID_NORMAL_ROW), as in MSC Nastran with grid point normals.

      CALL GRID_NORMALS_AT_CORNERS ( GN, USEG )

! **********************************************************************************************************************************
      IF (TYPE(1:5) == 'TRIA3') THEN

         A(:) = XEL(2,1:3) - XEL(1,1:3)
         B(:) = XEL(3,1:3) - XEL(1,1:3)
         CALL CROSS ( A, B, AXB )
         AREA2 = DSQRT(AXB(1)*AXB(1) + AXB(2)*AXB(2) + AXB(3)*AXB(3))
         IF (AREA2 <= ZERO)  RETURN
         KV = AXB/AREA2
                                                              ! OMEGA is constant: ( B.(u2-u1) - A.(u3-u1) )/(2*|A x B|)
         DO N=1,3
            BR       = ZERO
            IF (USEG(N)) THEN
               CALL GRID_NORMAL_ROW ( N, XEL(1:3,1:3), GN(:,N), BR, AREA2 )
            ELSE
               BR( 1: 3) =  (A(:) - B(:))/(TWO*AREA2)
               BR( 7: 9) =   B(:)/(TWO*AREA2)
               BR(13:15) =  -A(:)/(TWO*AREA2)
               J = 6*(N-1)
               BR(J+4:J+6) = -KV(:)
            ENDIF
            DO I=1,18
               DO J=1,18
                  KE(I,J) = KE(I,J) + PEN*AREA2*BR(I)*BR(J)
               ENDDO
            ENDDO
         ENDDO

! **********************************************************************************************************************************
      ELSE IF (TYPE(1:5) == 'QUAD4') THEN

! Actual grid point coordinates. The QUAD4's that are formulated on the mean plane (all but MITC4+) have XEL projected onto
! that plane, with the grid points at -HBAR, +HBAR, -HBAR, +HBAR from it (see subr ELMGM2).

         XGP(1:4,1:3) = XEL(1:4,1:3)
         IF (.NOT.((TYPE == 'QUAD4   ') .AND. (QUAD4TYP == 'MITC4+'))) THEN
            XGP(1,3) = -HBAR
            XGP(2,3) =  HBAR
            XGP(3,3) = -HBAR
            XGP(4,3) =  HBAR
         ENDIF

! Mean plane system: KV normal to both diagonals, IV along the projection of side 1-2, origin below/above grid 1.

         D13(:) = XGP(3,:) - XGP(1,:)
         D24(:) = XGP(4,:) - XGP(2,:)
         CALL CROSS ( D13, D24, KV )
         MAG = DSQRT(KV(1)*KV(1) + KV(2)*KV(2) + KV(3)*KV(3))
         IF (MAG <= ZERO)  RETURN
         KV = KV/MAG

         V12(:) = XGP(2,:) - XGP(1,:)
         HB     = HALF*(V12(1)*KV(1) + V12(2)*KV(2) + V12(3)*KV(3))
         IV(:)  = V12(:) - TWO*HB*KV(:)
         MAG    = DSQRT(IV(1)*IV(1) + IV(2)*IV(2) + IV(3)*IV(3))
         IF (MAG <= ZERO)  RETURN
         IV = IV/MAG
         CALL CROSS ( KV, IV, JV )

         DO N=1,4
            XM(N) = (XGP(N,1) - XGP(1,1))*IV(1) + (XGP(N,2) - XGP(1,2))*IV(2) + (XGP(N,3) - XGP(1,3))*IV(3)
            YM(N) = (XGP(N,1) - XGP(1,1))*JV(1) + (XGP(N,2) - XGP(1,2))*JV(2) + (XGP(N,3) - XGP(1,3))*JV(3)
         ENDDO

! Flat element: one spring per corner on (OMEGA_i - THETA_i), OMEGA_i = ( B.(u_nxt - u_i) - A.(u_prv - u_i) )/(2*|A x B|)

         KF = ZERO
         DO N=1,4
            IF (USEG(N)) CYCLE                             ! Corner with a grid point normal: added below
            NXT = N + 1  ;  IF (NXT > 4) NXT = 1
            PRV = N - 1  ;  IF (PRV < 1) PRV = 4
            A(1) = XM(NXT) - XM(N)  ;  A(2) = YM(NXT) - YM(N)
            B(1) = XM(PRV) - XM(N)  ;  B(2) = YM(PRV) - YM(N)
            AREA2 = A(1)*B(2) - A(2)*B(1)
            IF (AREA2 <= ZERO)  CYCLE                      ! Corner with interior angle >= 180 deg

            BF = ZERO
            BF(3*NXT-2:3*NXT-1) =  B(1:2)/(TWO*AREA2)
            BF(3*PRV-2:3*PRV-1) = -A(1:2)/(TWO*AREA2)
            BF(3*N  -2:3*N  -1) =  (A(1:2) - B(1:2))/(TWO*AREA2)
            BF(3*N)             = -ONE
            DO I=1,12
               DO J=1,12
                  KF(I,J) = KF(I,J) + PEN*AREA2*BF(I)*BF(J)
               ENDDO
            ENDDO
         ENDDO

! BMEAN: grid point forces (3 per grid, mean plane system) from the in-plane mean plane corner forces (2 per grid). Same
! matrix as in subr CALC_BMEANT. With no warp (HB = 0) it only copies the in-plane components.

         BMEAN = ZERO
         BMEAN( 1,1) = ONE  ;  BMEAN( 2,2) = ONE
         BMEAN( 4,3) = ONE  ;  BMEAN( 5,4) = ONE
         BMEAN( 7,5) = ONE  ;  BMEAN( 8,6) = ONE
         BMEAN(10,7) = ONE  ;  BMEAN(11,8) = ONE

         IF (HB /= ZERO) THEN

            L12 = DSQRT((XM(2)-XM(1))**2 + (YM(2)-YM(1))**2)
            L23 = DSQRT((XM(3)-XM(2))**2 + (YM(3)-YM(2))**2)
            L34 = DSQRT((XM(4)-XM(3))**2 + (YM(4)-YM(3))**2)
            L41 = DSQRT((XM(1)-XM(4))**2 + (YM(1)-YM(4))**2)

            SIN_TH1 =  YM(4)/L41
            COS_TH1 =  XM(4)/L41
            SIN_TH2 =  YM(3)/L23
            COS_TH2 = (XM(2) - XM(3))/L23
            SIN_GAM = (YM(4) - YM(3))/L34
            COS_GAM = (XM(3) - XM(4))/L34
            DELTA1  =  SIN_TH2*COS_GAM - COS_TH2*SIN_GAM
            DELTA2  =  SIN_TH1*COS_GAM + COS_TH1*SIN_GAM

            IF ((SIN_TH1 /= ZERO) .AND. (SIN_TH2 /= ZERO) .AND. (DELTA1 /= ZERO) .AND. (DELTA2 /= ZERO)) THEN

               CTN_TH1 = COS_TH1/SIN_TH1
               CTN_TH2 = COS_TH2/SIN_TH2

               BMEAN( 3,1) =  HB/L12
               BMEAN( 3,2) = -HB*(CTN_TH1/L12 - ONE/(L41*SIN_TH1))
               BMEAN( 3,3) = -BMEAN( 3,1)
               BMEAN( 3,4) = -HB*CTN_TH2/L12
               BMEAN( 3,7) = -HB*SIN_GAM/(L41*DELTA2)
               BMEAN( 3,8) = -HB*COS_GAM/(L41*DELTA2)

               BMEAN( 6,1) = -BMEAN( 3,1)
               BMEAN( 6,2) =  HB*CTN_TH1/L12
               BMEAN( 6,3) =  BMEAN( 3,1)
               BMEAN( 6,4) =  HB*(CTN_TH2/L12 - ONE/(L23*SIN_TH2))
               BMEAN( 6,5) =  HB*SIN_GAM/(L23*DELTA1)
               BMEAN( 6,6) =  HB*COS_GAM/(L23*DELTA1)

               BMEAN( 9,4) =  HB/(L23*SIN_TH2)
               BMEAN( 9,5) = -HB*(SIN_GAM/L23 + SIN_TH2/L34)/DELTA1
               BMEAN( 9,6) = -HB*(COS_GAM/L23 + COS_TH2/L34)/DELTA1
               BMEAN( 9,7) =  HB*SIN_TH1/(L34*DELTA2)
               BMEAN( 9,8) = -HB*COS_TH1/(L34*DELTA2)

               BMEAN(12,2) = -HB/(L41*SIN_TH1)
               BMEAN(12,5) =  HB*SIN_TH2/(L34*DELTA1)
               BMEAN(12,6) =  HB*COS_TH2/(L34*DELTA1)
               BMEAN(12,7) = -HB*(SIN_TH1/L34 - SIN_GAM/L41)/DELTA2
               BMEAN(12,8) =  HB*(COS_TH1/L34 + COS_GAM/L41)/DELTA2

            ENDIF

         ENDIF

! TM: mean plane DOFs (u, v, theta at each corner) from the 24 element DOFs. Translations go through the transpose of BMEAN
! (after rotation into the mean plane system), theta is the grid rotation about KV.

         TM = ZERO
         DO N=1,4
            DO M=1,4
               DO I=1,2
                  DO J=1,3
                     TM(3*(N-1)+I,6*(M-1)+J) = BMEAN(3*(M-1)+1,2*(N-1)+I)*IV(J)                                                   &
                                             + BMEAN(3*(M-1)+2,2*(N-1)+I)*JV(J)                                                   &
                                             + BMEAN(3*(M-1)+3,2*(N-1)+I)*KV(J)
                  ENDDO
               ENDDO
            ENDDO
            TM(3*N,6*(N-1)+4:6*(N-1)+6) = KV(:)
         ENDDO

         KE(1:24,1:24) = KE(1:24,1:24) + MATMUL(TRANSPOSE(TM),MATMUL(KF,TM))

         DO N=1,4
            IF (.NOT.USEG(N)) CYCLE
            BR = ZERO
            CALL GRID_NORMAL_ROW ( N, XGP(1:4,1:3), GN(:,N), BR, AREA2 )
            DO I=1,24
               DO J=1,24
                  KE(I,J) = KE(I,J) + PEN*AREA2*BR(I)*BR(J)
               ENDDO
            ENDDO
         ENDDO

      ENDIF

! **********************************************************************************************************************************


! **********************************************************************************************************************************

      CONTAINS

      SUBROUTINE GRID_NORMALS_AT_CORNERS ( GNC, USE_G )

! Grid point normal (SNORM entry or generated, element coordinates) at each corner, where it differs from the element's own corner
! normal. Only for the MITC4+ QUAD4 and the TRIA3.

      REAL(DOUBLE), INTENT(OUT)       :: GNC(3,4)
      LOGICAL, INTENT(OUT)            :: USE_G(4)
      REAL(DOUBLE)                    :: XX(4,3), NC(3), G(3), AA(3), BB(3), NE(3)
      INTEGER(LONG)                   :: K, KN, KP

      USE_G = .FALSE.
      GNC   = ZERO
      IF ((TYPE(1:5) == 'QUAD4') .AND. (.NOT.((TYPE == 'QUAD4   ') .AND. (QUAD4TYP == 'MITC4+')))) RETURN
      XX(1:ELGP,1:3) = XEL(1:ELGP,1:3)
                                                           ! Normal that the element formula uses: the facet normal (TRIA3) or the
                                                           ! mean plane normal from the diagonals (QUAD4)
      IF (ELGP == 4) THEN
         CALL CROSS ( XX(3,:) - XX(1,:), XX(4,:) - XX(2,:), NE )
      ELSE
         CALL CROSS ( XX(2,:) - XX(1,:), XX(3,:) - XX(1,:), NE )
      ENDIF
      NE = NE/DSQRT(DOT_PRODUCT(NE,NE))
      DO K=1,ELGP
         IF (NINT(GRID_SNORM(BGRID(K),4)) < 1) CYCLE
         G = MATMUL(TE, GRID_SNORM(BGRID(K),1:3))
         KN = K + 1  ;  IF (KN > ELGP) KN = 1
         KP = K - 1  ;  IF (KP < 1   ) KP = ELGP
         AA = XX(KN,:) - XX(K,:)
         BB = XX(KP,:) - XX(K,:)
         CALL CROSS ( AA, BB, NC )
         IF (DOT_PRODUCT(NC,NC) <= ZERO) CYCLE
         NC = NC/DSQRT(DOT_PRODUCT(NC,NC))
         IF (DOT_PRODUCT(G,NC) < ZERO) G = -G
         G = G/DSQRT(DOT_PRODUCT(G,G))
         IF (ABS(ONE - DOT_PRODUCT(G,NE)) <= 1.0D-14) CYCLE ! Same normal as the element formula: that formula is used
         GNC(:,K) = G
         USE_G(K) = .TRUE.
      ENDDO

      END SUBROUTINE GRID_NORMALS_AT_CORNERS

! ----------------------------------------------------------------------------------------------------------------------------------

      SUBROUTINE GRID_NORMAL_ROW ( K, XX, G, ROW, A2 )

! Drilling strain at corner K about the grid point normal G:   e = G . THETA_hat - G . THETA_K

! THETA_hat is the rotation vector of the displacement field at the corner, from the two element sides a, b that meet there
! (n = a x b / |a x b|, p and q the relative displacements along a and b):
!    n . p = THETA_hat . (a x n),   n . q = THETA_hat . (b x n),   (b.p - a.q)/(2|a x b|) = THETA_hat . n
! It is exact for any rigid body motion of a flat, curved or warped element, so the penalty has no rigid body energy. With G = n
! it reduces to the element formula (OMEGA - THETA . n).

      INTEGER(LONG), INTENT(IN)       :: K
      REAL(DOUBLE), INTENT(IN)        :: XX(:,:), G(3)
      REAL(DOUBLE), INTENT(INOUT)     :: ROW(:)
      REAL(DOUBLE), INTENT(OUT)       :: A2
      REAL(DOUBLE)                    :: AA(3), BB(3), NC(3), AXN(3), BXN(3), MT(3,3), C(3), DET
      INTEGER(LONG)                   :: KN, KP, NG

      NG = SIZE(XX,1)
      KN = K + 1  ;  IF (KN > NG) KN = 1
      KP = K - 1  ;  IF (KP < 1 ) KP = NG
      AA = XX(KN,:) - XX(K,:)
      BB = XX(KP,:) - XX(K,:)
      CALL CROSS ( AA, BB, NC )
      A2 = DSQRT(DOT_PRODUCT(NC,NC))
      IF (A2 <= ZERO) RETURN
      NC = NC/A2
      CALL CROSS ( AA, NC, AXN )
      CALL CROSS ( BB, NC, BXN )
                                                           ! Solve M' C = G with M' = [a x n | b x n | n] (columns)
      MT(:,1) = AXN  ;  MT(:,2) = BXN  ;  MT(:,3) = NC
      DET = MT(1,1)*(MT(2,2)*MT(3,3) - MT(2,3)*MT(3,2)) - MT(1,2)*(MT(2,1)*MT(3,3) - MT(2,3)*MT(3,1))                          &
          + MT(1,3)*(MT(2,1)*MT(3,2) - MT(2,2)*MT(3,1))
      C(1) = ( G(1)*(MT(2,2)*MT(3,3) - MT(2,3)*MT(3,2)) - MT(1,2)*(G(2)*MT(3,3) - MT(2,3)*G(3))                               &
             + MT(1,3)*(G(2)*MT(3,2) - MT(2,2)*G(3)) )/DET
      C(2) = ( MT(1,1)*(G(2)*MT(3,3) - MT(2,3)*G(3)) - G(1)*(MT(2,1)*MT(3,3) - MT(2,3)*MT(3,1))                               &
             + MT(1,3)*(MT(2,1)*G(3) - G(2)*MT(3,1)) )/DET
      C(3) = ( MT(1,1)*(MT(2,2)*G(3) - G(2)*MT(3,2)) - MT(1,2)*(MT(2,1)*G(3) - G(2)*MT(3,1))                                  &
             + G(1)*(MT(2,1)*MT(3,2) - MT(2,2)*MT(3,1)) )/DET

      ROW(6*(KN-1)+1:6*(KN-1)+3) = C(1)*NC + C(3)*BB/(TWO*A2)
      ROW(6*(KP-1)+1:6*(KP-1)+3) = C(2)*NC - C(3)*AA/(TWO*A2)
      ROW(6*(K -1)+1:6*(K -1)+3) = -(C(1) + C(2))*NC - C(3)*(BB - AA)/(TWO*A2)
      ROW(6*(K -1)+4:6*(K -1)+6) = -G

      END SUBROUTINE GRID_NORMAL_ROW

      END SUBROUTINE CALC_K6ROT


      SUBROUTINE CALC_PHI_SQ ( IERROR )

! Calculates the PHI_SQ shear correction factor used in the MIN3 and MIN4 elements (TRIA3, QUAD4 Mindlin elements) in subrs
! TRPLT2, QPLT2. PHI_SQ is used as a multiplier of the shear stiffness and the element stresses

!   PHI_SQ  = CBMIN*PSI_HAT/(1 + CBMIN*PSI_HAT) where

!   PSI_HAT = BENSUM/SHRSUM

!   (1) CBMIN is a constant from the published papers by Alexander TEssler (see refs in the MYSTRAN User's Manual) for the MIN3
!       triangular element (TRIA3) and MIN4 quadrilateral element (QUAD4)

!   (2) BENSUM is the sum of the diagonal terms for rotation DOF's from the bending portion of the element stiffness matrix

!   (3) SHRSUM is the sum of the diagonal terms from the transverse shear portion of the element stiffness matrix

! BENSUM and SHRSUM are determined in subrs TPLT2 (for the MIN3 TRIA3 elem) and QPLT2 (for the MIN4 QUAD4 elem) prior to calling
! this subr.

! For composite elements (PCOMP properties), a correction to PHI_SQ has to be made when PHI_SQ is calculated during stress recovery
! of individual plies. In these cases, the PHI_SQ calculated when the stiffness and stress recovery matrices is based on the
! individual ply thicknesses (bending and transverse shear) but should really be based on the whole element - i.e. the integrated
! effect of all plies. It is known that BENSUM is proportional to the bending inertia of the element and SHRSUM is proportional to
! the transverse shear thickness of the element. Thus, for composite elements, the BENSUM and SHRSUM calculated for 1 ply are
! adjusted by the ratio of these quantities between 1 ply and the composite layup


      USE PENTIUM_II_KIND, ONLY       :  BYTE, LONG, DOUBLE
      USE SCONTR, ONLY                :  BLNK_SUB_NAM, FATAL_ERR, MEFE
      USE IOUNT1, ONLY                :  ERR, F06, WRT_ERR
      USE TIMDAT, ONLY                :  TSEC
      USE CONSTANTS_1, ONLY           :  ZERO, ONE, TWELVE
      USE PARAMS, ONLY                :  CBMIN3, CBMIN4, CBMIN4T, EPSIL, PCMPTSTM, QUAD4TYP
      USE MODEL_STUF, ONLY            :  BENSUM, EID, EMG_IFE, EMG_RFE, ERR_SUB_NAM, NUM_EMG_FATAL_ERRS, INTL_MID, PHI_SQ,  &
                                         PCOMP_PROPS, PLY_NUM, PSI_HAT, SHRSUM, TPLY, TYPE
      USE DATE_TIME_UTILS, ONLY       :  OURTIM

      IMPLICIT NONE

      CHARACTER(LEN=LEN(BLNK_SUB_NAM)):: SUBR_NAME = 'CALC_PHI_SQ'

      INTEGER(LONG), INTENT(OUT)      :: IERROR            ! Local error indicator


      REAL(DOUBLE)                    :: CBMIN  = ZERO     ! Either CBMIN3 or CBMIN4
      REAL(DOUBLE)                    :: DEN               ! Denominator term in calculating PHI_SQ
      REAL(DOUBLE)                    :: EPS1              ! A small number to compare to real zero
      REAL(DOUBLE)                    :: PCOMP_TM          ! Membrane thick of PCOMP for equiv PSHELL (see subr SHELL_ABD_MATRICES)
      REAL(DOUBLE)                    :: PCOMP_IB          ! Bending MOI of PCOMP for equiv PSHELL (see subr SHELL_ABD_MATRICES)
      REAL(DOUBLE)                    :: PCOMP_TS          ! Transv shear thick of PCOMP for equiv PSHELL (subr SHELL_ABD_MATRICES)
      REAL(DOUBLE)                    :: PLY_IB            ! Bending MOI of a ply
      REAL(DOUBLE)                    :: PLY_TS            ! Transv shear thick of a ply



! **********************************************************************************************************************************
      IERROR = 0
      EPS1   = EPSIL(1)

! For composite elements, adjust BENSUM and SHRSUM to be based on the whole composite element properties since they were calculated
! based on only 1 ply

      IF (PCOMP_PROPS == 'Y') THEN
         IF (PLY_NUM /= 0) THEN
            CALL GET_PCOMP_SECT_PROPS ( PCOMP_TM, PCOMP_IB, PCOMP_TS )
            PLY_IB = TPLY*TPLY*TPLY/TWELVE
            PLY_TS = TPLY*PCMPTSTM
            BENSUM = (PCOMP_IB/PLY_IB)*BENSUM
            SHRSUM = (PCOMP_TS/PLY_TS)*SHRSUM
         ENDIF
      ENDIF

! Now calculate PHI_SQ (but only if the element has transverse shear flexibility)

      IF      (TYPE(1:5) == 'QUAD4') THEN                  ! Regardless of who calls this subr, TYPE will det which CBMIN to use
         IF (QUAD4TYP == 'MIN4T ') THEN                    ! quad TYPE's will use either CBMIN4 or CBMIN4T
            CBMIN = CBMIN4T
         ELSE
            CBMIN = CBMIN4
         ENDIF
      ELSE IF (TYPE(1:5) == 'TRIA3') THEN                  ! tria TYPE's will use CBMIN3 (NOTE: MIN4T quads will use CBMIN4T, above)
         CBMIN = CBMIN3
      ELSE
         NUM_EMG_FATAL_ERRS = NUM_EMG_FATAL_ERRS + 1
         FATAL_ERR = FATAL_ERR + 1
         IERROR  = IERROR + 1
         IF (WRT_ERR > 0) THEN
            WRITE(ERR,1943) TYPE, EID
            WRITE(F06,1943) TYPE, EID
         ELSE
            IF (NUM_EMG_FATAL_ERRS <= MEFE) THEN
               ERR_SUB_NAM(NUM_EMG_FATAL_ERRS) = SUBR_NAME
               EMG_IFE(NUM_EMG_FATAL_ERRS,1) = 1943
            ENDIF
         ENDIF
      ENDIF

      IERROR  = 0
      PSI_HAT = ZERO
      IF (DABS(SHRSUM) > EPS1) THEN
         PSI_HAT = BENSUM/SHRSUM
      ELSE
         NUM_EMG_FATAL_ERRS = NUM_EMG_FATAL_ERRS + 1
         FATAL_ERR = FATAL_ERR + 1
         IERROR  = IERROR + 1
         IF (WRT_ERR > 0) THEN
            WRITE(ERR,1923) SHRSUM, TYPE, EID
            WRITE(F06,1923) SHRSUM, TYPE, EID
         ELSE
            IF (NUM_EMG_FATAL_ERRS <= MEFE) THEN
               ERR_SUB_NAM(NUM_EMG_FATAL_ERRS) = SUBR_NAME
               EMG_IFE(NUM_EMG_FATAL_ERRS,1) = 1923
               EMG_RFE(NUM_EMG_FATAL_ERRS,1) = SHRSUM
            ENDIF
         ENDIF
      ENDIF

      DEN = ONE + CBMIN*PSI_HAT
      IF (DABS(DEN) > EPS1) THEN
         PHI_SQ = CBMIN*PSI_HAT/DEN
      ELSE
         NUM_EMG_FATAL_ERRS = NUM_EMG_FATAL_ERRS + 1
         FATAL_ERR = FATAL_ERR + 1
         IERROR  = IERROR + 1
         IF (WRT_ERR > 0) THEN
            WRITE(ERR,1942) DEN, TYPE, EID
            WRITE(F06,1942) DEN, TYPE, EID
         ELSE
            IF (NUM_EMG_FATAL_ERRS <= MEFE) THEN
               ERR_SUB_NAM(NUM_EMG_FATAL_ERRS) = SUBR_NAME
               EMG_IFE(NUM_EMG_FATAL_ERRS,1) = 1942
               EMG_RFE(NUM_EMG_FATAL_ERRS,1) = DEN
            ENDIF
         ENDIF
      ENDIF



      RETURN

! **********************************************************************************************************************************
 1923 FORMAT(' *ERROR  1923: SHRSUM PARAMETER = ',1ES9.2,' IS TOO CLOSE TO ZERO FOR ',A,' ELEMENT ',I8                             &
                    ,/,14X,' CANNOT CALCULATE PSI_HAT FACTOR NEEDED FOR TRANSVERSE SHEAR STIFFNESS CALCULATION')

 1942 FORMAT(' *ERROR  1942: 1 + CBMIN*PSI_HAT = ',1ES9.2,' IS TOO CLOSE TO ZERO FOR ',A,' ELEMENT ',I8                            &
                    ,/,14X,' CANNOT CALCULATE PHI_SQ FACTOR NEEDED FOR TRANSVERSE SHEAR STIFFNESS CALCULATION')

 1943 FORMAT(' *ERROR  1943: PROGRAMMING ERROR IN SUBROUTINE ',A                                                                   &
                    ,/,15X,  A, 'ELEMENT ',I8,' IS NOT A VALID ELEMENT FOR THIS SUBR')

! **********************************************************************************************************************************

      END SUBROUTINE CALC_PHI_SQ

   END MODULE SHELL_ROTATION_SUPPORT
