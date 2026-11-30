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

   MODULE MITC6_MOD

! MITC6 6-node curved triangular shell element (CTRIA6).
!
! Reference [1]:
!  "A triangular six-node shell element", D.N. Kim, K.J. Bathe, Computers & Structures 87 (2009) 1451-1460.
! Reference [2]:
!  "Development of MITC isotropic triangular shell finite elements", P.S. Lee, K.J. Bathe, Computers & Structures 82 (2004) 945-962.
! Reference [3]:
!  "The MITC3+ shell element and its performance", Y. Lee, P.S. Lee, K.J. Bathe, Computers & Structures 138 (2014) 12-23.
!
! The element is the continuum-based (degenerated) shell on a 6-node quadratic triangle:
!
!    x(r,s,t) = sum_i h_i x_i + (t/2) sum_i h_i a_i V_n^i
!    u(r,s,t) = sum_i h_i u_i + (t/2) sum_i h_i a_i (theta_i x V_n^i)          i = 1,6
!
! with the covariant in-plane strains (e_rr, e_ss, e_rs) and the transverse shear strains (e_rt, e_st) replaced by the spatially
! isotropic assumed strain fields of refs [1] and [2] (see subr MITC6_B). Both fields are linear in r, s:
! The interpolated strains use point-varying bases, rather than the centroid basis of the improved element in ref [1].
!
!    in-plane:  e_rr, e_ss, e_qq tied at 2 Gauss points on the edge along which they are tangential plus 1 interior point
!               (e_qq is the normal strain along the 2-3 edge, e_rs = (e_rr + e_ss)/2 - e_qq)
!    shear:     e_rt, e_st linear plus 2 quadratic terms (ref [1]): the tangential shear strain tied at the 2 edge Gauss points of
!               each edge and both components at the centroid (8 conditions, 8 coefficients). PARAM TRIA6TYP = MITC6B drops the
!               quadratic terms and the centroid tying (6 conditions, linear field).
!
! The mid-surface membrane, curvature and transverse shear operators are extracted from the 3-D covariant strain and combined with
! the laminate matrices SHELL_A, SHELL_B, SHELL_D, SHELL_T from subr SHELL_ABD_MATRICES. PCOMP thermal loads use ply-wise thermal
! moments, and element offsets are applied by subr ELMOFF as for the TRIA3.
!
! Coordinate systems:
!
!  Element:   x along side 1-2, z normal to the plane of the 3 corner grids (subr ELMGM1 puts XEL in this system; MSC/NX CTRIA6
!             element coordinate system). Used for the 36 grid DOF of all element matrices.
!  Local:     at each point of the mid-surface, e3 = unit normal (g_r x g_s), e1 = element x projected on the tangent plane,
!             e2 = e3 x e1. Strains, stresses, forces and the material (SHELL_A etc. are relative to element x) are in this system.
!             For a flat element it is the element system everywhere.
!  Isoparametric: r, s in [0,1] (corners 1 (0,0), 2 (1,0), 3 (0,1); mid-side 4 (1/2,0), 5 (1/2,1/2), 6 (0,1/2)), t in [-1,1].
!
! Stress recovery points (BE1, BE2, BE3, THERM_KAPPA third index): 1 = centroid, 2-4 = corner grids 1-3.

   USE MITC_KERNELS, ONLY :  MITC_CONTRAVARIANT_BASIS

   IMPLICIT NONE

   PRIVATE

   PUBLIC :: MITC6, MITC6_K6ROT, MITC6_STRESS_POINT_RS, MITC6_OFFSET_NORMALS

   INTEGER, PARAMETER, PRIVATE     :: NG   = 6               ! Number of grids
   INTEGER, PARAMETER, PRIVATE     :: NDOF = 36              ! 6 DOF per grid
   INTEGER, PARAMETER, PRIVATE     :: NIP  = 7               ! Number of in-plane integration points (degree 5 rule)
   INTEGER, PARAMETER, PRIVATE     :: NSTR = 4               ! Number of stress recovery points

                                                           ! Element node coordinates (element system) used for the geometry: the
                                                           ! grid points moved by their offsets (OFFDIS), so that the element is
                                                           ! built on its own reference surface, which subr ELMOFF connects rigidly
                                                           ! to the grids. Set by MITC6_SET_NODES.
   REAL(KIND(1.0D0)), PRIVATE      :: XG(6,3)

   CONTAINS
! ##################################################################################################################################

      SUBROUTINE MITC6 ( OPT, INT_ELEM_ID )

! Calculates MITC6 triangular element matrices:

!  1) ME        = element mass matrix                  , if OPT(1) = 'Y'
!  2) PTE       = element thermal load vectors         , if OPT(2) = 'Y'
!  3) BEi       = element strain data recovery matrices, if OPT(3) = 'Y'
!  4) KE        = element linear stiffness matrix      , if OPT(4) = 'Y'
!  5) PPE       = element pressure load matrix         , if OPT(5) = 'Y'
!  6) KED       = element differen stiff matrix calc   , if OPT(6) = 'Y'

      USE PENTIUM_II_KIND, ONLY       :  BYTE, LONG, DOUBLE
      USE SCONTR, ONLY                :  BLNK_SUB_NAM, NTSUB, NSUB
      USE NONLINEAR_PARAMS, ONLY      :  LOAD_ISTEP
      USE MODEL_STUF, ONLY            :  PCOMP_PROPS, ELGP, KE, BE1, BE2, BE3, PHI_SQ, EPROP, PTE, TREF, DT, PPE, PRESS, ALPVEC,  &
                                         MASS_PER_UNIT_AREA, NUM_PLIES, PLY_NUM, TPLY, ZPLY, STRESS, KED, SHELL_A, SHELL_B, SHELL_D,&
                                         SHELL_T, INTL_PID, RPCOMP
      USE CONSTANTS_1, ONLY           :  ZERO, HALF, ONE, THIRD
      USE MITC_STUF, ONLY             :  THERM_KAPPA, THERM_EPSM, THERM_GAM, THERM_EPSM_B, THERM_EPSM_4, THERM_KAPPA_4
      USE RESULT_COORDINATES, ONLY    :  ELMDIS
      USE ELEMENT_RECOVERY_SUPPORT, ONLY:  ELEM_STRE_STRN_ARRAYS
      USE MASS_DOF_EXPANSION, ONLY    :  EXPAND_MASS_DOFS
      USE COMPOSITE_SHELL_PREPARATION, ONLY:  GET_ELEM_NUM_PLIES, SHELL_ABD_MATRICES, GET_SHELL_PLY_THERMAL_DATA

      IMPLICIT NONE

      CHARACTER(LEN=LEN(BLNK_SUB_NAM)):: SUBR_NAME = 'MITC6'
      CHARACTER(1*BYTE), INTENT(IN)   :: OPT(6)            ! 'Y'/'N' flags for whether to calc certain elem matrices

      INTEGER(LONG), INTENT(IN)       :: INT_ELEM_ID       ! Internal element ID
      INTEGER(LONG)                   :: I,J,K,L           ! DO loop indices
      INTEGER(LONG)                   :: GP                ! Element grid point number
      INTEGER(LONG)                   :: JPLY              ! PLY_NUM in a DO loop
      INTEGER(LONG)                   :: KI, KJ            ! For converting grid point number to element DOF number

      REAL(DOUBLE)                    :: RIP(NIP), SIP(NIP), WIP(NIP)   ! In-plane integration points and weights (sum to 1/2)
      REAL(DOUBLE)                    :: R, S              ! Isoparametric coordinates of a point
      REAL(DOUBLE)                    :: DETJ              ! Mid-surface area Jacobian |g_r x g_s|
      REAL(DOUBLE)                    :: INTFAC            ! Integration factor DETJ*weight
      REAL(DOUBLE)                    :: PGAUSS            ! Pressure at a point (PLOAD4 corner values interpolated)
      REAL(DOUBLE)                    :: G(3,3)            ! Covariant basis vectors
      REAL(DOUBLE)                    :: AREAV(3)          ! g_r x g_s
      REAL(DOUBLE)                    :: H(NG), DH(2,NG)   ! Shape functions and derivatives
      REAL(DOUBLE)                    :: TGP               ! Temperature at an integration point
      REAL(DOUBLE)                    :: FULL_THICK, PLY_THICK, SAVED_THICK

      REAL(DOUBLE)                    :: BMI3(3,NDOF)      ! Mid-surface membrane strain-disp operator
      REAL(DOUBLE)                    :: BBI3(3,NDOF)      ! Mid-surface curvature strain-disp operator
      REAL(DOUBLE)                    :: BSI2(2,NDOF)      ! Mid-surface trans shear strain-disp operator

      REAL(DOUBLE)                    :: PT_TH(NDOF)       ! Thermal load vector per unit temperature change at an integration pt
      REAL(DOUBLE)                    :: UNIT_PTE_G(NDOF)  ! Thermal load vector for unit through-thickness temperature gradient
      REAL(DOUBLE)                    :: KAP_TH(3)         ! Free thermal curvature per unit temperature (curved shells)
      REAL(DOUBLE)                    :: EPSM_TH(3)        ! Free thermal membrane strain per unit temperature (MITC6_THERM_STRAIN)
      REAL(DOUBLE)                    :: GAM_TH(2)         ! Free thermal transverse shear strain per unit temperature
      REAL(DOUBLE)                    :: EPS_EQ(3)         ! [A]^-1 {A_alpha}
      REAL(DOUBLE)                    :: NALP(3)           ! Membrane thermal force per unit temperature
      REAL(DOUBLE)                    :: MALP(3), QALP(2), NGRAD(3), MGRAD(3), QGRAD(2)
      REAL(DOUBLE)                    :: EPS_B(3), KAP_B(3), EPS_4(3), KAP_4(3), GAM_AUX(2)
      REAL(DOUBLE)                    :: NA(3), KA(3), QA(2), Z, Z2
      REAL(DOUBLE), ALLOCATABLE       :: PLY_A(:,:,:), PLY_T(:,:,:), PLY_ALPHA(:,:), PLY_Z(:), PLY_THICKNESS(:)
      REAL(DOUBLE)                    :: M_1DOF(ELGP,ELGP) ! Consistent mass matrix with 1 DOF per node.

      REAL(DOUBLE)                    :: FORCEx, FORCEy, FORCExy ! Membrane engineering forces at a point (summed over plies)
      REAL(DOUBLE)                    :: DUM11(2,2)        ! Membrane force tensor
      REAL(DOUBLE)                    :: DPSHX(2,NG)       ! Derivatives of shape functions wrt local x, y
      REAL(DOUBLE)                    :: KS(NG,NG)         ! KED for one DOF
      REAL(DOUBLE)                    :: SAVE_BE1(3,NDOF), SAVE_BE2(3,NDOF), SAVE_BE3(2,NDOF), SAVE_TK(3), SAVE_TE(3), SAVE_TG(2)
      REAL(DOUBLE)                    :: SAVE_TEB(3), SAVE_TE4(3), SAVE_TK4(3)

! **********************************************************************************************************************************
! Initialize

      PHI_SQ  = ONE                                        ! No shear correction factor for this element (MIN3 only)

      SAVED_THICK = EPROP(1)
      IF ((PCOMP_PROPS == 'Y') .AND. (PLY_NUM > 0)) EPROP(1) = RPCOMP(INTL_PID,6)

      CALL MITC6_INITIALIZE

      CALL MITC6_QUADRATURE ( RIP, SIP, WIP )

! **********************************************************************************************************************************
! Mass matrix (translational, at the mid-surface, no rotary inertia - same as MITC3+ and MITC4+). Consistent; subr EXPAND_MASS_DOFS
! row-sum lumps it for all solutions but eigenvalue analysis.

      IF (OPT(1) == 'Y') THEN

         M_1DOF(:,:) = ZERO

         DO I=1,NIP
            CALL MITC6_SHAPE_FUNCTIONS ( RIP(I), SIP(I), H, DH )
            CALL MITC6_COVARIANT_BASIS ( RIP(I), SIP(I), ZERO, G )
            AREAV  = CROSS3( G(:,1), G(:,2) )
            INTFAC = DSQRT(DOT_PRODUCT(AREAV, AREAV))*WIP(I)
            DO K=1,ELGP
               DO L=1,ELGP
                  M_1DOF(K,L) = M_1DOF(K,L) + H(K)*H(L)*MASS_PER_UNIT_AREA*INTFAC
               ENDDO
            ENDDO
         ENDDO

         CALL EXPAND_MASS_DOFS ( M_1DOF )

      ENDIF

! **********************************************************************************************************************************
! Element stiffness matrix
!
!    KE = int over mid-surface area of:
!       [Bm]' [A] [Bm]  +  [Bm]' [B] [Bb] + [Bb]' [B]' [Bm]  +  [Bb]' [D] [Bb]  +  [Bs]' [T] [Bs]  dA

      IF (OPT(4) == 'Y') THEN

         KE(1:NDOF,1:NDOF) = ZERO

         DO I=1,NIP
            R = RIP(I)
            S = SIP(I)

            CALL MITC6_BMBS ( R, S, BMI3, BBI3, BSI2 )

            CALL MITC6_COVARIANT_BASIS ( R, S, ZERO, G )
            AREAV  = CROSS3( G(:,1), G(:,2) )
            INTFAC = DSQRT(DOT_PRODUCT(AREAV, AREAV))*WIP(I)

            KE(1:NDOF,1:NDOF) = KE(1:NDOF,1:NDOF) +                                                                                &
                               ( MATMUL( TRANSPOSE(BMI3), MATMUL( SHELL_A, BMI3 ) )                                                &
                               + MATMUL( TRANSPOSE(BBI3), MATMUL( SHELL_D, BBI3 ) )                                                &
                               + MATMUL( TRANSPOSE(BSI2), MATMUL( SHELL_T, BSI2 ) )                                                &
                               + MATMUL( TRANSPOSE(BMI3), MATMUL( SHELL_B, BBI3 ) )                                                &
                               + MATMUL( TRANSPOSE(BBI3), MATMUL( TRANSPOSE(SHELL_B), BMI3 ) ) ) * INTFAC
         ENDDO
                                                           ! Symmetrize (round-off only)
         DO I=2,NDOF
            DO J=1,I-1
               KE(I,J) = HALF*(KE(I,J) + KE(J,I))
               KE(J,I) = KE(I,J)
            ENDDO
         ENDDO

      ENDIF

! **********************************************************************************************************************************
! Thermal loads, integrated with the temperature interpolated from the grid temperatures (shape functions h_i):
!
! Integrate the assumed thermal strains with each material's own CTE and through-thickness stiffness moments. TPRIME is stored
! in DT(ELGP+1,J); for a flat element the resultants reduce to A_alpha, B_alpha and D_alpha.

      IF (OPT(2) == 'Y') THEN

         PTE(1:NDOF,1:NTSUB) = ZERO
         UNIT_PTE_G(:)       = ZERO
         IF (PCOMP_PROPS == 'Y') THEN
            CALL GET_SHELL_PLY_THERMAL_DATA ( INT_ELEM_ID, PLY_A, PLY_T, PLY_ALPHA, PLY_Z, PLY_THICKNESS )
         ENDIF

         DO I=1,NIP
            R = RIP(I)
            S = SIP(I)

            CALL MITC6_BMBS ( R, S, BMI3, BBI3, BSI2 )
            CALL MITC6_SHAPE_FUNCTIONS ( R, S, H, DH )

            CALL MITC6_COVARIANT_BASIS ( R, S, ZERO, G )
            AREAV  = CROSS3( G(:,1), G(:,2) )
            INTFAC = DSQRT(DOT_PRODUCT(AREAV, AREAV))*WIP(I)

            NALP = ZERO  ;  MALP = ZERO  ;  QALP = ZERO
            NGRAD = ZERO ;  MGRAD = ZERO ;  QGRAD = ZERO
            IF (PCOMP_PROPS == 'Y') THEN
               DO JPLY=1,NUM_PLIES
                  CALL MITC6_THERM_STRAIN ( R, S, EPSM_TH, KAP_TH, GAM_TH, EPS_EQ, PLY_ALPHA(:,JPLY) )
                  Z = PLY_Z(JPLY)
                  Z2 = Z*Z + PLY_THICKNESS(JPLY)**2/12.0D0
                  NA = MATMUL( PLY_A(:,:,JPLY), EPSM_TH )
                  KA = MATMUL( PLY_A(:,:,JPLY), KAP_TH )
                  QA = MATMUL( PLY_T(:,:,JPLY), GAM_TH )
                  NALP = NALP + NA + Z*KA
                  MALP = MALP + Z*NA + Z2*KA
                  QALP = QALP + QA
                  NGRAD = NGRAD + Z*NA + Z2*KA
                  MGRAD = MGRAD + Z2*NA + (Z**3 + Z*PLY_THICKNESS(JPLY)**2/4.0D0)*KA
                  QGRAD = QGRAD + Z*QA
               ENDDO
            ELSE
               CALL MITC6_THERM_STRAIN ( R, S, EPSM_TH, KAP_TH, GAM_TH, EPS_EQ,                                      &
                                         (/ ALPVEC(1,1), ALPVEC(2,1), ALPVEC(4,1) /) )
               CALL MITC6_THERM_STRAIN ( R, S, EPS_B, KAP_B, GAM_AUX, EPS_EQ,                                         &
                                         (/ ALPVEC(1,2), ALPVEC(2,2), ALPVEC(4,2) /) )
               CALL MITC6_THERM_STRAIN ( R, S, EPS_4, KAP_4, GAM_AUX, EPS_EQ,                                         &
                                         (/ ALPVEC(1,4), ALPVEC(2,4), ALPVEC(4,4) /) )
               NALP = MATMUL( SHELL_A, EPSM_TH ) + MATMUL( SHELL_B, KAP_4 )
               MALP = MATMUL( TRANSPOSE(SHELL_B), EPS_4 ) + MATMUL( SHELL_D, KAP_B )
               QALP = MATMUL( SHELL_T, GAM_TH )
               NGRAD = MATMUL( SHELL_B, EPS_4 ) + MATMUL( SHELL_D, KAP_B )
               MGRAD = MATMUL( SHELL_D, EPS_B )
            ENDIF

            PT_TH = ( MATMUL( TRANSPOSE(BMI3), NALP ) + MATMUL( TRANSPOSE(BBI3), MALP )                                            &
                    + MATMUL( TRANSPOSE(BSI2), QALP ) ) * INTFAC
            UNIT_PTE_G = UNIT_PTE_G + ( MATMUL( TRANSPOSE(BMI3), NGRAD ) + MATMUL( TRANSPOSE(BBI3), MGRAD )                       &
                                         + MATMUL( TRANSPOSE(BSI2), QGRAD ) ) * INTFAC

            DO J=1,NTSUB
               TGP = DOT_PRODUCT( H(1:NG), DT(1:NG,J) )
               PTE(1:NDOF,J) = PTE(1:NDOF,J) + PT_TH(1:NDOF)*(TGP - TREF(1))
            ENDDO
         ENDDO

         DO J=1,NTSUB
            PTE(1:NDOF,J) = PTE(1:NDOF,J) + UNIT_PTE_G(1:NDOF) * DT(ELGP+1,J)
         ENDDO

      ENDIF

! **********************************************************************************************************************************
! Strain recovery matrices at the centroid (stress point 1) and at the corner grids 1-3 (stress points 2-4), in the local system at
! each point.

      IF ((OPT(3) == 'Y') .OR. (OPT(6) == 'Y')) THEN

         THERM_KAPPA(:,:) = ZERO
         THERM_EPSM(:,:)  = ZERO
         THERM_GAM(:,:)   = ZERO
         THERM_EPSM_B(:,:) = ZERO
         THERM_EPSM_4(:,:) = ZERO
         THERM_KAPPA_4(:,:) = ZERO

         DO K=1,NSTR
            CALL MITC6_STRESS_POINT_RS ( K, R, S )
            CALL MITC6_BMBS ( R, S, BMI3, BBI3, BSI2 )
            BE1(1:3,1:NDOF,K) = BMI3(1:3,1:NDOF)
            BE2(1:3,1:NDOF,K) = BBI3(1:3,1:NDOF)
            BE3(1:2,1:NDOF,K) = BSI2(1:2,1:NDOF)
            CALL MITC6_THERM_STRAIN ( R, S, EPSM_TH, KAP_TH, THERM_GAM(1:2,K), EPS_EQ,                                     &
                                      (/ ALPVEC(1,1), ALPVEC(2,1), ALPVEC(4,1) /) )
            THERM_EPSM(1:3,K) = EPSM_TH - EPS_EQ
            CALL MITC6_THERM_STRAIN ( R, S, EPS_B, THERM_KAPPA(1:3,K), GAM_AUX, EPS_EQ,                                      &
                                      (/ ALPVEC(1,2), ALPVEC(2,2), ALPVEC(4,2) /) )
            THERM_EPSM_B(1:3,K) = EPS_B - EPS_EQ
            CALL MITC6_THERM_STRAIN ( R, S, EPS_4, THERM_KAPPA_4(1:3,K), GAM_AUX, EPS_EQ,                                    &
                                      (/ ALPVEC(1,4), ALPVEC(2,4), ALPVEC(4,4) /) )
            THERM_EPSM_4(1:3,K) = EPS_4 - EPS_EQ
         ENDDO

      ENDIF

! **********************************************************************************************************************************
! Pressure loads: work equivalent grid forces of the pressure acting along the mid-surface normal (PLOAD4 corner pressures
! interpolated linearly, as Nastran does for the CTRIA6), plus the in-plane components PRESS(1), PRESS(2) along element x, y.

      IF (OPT(5) == 'Y') THEN

         PPE(1:NDOF,1:NSUB) = ZERO

         CALL MITC6_SET_NODES ( .FALSE. )             ! Pressure acts on the grid surface

         DO I=1,NIP
            R = RIP(I)
            S = SIP(I)

            CALL MITC6_SHAPE_FUNCTIONS ( R, S, H, DH )
            CALL MITC6_COVARIANT_BASIS ( R, S, ZERO, G )
            AREAV = CROSS3( G(:,1), G(:,2) )               ! = unit normal * dA/(dr ds)
            DETJ  = DSQRT(DOT_PRODUCT(AREAV, AREAV))

            DO J=1,NSUB
               PGAUSS = (ONE - R - S)*PRESS(4,J) + R*PRESS(5,J) + S*PRESS(6,J)
               DO GP=1,NG
                  K = (GP-1)*6
                  PPE(K+1:K+3,J) = PPE(K+1:K+3,J) + AREAV(1:3)*H(GP)*WIP(I)*PGAUSS
                  PPE(K+1,J)     = PPE(K+1,J) + H(GP)*DETJ*WIP(I)*PRESS(1,J)
                  PPE(K+2,J)     = PPE(K+2,J) + H(GP)*DETJ*WIP(I)*PRESS(2,J)
               ENDDO
            ENDDO
         ENDDO


         CALL MITC6_SET_NODES ( .TRUE. )
      ENDIF

! **********************************************************************************************************************************
! Linear differential stiffness matrix. At each integration point the membrane forces are summed over the plies from the ply
! strains e0 + z*k, so that N = [A]{e0} + [B]{k} for coupled
! laminates and thermal strains are removed as in stress recovery. Then
!
!    [k_sigma] = int  DPSHX' [ Nx Nxy ; Nxy Ny ] DPSHX dA      (Cook, Malkus, Plesha, 3rd ed, section 14.3)
!
! with DPSHX the derivatives of the 6 shape functions wrt the local x, y. Applied to the 3 translations of each grid.

      IF ((OPT(6) == 'Y') .AND. (LOAD_ISTEP > 1)) THEN

         SAVE_BE1 = BE1(1:3,1:NDOF,1)                      ! Stress point 1 is borrowed for the integration points
         SAVE_BE2 = BE2(1:3,1:NDOF,1)
         SAVE_BE3 = BE3(1:2,1:NDOF,1)
         SAVE_TK  = THERM_KAPPA(1:3,1)
         SAVE_TE  = THERM_EPSM(1:3,1)
         SAVE_TG  = THERM_GAM(1:2,1)
         SAVE_TEB = THERM_EPSM_B(1:3,1)
         SAVE_TE4 = THERM_EPSM_4(1:3,1)
         SAVE_TK4 = THERM_KAPPA_4(1:3,1)

         KED(1:NDOF,1:NDOF) = ZERO

         CALL GET_ELEM_NUM_PLIES ( INT_ELEM_ID )           ! Get NUM_PLIES

         DO I=1,NIP
            R = RIP(I)
            S = SIP(I)

            IF (PCOMP_PROPS == 'Y') THEN
               PLY_NUM = 0
               CALL SHELL_ABD_MATRICES ( INT_ELEM_ID, 'N' )
            ENDIF
            FULL_THICK = EPROP(1)
            CALL MITC6_BMBS ( R, S, BMI3, BBI3, BSI2 )
            CALL MITC6_SHAPE_FUNCTIONS ( R, S, H, DH )
            BE1(1:3,1:NDOF,1) = BMI3
            BE2(1:3,1:NDOF,1) = BBI3
            BE3(1:2,1:NDOF,1) = BSI2

            FORCEx  = ZERO
            FORCEy  = ZERO
            FORCExy = ZERO

            DO JPLY=1,NUM_PLIES
               IF (PCOMP_PROPS == 'N') THEN                ! EM is already set
                  TPLY = EPROP(1)
                  CALL ELMDIS
               ELSE
                  PLY_NUM = JPLY                           ! Used by SHELL_ABD_MATRICES
                  CALL SHELL_ABD_MATRICES ( INT_ELEM_ID, 'N' )
                  CALL ELMDIS
               ENDIF
               PLY_THICK = EPROP(1)
               EPROP(1) = FULL_THICK
               CALL MITC6_THERM_STRAIN ( R, S, EPSM_TH, KAP_TH, THERM_GAM(1:2,1), EPS_EQ,                                   &
                                         (/ ALPVEC(1,1), ALPVEC(2,1), ALPVEC(4,1) /) )
               THERM_EPSM(1:3,1) = EPSM_TH - EPS_EQ
               CALL MITC6_THERM_STRAIN ( R, S, EPS_B, THERM_KAPPA(1:3,1), GAM_AUX, EPS_EQ,                                  &
                                         (/ ALPVEC(1,2), ALPVEC(2,2), ALPVEC(4,2) /) )
               THERM_EPSM_B(1:3,1) = EPS_B - EPS_EQ
               CALL MITC6_THERM_STRAIN ( R, S, EPS_4, THERM_KAPPA_4(1:3,1), GAM_AUX, EPS_EQ,                                &
                                         (/ ALPVEC(1,4), ALPVEC(2,4), ALPVEC(4,4) /) )
               THERM_EPSM_4(1:3,1) = EPS_4 - EPS_EQ
               EPROP(1) = PLY_THICK
               IF (PCOMP_PROPS == 'Y') THEN
                  CALL ELEM_STRE_STRN_ARRAYS ( 1, 'Y', H, ZPLY, .TRUE. )
               ELSE
                  CALL ELEM_STRE_STRN_ARRAYS ( 1, 'Y', H )
               ENDIF
               FORCEx  = FORCEx  + TPLY*STRESS(1)
               FORCEy  = FORCEy  + TPLY*STRESS(2)
               FORCExy = FORCExy + TPLY*STRESS(3)
            ENDDO

            DUM11(1,1) = FORCEx  ; DUM11(1,2) = FORCExy
            DUM11(2,1) = FORCExy ; DUM11(2,2) = FORCEy

            CALL MITC6_LOCAL_SHAPE_DERIVS ( R, S, DPSHX, DETJ )
            INTFAC = DETJ*WIP(I)

            KS = MATMUL( TRANSPOSE(DPSHX), MATMUL( DUM11, DPSHX ) ) * INTFAC

            DO K=1,NG
               DO L=1,NG
                  KI = (K-1)*6
                  KJ = (L-1)*6
                  KED(KI+1,KJ+1) = KED(KI+1,KJ+1) + KS(K,L)
                  KED(KI+2,KJ+2) = KED(KI+2,KJ+2) + KS(K,L)
                  KED(KI+3,KJ+3) = KED(KI+3,KJ+3) + KS(K,L)
               ENDDO
            ENDDO

         ENDDO

         IF (PCOMP_PROPS == 'Y') THEN                      ! Restore the whole-laminate matrices
            PLY_NUM = 0
            CALL SHELL_ABD_MATRICES ( INT_ELEM_ID, 'N' )
         ENDIF

         BE1(1:3,1:NDOF,1)  = SAVE_BE1
         BE2(1:3,1:NDOF,1)  = SAVE_BE2
         BE3(1:2,1:NDOF,1)  = SAVE_BE3
         THERM_KAPPA(1:3,1) = SAVE_TK
         THERM_EPSM(1:3,1)  = SAVE_TE
         THERM_GAM(1:2,1)   = SAVE_TG
         THERM_EPSM_B(1:3,1) = SAVE_TEB
         THERM_EPSM_4(1:3,1) = SAVE_TE4
         THERM_KAPPA_4(1:3,1) = SAVE_TK4

      ENDIF

      EPROP(1) = SAVED_THICK
      RETURN

! **********************************************************************************************************************************

      END SUBROUTINE MITC6

! ##################################################################################################################################

      FUNCTION CROSS3 ( A, B )

      USE PENTIUM_II_KIND, ONLY       :  DOUBLE

      IMPLICIT NONE

      REAL(DOUBLE), INTENT(IN)        :: A(3), B(3)
      REAL(DOUBLE)                    :: CROSS3(3)

      CROSS3(1) = A(2)*B(3) - A(3)*B(2)
      CROSS3(2) = A(3)*B(1) - A(1)*B(3)
      CROSS3(3) = A(1)*B(2) - A(2)*B(1)

      END FUNCTION CROSS3

! ##################################################################################################################################

      SUBROUTINE MITC6_QUADRATURE ( R, S, W )

! 7-point degree-5 rule on the parent triangle (weights sum to 1/2), in full double precision.

      USE PENTIUM_II_KIND, ONLY       :  DOUBLE

      IMPLICIT NONE

      REAL(DOUBLE), INTENT(OUT)       :: R(NIP), S(NIP), W(NIP)
      REAL(DOUBLE)                    :: SQ15, A1, B1, A2, B2, W1, W2, W3

      SQ15 = DSQRT(15.0D0)
      A1   = (6.0D0 - SQ15)/21.0D0                         ! 0.1012865073...
      B1   = (9.0D0 + 2.0D0*SQ15)/21.0D0                   ! 0.7974269853...
      A2   = (6.0D0 + SQ15)/21.0D0                         ! 0.4701420641...
      B2   = (9.0D0 - 2.0D0*SQ15)/21.0D0                   ! 0.0597158717...
      W1   = 9.0D0/80.0D0
      W2   = (155.0D0 - SQ15)/2400.0D0
      W3   = (155.0D0 + SQ15)/2400.0D0

      R(1) = 1.0D0/3.0D0 ;  S(1) = 1.0D0/3.0D0 ;  W(1) = W1
      R(2) = A1          ;  S(2) = A1          ;  W(2) = W2
      R(3) = B1          ;  S(3) = A1          ;  W(3) = W2
      R(4) = A1          ;  S(4) = B1          ;  W(4) = W2
      R(5) = A2          ;  S(5) = A2          ;  W(5) = W3
      R(6) = B2          ;  S(6) = A2          ;  W(6) = W3
      R(7) = A2          ;  S(7) = B2          ;  W(7) = W3

      END SUBROUTINE MITC6_QUADRATURE

! ##################################################################################################################################

      SUBROUTINE MITC6_STRESS_POINT_RS ( K, R, S )

! Isoparametric coordinates of stress recovery point K: 1 = centroid, 2-4 = corner grids 1-3.

      USE PENTIUM_II_KIND, ONLY       :  LONG, DOUBLE
      USE CONSTANTS_1, ONLY           :  ZERO, ONE, THIRD

      IMPLICIT NONE

      INTEGER(LONG), INTENT(IN)       :: K
      REAL(DOUBLE), INTENT(OUT)       :: R, S

      SELECT CASE (K)
         CASE (1)     ;  R = THIRD  ;  S = THIRD
         CASE (2)     ;  R = ZERO   ;  S = ZERO
         CASE (3)     ;  R = ONE    ;  S = ZERO
         CASE DEFAULT ;  R = ZERO   ;  S = ONE
      END SELECT

      END SUBROUTINE MITC6_STRESS_POINT_RS

! ##################################################################################################################################

      SUBROUTINE MITC6_SET_NODES ( WITH_OFFSETS )

! Element geometry nodes XG: the grid coordinates XEL, plus the offset vector OFFDIS of each offset grid if WITH_OFFSETS.

      USE PENTIUM_II_KIND, ONLY       :  LONG
      USE MODEL_STUF, ONLY            :  XEL, OFFDIS, OFFSET

      IMPLICIT NONE

      LOGICAL, INTENT(IN)             :: WITH_OFFSETS
      INTEGER(LONG)                   :: I

      DO I=1,6
         XG(I,1:3) = XEL(I,1:3)
         IF (WITH_OFFSETS .AND. (OFFSET(I) == 'Y')) XG(I,1:3) = XG(I,1:3) + OFFDIS(I,1:3)
      ENDDO

      END SUBROUTINE MITC6_SET_NODES

! ##################################################################################################################################

      SUBROUTINE MITC6_INITIALIZE

! Director vector and thickness at the 6 grids, stored in MITC_STUF (DIRECTOR, DIR_THICKNESS) along with the grid r, s (GP_RS).
!
! The director at a grid is the mid-surface normal there (g_r x g_s of the quadratic geometry at the grid) unless the grid has an
! SNORM, in which case the SNORM is used as for the TRIA3 and QUAD4 and the thickness along the director is scaled so that the
! normal thickness stays EPROP(1).

      USE PENTIUM_II_KIND, ONLY       :  LONG, DOUBLE
      USE IOUNT1, ONLY                :  ERR, F06
      USE SCONTR, ONLY                :  FATAL_ERR
      USE MODEL_STUF, ONLY            :  EPROP, BGRID, GRID_SNORM, TE, EID
      USE CONSTANTS_1, ONLY           :  ZERO, ONE, HALF
      USE MITC_STUF, ONLY             :  DIRECTOR, DIR_THICKNESS, GP_RS
      USE FULL_MATRIX_ALGEBRA, ONLY   :  MATMULT_FFF
      USE FILE_LIFECYCLE, ONLY        :  OUTA_HERE

      IMPLICIT NONE

      INTEGER(LONG)                   :: GP                ! Element grid point number

      REAL(DOUBLE)                    :: NORMAL(3)         ! Mid-surface normal at a grid, element coordinates
      REAL(DOUBLE)                    :: SNORM(3)          ! SNORM of a grid in basic coordinates
      REAL(DOUBLE)                    :: THICKNESS_FACTOR
      REAL(DOUBLE)                    :: GMID(3,2)         ! g_r, g_s of the mid-surface

! **********************************************************************************************************************************

      GP_RS(1,1) = ZERO  ;  GP_RS(2,1) = ZERO
      GP_RS(1,2) = ONE   ;  GP_RS(2,2) = ZERO
      GP_RS(1,3) = ZERO  ;  GP_RS(2,3) = ONE
      GP_RS(1,4) = HALF  ;  GP_RS(2,4) = ZERO
      GP_RS(1,5) = HALF  ;  GP_RS(2,5) = HALF
      GP_RS(1,6) = ZERO  ;  GP_RS(2,6) = HALF

      CALL MITC6_SET_NODES ( .TRUE. )

      DO GP=1,NG

         CALL MITC6_MIDSURFACE_TANGENTS ( GP_RS(1,GP), GP_RS(2,GP), GMID )
         NORMAL = CROSS3( GMID(:,1), GMID(:,2) )
         IF (DOT_PRODUCT(NORMAL, NORMAL) <= ZERO) THEN
            WRITE(ERR,1001) EID, GP
            WRITE(F06,1001) EID, GP
            FATAL_ERR = FATAL_ERR + 1
            CALL OUTA_HERE ( 'Y' )
         ENDIF
         NORMAL = NORMAL / DSQRT(DOT_PRODUCT(NORMAL, NORMAL))

         SNORM = GRID_SNORM(BGRID(GP),:)

         IF (ANY(SNORM /= ZERO)) THEN                      ! Transform SNORM from basic to XEL element coordinates.
            CALL MATMULT_FFF ( TE, SNORM, 3, 3, 1, DIRECTOR(:,GP) )
            DIRECTOR(:,GP) = DIRECTOR(:,GP) / DSQRT(DOT_PRODUCT(DIRECTOR(:,GP), DIRECTOR(:,GP)))
            IF (DOT_PRODUCT(DIRECTOR(:,GP), NORMAL) < ZERO) THEN
               DIRECTOR(:,GP) = -DIRECTOR(:,GP)            ! SNORM may point either way
            ENDIF
         ELSE
            DIRECTOR(:,GP) = NORMAL
         ENDIF

         THICKNESS_FACTOR = DOT_PRODUCT(DIRECTOR(:,GP), NORMAL)

         IF (THICKNESS_FACTOR < 0.01D0) THEN
            WRITE(ERR,*) ' *ERROR: SNORM IS TOO FAR FROM MIDSURFACE NORMAL'
            WRITE(F06,*) ' *ERROR: SNORM IS TOO FAR FROM MIDSURFACE NORMAL'
            FATAL_ERR = FATAL_ERR + 1
            CALL OUTA_HERE ( 'Y' )
         ENDIF

         DIR_THICKNESS(GP) = EPROP(1) / THICKNESS_FACTOR

      ENDDO

      RETURN

 1001 FORMAT(' *ERROR      : CTRIA6 ',I8,' HAS A ZERO MID-SURFACE AREA JACOBIAN AT ITS GRID NUMBER ',I2,' (DEGENERATE GEOMETRY)')

      END SUBROUTINE MITC6_INITIALIZE

! ##################################################################################################################################

      SUBROUTINE MITC6_SHAPE_FUNCTIONS ( R, S, H, DH )

! Quadratic triangle shape functions (CTRIA6 grid order: corners 1-3, mid-sides 4 (1-2), 5 (2-3), 6 (3-1)) and r, s derivatives.

      USE PENTIUM_II_KIND, ONLY       :  DOUBLE
      USE CONSTANTS_1, ONLY           :  ONE, TWO, FOUR

      IMPLICIT NONE

      REAL(DOUBLE), INTENT(IN)        :: R, S
      REAL(DOUBLE), INTENT(OUT)       :: H(NG)
      REAL(DOUBLE), INTENT(OUT)       :: DH(2,NG)

      REAL(DOUBLE)                    :: T

! **********************************************************************************************************************************

      T = ONE - R - S

      H(1) = T*(TWO*T - ONE)
      H(2) = R*(TWO*R - ONE)
      H(3) = S*(TWO*S - ONE)
      H(4) = FOUR*R*T
      H(5) = FOUR*R*S
      H(6) = FOUR*S*T

      DH(1,1) = ONE - FOUR*T     ;  DH(2,1) = ONE - FOUR*T
      DH(1,2) = FOUR*R - ONE     ;  DH(2,2) = 0.0D0
      DH(1,3) = 0.0D0            ;  DH(2,3) = FOUR*S - ONE
      DH(1,4) = FOUR*(T - R)     ;  DH(2,4) = -FOUR*R
      DH(1,5) = FOUR*S           ;  DH(2,5) =  FOUR*R
      DH(1,6) = -FOUR*S          ;  DH(2,6) = FOUR*(T - S)

      RETURN

      END SUBROUTINE MITC6_SHAPE_FUNCTIONS

! ##################################################################################################################################

      SUBROUTINE MITC6_MIDSURFACE_TANGENTS ( R, S, GMID )

! g_r, g_s of the mid-surface (from the grid coordinates only), element coordinates

      USE PENTIUM_II_KIND, ONLY       :  LONG, DOUBLE
      USE MODEL_STUF, ONLY            :  XEL
      USE CONSTANTS_1, ONLY           :  ZERO

      IMPLICIT NONE

      REAL(DOUBLE), INTENT(IN)        :: R, S
      REAL(DOUBLE), INTENT(OUT)       :: GMID(3,2)

      INTEGER(LONG)                   :: I
      REAL(DOUBLE)                    :: H(NG), DH(2,NG)

      CALL MITC6_SHAPE_FUNCTIONS ( R, S, H, DH )

      GMID(:,:) = ZERO
      DO I=1,NG
         GMID(:,1) = GMID(:,1) + DH(1,I)*XG(I,1:3)
         GMID(:,2) = GMID(:,2) + DH(2,I)*XG(I,1:3)
      ENDDO

      END SUBROUTINE MITC6_MIDSURFACE_TANGENTS

! ##################################################################################################################################

      SUBROUTINE MITC6_COVARIANT_BASIS ( R, S, T, G )

! Covariant basis g_r, g_s, g_t (columns of G) in element coordinates:
!    x(r,s,t) = sum_i h_i x_i + (t/2) sum_i h_i a_i V_n^i

      USE PENTIUM_II_KIND, ONLY       :  LONG, DOUBLE
      USE MODEL_STUF, ONLY            :  XEL
      USE CONSTANTS_1, ONLY           :  ZERO, HALF
      USE MITC_STUF, ONLY             :  DIRECTOR, DIR_THICKNESS

      IMPLICIT NONE

      REAL(DOUBLE), INTENT(IN)        :: R, S, T
      REAL(DOUBLE), INTENT(OUT)       :: G(3,3)

      INTEGER(LONG)                   :: I
      REAL(DOUBLE)                    :: H(NG), DH(2,NG)
      REAL(DOUBLE)                    :: AV(3)

! **********************************************************************************************************************************

      CALL MITC6_SHAPE_FUNCTIONS ( R, S, H, DH )

      G(:,:) = ZERO
      DO I=1,NG
         AV = DIR_THICKNESS(I)*DIRECTOR(:,I)
         G(:,1) = G(:,1) + DH(1,I)*XG(I,1:3) + HALF*T*DH(1,I)*AV
         G(:,2) = G(:,2) + DH(2,I)*XG(I,1:3) + HALF*T*DH(2,I)*AV
         G(:,3) = G(:,3) + HALF*H(I)*AV
      ENDDO

      RETURN

      END SUBROUTINE MITC6_COVARIANT_BASIS

! ##################################################################################################################################

      SUBROUTINE MITC6_LOCAL_BASIS ( R, S, EL )

! Local Cartesian basis at mid-surface point (R,S), as columns of EL in element coordinates:
!    e3 = unit (g_r x g_s), e1 = element x projected on the tangent plane, e2 = e3 x e1.
! If element x is (nearly) normal to the surface at the point, element y is projected instead.

      USE PENTIUM_II_KIND, ONLY       :  DOUBLE
      USE CONSTANTS_1, ONLY           :  ZERO, ONE

      IMPLICIT NONE

      REAL(DOUBLE), INTENT(IN)        :: R, S
      REAL(DOUBLE), INTENT(OUT)       :: EL(3,3)

      REAL(DOUBLE)                    :: GMID(3,2), E1(3), E3(3), XE(3), YE(3), MAG

! **********************************************************************************************************************************

      CALL MITC6_MIDSURFACE_TANGENTS ( R, S, GMID )
      E3  = CROSS3( GMID(:,1), GMID(:,2) )
      E3  = E3/DSQRT(DOT_PRODUCT(E3, E3))

      XE  = (/ ONE, ZERO, ZERO /)
      E1  = XE - E3*DOT_PRODUCT(XE, E3)
      MAG = DSQRT(DOT_PRODUCT(E1, E1))
      IF (MAG < 1.0D-6) THEN
         YE  = (/ ZERO, ONE, ZERO /)
         E1  = CROSS3( YE - E3*DOT_PRODUCT(YE, E3), E3 )
         MAG = DSQRT(DOT_PRODUCT(E1, E1))
      ENDIF
      E1 = E1/MAG

      EL(:,1) = E1
      EL(:,2) = CROSS3( E3, E1 )
      EL(:,3) = E3

      END SUBROUTINE MITC6_LOCAL_BASIS

! ##################################################################################################################################

      SUBROUTINE MITC6_LOCAL_SHAPE_DERIVS ( R, S, DPSHX, DETJ )

! Derivatives of the 6 shape functions wrt the local x, y at mid-surface point (R,S), and the area Jacobian |g_r x g_s|.

      USE PENTIUM_II_KIND, ONLY       :  DOUBLE

      IMPLICIT NONE

      REAL(DOUBLE), INTENT(IN)        :: R, S
      REAL(DOUBLE), INTENT(OUT)       :: DPSHX(2,NG)
      REAL(DOUBLE), INTENT(OUT)       :: DETJ

      REAL(DOUBLE)                    :: H(NG), DH(2,NG), GMID(3,2), EL(3,3), JAC(2,2), JACI(2,2)

      CALL MITC6_SHAPE_FUNCTIONS ( R, S, H, DH )
      CALL MITC6_MIDSURFACE_TANGENTS ( R, S, GMID )
      CALL MITC6_LOCAL_BASIS ( R, S, EL )

      JAC(1,1) = DOT_PRODUCT(GMID(:,1), EL(:,1))  ;  JAC(1,2) = DOT_PRODUCT(GMID(:,1), EL(:,2))
      JAC(2,1) = DOT_PRODUCT(GMID(:,2), EL(:,1))  ;  JAC(2,2) = DOT_PRODUCT(GMID(:,2), EL(:,2))
      DETJ = JAC(1,1)*JAC(2,2) - JAC(1,2)*JAC(2,1)
      JACI(1,1) =  JAC(2,2)/DETJ
      JACI(1,2) = -JAC(1,2)/DETJ
      JACI(2,1) = -JAC(2,1)/DETJ
      JACI(2,2) =  JAC(1,1)/DETJ
      DPSHX = MATMUL( JACI, DH )

      END SUBROUTINE MITC6_LOCAL_SHAPE_DERIVS

! ##################################################################################################################################

      SUBROUTINE MITC6_DISP_GRAD ( R, S, T, UM, UB )

! Displacement gradient operators:
!    u(r,s,t) = sum_i h_i u_i + (t/2) sum_i h_i a_i (theta_i x V_n^i)
! d u / d xi_J = ( UM(:,:,J) + UB(:,:,J) ) * q,  J = 1 (r), 2 (s), 3 (t), q = the 36 element DOF. UM holds the grid translation
! terms, UB the rotation terms; theta x (a V_n) = -[a V_n]_x theta.

      USE PENTIUM_II_KIND, ONLY       :  LONG, DOUBLE
      USE CONSTANTS_1, ONLY           :  ZERO, HALF
      USE MITC_STUF, ONLY             :  DIRECTOR, DIR_THICKNESS

      IMPLICIT NONE

      REAL(DOUBLE), INTENT(IN)        :: R, S, T
      REAL(DOUBLE), INTENT(OUT)       :: UM(3,NDOF,3)
      REAL(DOUBLE), INTENT(OUT)       :: UB(3,NDOF,3)

      INTEGER(LONG)                   :: I, J, K
      REAL(DOUBLE)                    :: H(NG), DH(2,NG)
      REAL(DOUBLE)                    :: AV(3)
      REAL(DOUBLE)                    :: CX(3,3)           ! theta x AV = CX * theta

! **********************************************************************************************************************************

      CALL MITC6_SHAPE_FUNCTIONS ( R, S, H, DH )

      UM(:,:,:) = ZERO
      UB(:,:,:) = ZERO

      DO I=1,NG
         K = 6*(I-1)
         DO J=1,2
            UM(1,K+1,J) = DH(J,I)
            UM(2,K+2,J) = DH(J,I)
            UM(3,K+3,J) = DH(J,I)
         ENDDO
         AV = DIR_THICKNESS(I)*DIRECTOR(:,I)
         CX(1,1) =  ZERO   ;  CX(1,2) =  AV(3)  ;  CX(1,3) = -AV(2)
         CX(2,1) = -AV(3)  ;  CX(2,2) =  ZERO   ;  CX(2,3) =  AV(1)
         CX(3,1) =  AV(2)  ;  CX(3,2) = -AV(1)  ;  CX(3,3) =  ZERO
         DO J=1,2
            UB(:,K+4:K+6,J) = HALF*T*DH(J,I)*CX
         ENDDO
         UB(:,K+4:K+6,3) = HALF*H(I)*CX
      ENDDO

      RETURN

      END SUBROUTINE MITC6_DISP_GRAD

! ##################################################################################################################################

      SUBROUTINE MITC6_COVARIANT_STRAINS ( R, S, T, MEMBRANE, BENDING, E )

! Covariant strain components e_ij = 1/2 ( g_i . u_,j + g_j . u_,i ) at (R,S,T), directly from the interpolations, as rows of a
! strain-displacement matrix. Rows: 1 rr, 2 ss, 3 tt (not used, left 0), 4 rs, 5 st, 6 rt.
!
! As in subr MITC3_COVARIANT_STRAIN_ROW the geometry is split into the mid-surface part (g_r, g_s at T = 0) and the director part,
! and the displacement into translations (u_m) and rotations (u_b), so that membrane (x_m . u_m) and bending (all other products)
! parts can be returned separately.

      USE PENTIUM_II_KIND, ONLY       :  LONG, DOUBLE
      USE CONSTANTS_1, ONLY           :  ZERO, HALF

      IMPLICIT NONE

      REAL(DOUBLE), INTENT(IN)        :: R, S, T
      LOGICAL, INTENT(IN)             :: MEMBRANE, BENDING
      REAL(DOUBLE), INTENT(OUT)       :: E(6,NDOF)

      INTEGER(LONG)                   :: IR
      INTEGER(LONG), PARAMETER        :: II(6) = (/ 1, 2, 3, 1, 2, 1 /)
      INTEGER(LONG), PARAMETER        :: JJ(6) = (/ 1, 2, 3, 2, 3, 3 /)
      REAL(DOUBLE)                    :: G(3,3), G0(3,3), GB(3,3)
      REAL(DOUBLE)                    :: UM(3,NDOF,3), UB(3,NDOF,3)
      INTEGER(LONG)                   :: I, J

! **********************************************************************************************************************************

      CALL MITC6_COVARIANT_BASIS ( R, S, ZERO, G0 )
      CALL MITC6_COVARIANT_BASIS ( R, S, T   , G  )
      GB(:,1:2) = G(:,1:2) - G0(:,1:2)
      GB(:,3)   = G(:,3)
      G0(:,3)   = ZERO

      CALL MITC6_DISP_GRAD ( R, S, T, UM, UB )

      E(:,:) = ZERO

      DO IR=1,6
         IF (IR == 3) CYCLE
         I = II(IR)
         J = JJ(IR)
         IF (MEMBRANE) THEN
            E(IR,:) = E(IR,:) + HALF*( MATMUL( G0(:,I), UM(:,:,J) ) + MATMUL( G0(:,J), UM(:,:,I) ) )
         ENDIF
         IF (BENDING) THEN
            E(IR,:) = E(IR,:) + HALF*( MATMUL( G0(:,I), UB(:,:,J) ) + MATMUL( G0(:,J), UB(:,:,I) ) )                               &
                              + HALF*( MATMUL( GB(:,I), UM(:,:,J) ) + MATMUL( GB(:,J), UM(:,:,I) ) )                               &
                              + HALF*( MATMUL( GB(:,I), UB(:,:,J) ) + MATMUL( GB(:,J), UB(:,:,I) ) )
         ENDIF
      ENDDO

      RETURN

      END SUBROUTINE MITC6_COVARIANT_STRAINS

! ##################################################################################################################################

      SUBROUTINE MITC6_B ( R, S, T, MEMBRANE, BENDING, SHEAR, B )

! Strain-displacement matrix (6 x 36) in the local Cartesian system at (R,S,T). Rows: xx, yy, zz, xy, yz, zx with the shear rows as
! engineering strains (same row convention as MITC3_B and MITC4_B).
!
! The covariant strains of the displacement interpolation are evaluated at the 9 tying points of subr MITC6_TYING_POINTS and
! replaced by the assumed strain fields of subrs MITC6_INPLANE_AS (e_rr, e_ss, e_rs) and MITC6_SHEAR_AS (e_rt, e_st), then carried
! to the local Cartesian system by subr MITC6_TRANSFORM.

      USE PENTIUM_II_KIND, ONLY       :  LONG, DOUBLE
      USE CONSTANTS_1, ONLY           :  ZERO

      IMPLICIT NONE

      REAL(DOUBLE), INTENT(IN)        :: R, S, T
      LOGICAL, INTENT(IN)             :: MEMBRANE, BENDING, SHEAR
      REAL(DOUBLE), INTENT(OUT)       :: B(6,NDOF)

      REAL(DOUBLE)                    :: PR(10), PS(10)    ! Tying point coordinates
      REAL(DOUBLE)                    :: ET(6,NDOF,10)     ! Covariant strains at the tying points
      REAL(DOUBLE)                    :: BCOV(6,NDOF)      ! Assumed covariant (tensor) strains: rr, ss, tt, rs, st, rt
      INTEGER(LONG)                   :: IP

! **********************************************************************************************************************************

      CALL MITC6_TYING_POINTS ( PR, PS )

      BCOV(:,:) = ZERO

      IF (MEMBRANE .OR. BENDING) THEN
         DO IP=1,9
            CALL MITC6_COVARIANT_STRAINS ( PR(IP), PS(IP), T, MEMBRANE, BENDING, ET(:,:,IP) )
         ENDDO
         CALL MITC6_INPLANE_AS ( R, S, NDOF, ET, BCOV )
      ENDIF

      IF (SHEAR) THEN
         DO IP=1,10
            IF ((IP == 3) .OR. (IP == 6) .OR. (IP == 9)) CYCLE
            CALL MITC6_COVARIANT_STRAINS ( PR(IP), PS(IP), T, .TRUE., .TRUE., ET(:,:,IP) )
         ENDDO
         CALL MITC6_SHEAR_AS ( R, S, NDOF, ET, BCOV )
      ENDIF

      CALL MITC6_TRANSFORM ( R, S, T, NDOF, BCOV, B )

      RETURN

      END SUBROUTINE MITC6_B

! ##################################################################################################################################

      SUBROUTINE MITC6_TYING_POINTS ( PR, PS )

! Tying points (r1 = 1/2 - 1/(2 sqrt3), r2 = 1/2 + 1/(2 sqrt3), the 2-point Gauss positions on an edge; c = 1/sqrt3; C = centroid):
!
!    in-plane                                                transverse shear
!    P1 = (r1, 0)   P2 = (r2, 0)   P3 = (r1, c)    e_rr      e_rt at P1, P2 (edge 1-2)
!    P4 = (0, r1)   P5 = (0, r2)   P6 = (c, r1)    e_ss      e_st at P4, P5 (edge 3-1)
!    P7 = (r2, r1)  P8 = (r1, r2)  P9 = (r1, r1)   e_qq      e_st - e_rt at P7, P8 (edge 2-3)
!    P10 = C = (1/3, 1/3)                                    e_rt, e_st (TRIA6TYP = MITC6 only)
!
! The interior in-plane points P3, P6, P9 are those of the FEMaster MITC6 shell; with them the in-plane interpolation does not lock
! on coarse curved meshes (tying e_rr, e_ss, e_qq at the centroid instead gave strong membrane locking in the pinched hemisphere).

      USE PENTIUM_II_KIND, ONLY       :  DOUBLE
      USE CONSTANTS_1, ONLY           :  ZERO, THREE, HALF, THIRD

      IMPLICIT NONE

      REAL(DOUBLE), INTENT(OUT)       :: PR(10), PS(10)
      REAL(DOUBLE)                    :: SQ3, R1, R2, CI

      SQ3 = DSQRT(THREE)
      R1  = HALF - HALF/SQ3
      R2  = HALF + HALF/SQ3
      CI  = 1.0D0/SQ3

      PR = (/ R1  , R2  , R1, ZERO, ZERO, CI, R2, R1, R1, THIRD /)
      PS = (/ ZERO, ZERO, CI, R1  , R2  , R1, R1, R2, R1, THIRD /)

      END SUBROUTINE MITC6_TYING_POINTS

! ##################################################################################################################################

      SUBROUTINE MITC6_INPLANE_AS ( R, S, NC, ET, BCOV )

! In-plane assumed covariant strains at (R,S) from their values ET at the 9 tying points (refs [1], [2]), each linear in r, s:
!
!    e_rr = a1 + b1 r + c1 s          through e_rr(P1), e_rr(P2), e_rr(P3)
!    e_ss = a2 + b2 r + c2 s          through e_ss(P4), e_ss(P5), e_ss(P6)
!    e_qq = a3 + b3 r + c3 (1-r-s)    through e_qq(P7), e_qq(P8), e_qq(P9),   e_qq = (e_rr + e_ss)/2 - e_rs (normal strain along 2-3)
!    e_rs = (e_rr + e_ss)/2 - e_qq
!
! ET rows (and BCOV rows set here): 1 rr, 2 ss, 4 rs. NC columns.

      USE PENTIUM_II_KIND, ONLY       :  LONG, DOUBLE
      USE CONSTANTS_1, ONLY           :  ONE, TWO, THREE, HALF, THIRD

      IMPLICIT NONE

      INTEGER(LONG), INTENT(IN)       :: NC
      REAL(DOUBLE), INTENT(IN)        :: R, S
      REAL(DOUBLE), INTENT(IN)        :: ET(6,NC,10)
      REAL(DOUBLE), INTENT(INOUT)     :: BCOV(6,NC)

      REAL(DOUBLE)                    :: SQ3, PR(10), PS(10)
      REAL(DOUBLE)                    :: M(NC), L(NC), A(NC), B(NC), C(NC), Q7(NC), Q8(NC), Q9(NC)
      REAL(DOUBLE)                    :: ERR(NC), ESS(NC), EQQ(NC)

      SQ3 = DSQRT(THREE)
      CALL MITC6_TYING_POINTS ( PR, PS )

      M = HALF*(ET(1,:,1) + ET(1,:,2))
      L = HALF*SQ3*(ET(1,:,2) - ET(1,:,1))
      A = M - L
      B = TWO*L
      C = (ET(1,:,3) - A - B*PR(3))/PS(3)
      ERR = A + B*R + C*S

      M = HALF*(ET(2,:,4) + ET(2,:,5))
      L = HALF*SQ3*(ET(2,:,5) - ET(2,:,4))
      A = M - L
      C = TWO*L
      B = (ET(2,:,6) - A - C*PS(6))/PR(6)
      ESS = A + B*R + C*S

      Q7 = HALF*(ET(1,:,7) + ET(2,:,7)) - ET(4,:,7)
      Q8 = HALF*(ET(1,:,8) + ET(2,:,8)) - ET(4,:,8)
      Q9 = HALF*(ET(1,:,9) + ET(2,:,9)) - ET(4,:,9)
      M = HALF*(Q7 + Q8)
      L = HALF*SQ3*(Q8 - Q7)
      A = M + L
      B = -TWO*L
      C = (Q9 - A - B*PR(9))/(ONE - PR(9) - PS(9))
      EQQ = A + B*R + C*(ONE - R - S)

      BCOV(1,:) = ERR
      BCOV(2,:) = ESS
      BCOV(4,:) = HALF*(ERR + ESS) - EQQ

      END SUBROUTINE MITC6_INPLANE_AS

! ##################################################################################################################################

      SUBROUTINE MITC6_SHEAR_AS ( R, S, NC, ET, BCOV )

! Transverse shear assumed covariant strains at (R,S), ref [1] (the MITC6 field of ref [2]):
!
!    e_rt = a1 + b1 r + c1 s + s (d r + e s)
!    e_st = a2 + b2 r + c2 s - r (d r + e s)
!
! 8 coefficients from 8 conditions: e_rt at P1, P2 (edge 1-2, where e_rt is the tangential component and the quadratic terms vanish)
! gives a1, b1; e_st at P4, P5 (edge 3-1) gives a2, c2; the tangential component (e_st - e_rt) at P7, P8 (edge 2-3) and both
! components at the centroid C = P10 give c1, b2, d, e:
!
!    on r + s = 1:  e_st - e_rt = (a2 - a1 + c2 - c1 - e) + (b2 - b1 - c2 + c1 - d + e) r  =  alpha + beta r
!    at C:          e_rt(C) = a1 + (b1 + c1)/3 + (d + e)/9,     e_st(C) = a2 + (b2 + c2)/3 - (d + e)/9
!
! With PARAM TRIA6TYP = MITC6B the quadratic terms and the centroid tying are dropped (d = e = 0, 6 edge conditions for a linear
! field, as in the FEMaster MITC6 shell). That field is softer: thin plates and plate modes converge from the flexible side and
! curved shells overshoot the converged answers slightly, but it is less sensitive to very coarse meshes on thin curved shells.
!
! ET rows (and BCOV rows set here): 5 st, 6 rt. NC columns.

      USE PENTIUM_II_KIND, ONLY       :  LONG, DOUBLE
      USE CONSTANTS_1, ONLY           :  ZERO, TWO, THREE, HALF
      USE PARAMS, ONLY                :  TRIA6TYP

      IMPLICIT NONE

      INTEGER(LONG), INTENT(IN)       :: NC
      REAL(DOUBLE), INTENT(IN)        :: R, S
      REAL(DOUBLE), INTENT(IN)        :: ET(6,NC,10)
      REAL(DOUBLE), INTENT(INOUT)     :: BCOV(6,NC)

      REAL(DOUBLE)                    :: SQ3
      REAL(DOUBLE)                    :: M(NC), L(NC), A1(NC), B1(NC), C1(NC), A2(NC), B2(NC), C2(NC), D(NC), E(NC)
      REAL(DOUBLE)                    :: D7(NC), D8(NC), ALPHA(NC), BETA(NC), C1S(NC), B2S(NC), R1S(NC), R2S(NC), K(NC)

      SQ3 = DSQRT(THREE)

      M  = HALF*(ET(6,:,1) + ET(6,:,2))                    ! e_rt on edge 1-2
      L  = HALF*SQ3*(ET(6,:,2) - ET(6,:,1))
      A1 = M - L
      B1 = TWO*L

      M  = HALF*(ET(5,:,4) + ET(5,:,5))                    ! e_st on edge 3-1
      L  = HALF*SQ3*(ET(5,:,5) - ET(5,:,4))
      A2 = M - L
      C2 = TWO*L

      D7 = ET(5,:,7) - ET(6,:,7)                           ! e_st - e_rt on edge 2-3 (P7 at r = r2, P8 at r = r1)
      D8 = ET(5,:,8) - ET(6,:,8)
      M  = HALF*(D7 + D8)
      L  = HALF*SQ3*(D8 - D7)
      ALPHA = M + L
      BETA  = -TWO*L

      C1S = THREE*(ET(6,:,10) - A1) - B1                   ! c1 + (d+e)/3
      B2S = THREE*(ET(5,:,10) - A2) - C2                   ! b2 - (d+e)/3
      R1S = A2 - A1 + C2 - ALPHA - C1S                     ! e - (d+e)/3
      R2S = BETA - B2S + B1 + C2 - C1S                     ! e - d
      K   = THREE*(TWO*R1S - R2S)                          ! d + e
      E   = THREE*R1S - R2S
      D   = K - E
      C1  = C1S - K/THREE
      B2  = B2S + K/THREE

      IF (TRIA6TYP == 'MITC6B') THEN                       ! Linear field: no quadratic terms, no centroid tying
         C1 = (A2 + C2 - A1) - ALPHA
         B2 = BETA + B1 + C2 - C1
         D  = ZERO
         E  = ZERO
      ENDIF
      BCOV(6,:) = A1 + B1*R + C1*S + S*(D*R + E*S)         ! e_rt
      BCOV(5,:) = A2 + B2*R + C2*S - R*(D*R + E*S)         ! e_st

      END SUBROUTINE MITC6_SHEAR_AS


! ##################################################################################################################################

      SUBROUTINE MITC6_TRANSFORM ( R, S, T, NC, BCOV, B )

! Covariant (tensor) strain components BCOV (rows rr, ss, tt, rs, st, rt) at (R,S,T) to the local Cartesian system at (R,S):
!    eps_kl = e_ij (g^i . e_k) (g^j . e_l)
! B rows xx, yy, zz, xy, yz, zx with engineering shear strains. NC columns.
!
! (Ref [1] also proposes referring the tying point strains to the constant covariant basis of the centroid for curved elements.
! That was tried and made the coarse-mesh results of the curved shell benchmarks markedly worse, so the strains are interpolated in
! the covariant basis of each point, as in the original MITC6 and in the MITC3+/MITC4+ elements.)

      USE PENTIUM_II_KIND, ONLY       :  LONG, DOUBLE
      USE CONSTANTS_1, ONLY           :  ZERO, TWO

      IMPLICIT NONE

      INTEGER(LONG), INTENT(IN)       :: NC
      REAL(DOUBLE), INTENT(IN)        :: R, S, T
      REAL(DOUBLE), INTENT(IN)        :: BCOV(6,NC)
      REAL(DOUBLE), INTENT(OUT)       :: B(6,NC)

      REAL(DOUBLE)                    :: G(3,3), GCON(3,3), EL(3,3), GL(3,3)
      INTEGER(LONG)                   :: ROW, K, LL, I, J
      INTEGER(LONG), PARAMETER        :: INDEX1(6) = (/ 1, 2, 3, 1, 2, 1 /)
      INTEGER(LONG), PARAMETER        :: INDEX2(6) = (/ 1, 2, 3, 2, 3, 3 /)
      INTEGER(LONG), PARAMETER        :: ROWS(3,3) = RESHAPE( (/ 1, 4, 6, 4, 2, 5, 6, 5, 3 /), (/3,3/) )

      CALL MITC6_COVARIANT_BASIS ( R, S, T, G )
      CALL MITC_CONTRAVARIANT_BASIS ( G, GCON )
      CALL MITC6_LOCAL_BASIS ( R, S, EL )
      GL = MATMUL( TRANSPOSE(EL), GCON )                   ! GL(k,i) = e_k . g^i

      B(:,:) = ZERO
      DO ROW=1,6
         K  = INDEX1(ROW)
         LL = INDEX2(ROW)
         DO I=1,3
            DO J=1,3
               B(ROW,:) = B(ROW,:) + GL(K,I)*GL(LL,J)*BCOV(ROWS(I,J),:)
            ENDDO
         ENDDO
      ENDDO

      B(4:6,:) = TWO*B(4:6,:)                              ! Engineering shear strains

      END SUBROUTINE MITC6_TRANSFORM

! ##################################################################################################################################

      SUBROUTINE MITC6_BMBS ( R, S, BM, BB, BS )

! Mid-surface membrane (BM: xx, yy, xy), curvature (BB: kxx, kyy, kxy) and transverse shear (BS: zx, yz) strain-displacement
! operators in the local system at (R,S), extracted from the 3-D strain-displacement matrix as in MITC3_BMBS: membrane part at
! T = 0, curvature as (top - bottom)/thickness of the bending part, shear at T = 0.

      USE PENTIUM_II_KIND, ONLY       :  DOUBLE
      USE MODEL_STUF, ONLY            :  EPROP
      USE CONSTANTS_1, ONLY           :  ZERO, ONE

      IMPLICIT NONE

      REAL(DOUBLE), INTENT(IN)        :: R, S
      REAL(DOUBLE), INTENT(OUT)       :: BM(3,NDOF)
      REAL(DOUBLE), INTENT(OUT)       :: BB(3,NDOF)
      REAL(DOUBLE), INTENT(OUT)       :: BS(2,NDOF)

      REAL(DOUBLE)                    :: BMEM(6,NDOF), BTOP(6,NDOF), BBOT(6,NDOF), BSHR(6,NDOF)

! **********************************************************************************************************************************

      CALL MITC6_B ( R, S, ZERO, .TRUE., .FALSE., .FALSE., BMEM )
      BM(1,:) = BMEM(1,:)
      BM(2,:) = BMEM(2,:)
      BM(3,:) = BMEM(4,:)

      CALL MITC6_B ( R, S, -ONE, .FALSE., .TRUE., .FALSE., BBOT )
      CALL MITC6_B ( R, S, +ONE, .FALSE., .TRUE., .FALSE., BTOP )
      BB(1,:) = (BTOP(1,:) - BBOT(1,:)) / EPROP(1)
      BB(2,:) = (BTOP(2,:) - BBOT(2,:)) / EPROP(1)
      BB(3,:) = (BTOP(4,:) - BBOT(4,:)) / EPROP(1)

      CALL MITC6_B ( R, S, ZERO, .FALSE., .FALSE., .TRUE., BSHR )
      BS(1,:) = BSHR(6,:)                                  ! zx
      BS(2,:) = BSHR(5,:)                                  ! yz

      RETURN

      END SUBROUTINE MITC6_BMBS

! ##################################################################################################################################

      SUBROUTINE MITC6_THERM_STRAIN ( R, S, EPSM, KAP, GAM, EPS_EQ, ALPHA )

! Free thermal strains per unit temperature at mid-surface point (R,S), in the local system and in the same rows and sign convention
! as the operators of MITC6_BMBS:
!
!    EPSM(3)   membrane (xx, yy, xy)       KAP(3) curvature (kxx, kyy, kxy)       GAM(2) transverse shear (zx, yz)
!    EPS_EQ(3) the supplied material or ply CTE in local coordinates
!
! A free, uniformly heated shell of isotropic material expands homothetically (u = alpha*dT*x, no rotation). On a curved element
! the covariant strains of that motion are alpha*dT times the metric, which the linear assumed strain fields of the element do not
! reproduce exactly, so a constant thermal strain alpha*dT in the thermal loads and in stress recovery would leave a spurious stress
! in a freely expanding curved CTRIA6. Instead, the free thermal strain tensor E (EPS_EQ in the local system at each tying point,
! embedded in 3-D) gives covariant thermal strains at the tying points from the same products as the element kinematics:
!
!    membrane  e_ij = g_i . E . g_j                                   (g_i mid-surface tangents)
!    bending   b_ij = 1/2 ( d_i . E . g_j + d_j . E . g_i )            (d_i = g_i(T=+1) - g_i(T=0), the director part)
!    shear     e_it = 1/2 g_t . E . g_i
!
! and these are interpolated and transformed exactly like the strain-displacement operators (MITC6_INPLANE_AS, MITC6_SHEAR_AS,
! MITC6_TRANSFORM; curvature as (top - bottom)/thickness). For isotropic E = alpha*(I - n n') they equal the assumed strains of the
! homothety, so free thermal expansion is exactly stress free. For a flat element with directors normal to it EPSM = EPS_EQ and KAP,
! GAM are zero.

      USE PENTIUM_II_KIND, ONLY       :  LONG, DOUBLE
      USE MODEL_STUF, ONLY            :  EPROP
      USE CONSTANTS_1, ONLY           :  ZERO, HALF, ONE

      IMPLICIT NONE

      REAL(DOUBLE), INTENT(IN)        :: R, S
      REAL(DOUBLE), INTENT(OUT)       :: EPSM(3), KAP(3), GAM(2), EPS_EQ(3)
      REAL(DOUBLE), INTENT(IN)        :: ALPHA(3)

      INTEGER(LONG)                   :: IP, I, J
      REAL(DOUBLE)                    :: ET2(2,2), E3(3,3), EL(3,3), G0(3,3), G1(3,3), GD(3,2)
      REAL(DOUBLE)                    :: PR(10), PS(10)
      REAL(DOUBLE)                    :: ETM(6,1,10), ETB(6,1,10), ETS(6,1,10), ETBT(6,1,10), ETBB(6,1,10)
      REAL(DOUBLE)                    :: BCOV(6,1), BTOP(6,1), BBOT(6,1), BM(6,1)

! **********************************************************************************************************************************

      EPSM(:) = ZERO  ;  KAP(:) = ZERO  ;  GAM(:) = ZERO  ;  EPS_EQ(:) = ZERO

      EPS_EQ = ALPHA
      IF (ALL(EPS_EQ == ZERO)) RETURN

      ET2(1,1) = EPS_EQ(1)       ;  ET2(1,2) = HALF*EPS_EQ(3)
      ET2(2,1) = HALF*EPS_EQ(3)  ;  ET2(2,2) = EPS_EQ(2)

      CALL MITC6_TYING_POINTS ( PR, PS )

      ETM(:,:,:) = ZERO  ;  ETB(:,:,:) = ZERO  ;  ETS(:,:,:) = ZERO

      DO IP=1,10
         CALL MITC6_LOCAL_BASIS ( PR(IP), PS(IP), EL )
         E3 = MATMUL( EL(:,1:2), MATMUL( ET2, TRANSPOSE(EL(:,1:2)) ) )
         CALL MITC6_COVARIANT_BASIS ( PR(IP), PS(IP), ZERO, G0 )
         CALL MITC6_COVARIANT_BASIS ( PR(IP), PS(IP), ONE , G1 )
         GD(:,1:2) = G1(:,1:2) - G0(:,1:2)
         DO I=1,2
            DO J=1,2
               IF ((I == 2) .AND. (J == 1)) CYCLE
               IF (I == J) THEN
                  ETM(I,1,IP) = DOT_PRODUCT( G0(:,I), MATMUL( E3, G0(:,J) ) )
                  ETB(I,1,IP) = DOT_PRODUCT( GD(:,I), MATMUL( E3, G0(:,J) ) )
               ELSE
                  ETM(4,1,IP) = DOT_PRODUCT( G0(:,1), MATMUL( E3, G0(:,2) ) )
                  ETB(4,1,IP) = HALF*( DOT_PRODUCT( GD(:,1), MATMUL( E3, G0(:,2) ) )                                               &
                                     + DOT_PRODUCT( GD(:,2), MATMUL( E3, G0(:,1) ) ) )
               ENDIF
            ENDDO
         ENDDO
         ETS(6,1,IP) = HALF*DOT_PRODUCT( G0(:,3), MATMUL( E3, G0(:,1) ) )
         ETS(5,1,IP) = HALF*DOT_PRODUCT( G0(:,3), MATMUL( E3, G0(:,2) ) )
      ENDDO

      ETBT =  ETB                                          ! Bending covariant thermal strains at T = +1 and T = -1
      ETBB = -ETB

      BCOV(:,:) = ZERO                                     ! Membrane
      CALL MITC6_INPLANE_AS ( R, S, 1, ETM, BCOV )
      CALL MITC6_TRANSFORM ( R, S, ZERO, 1, BCOV, BM )
      EPSM(1) = BM(1,1)
      EPSM(2) = BM(2,1)
      EPSM(3) = BM(4,1)

      BCOV(:,:) = ZERO                                     ! Curvature: bending covariant strains are +b at T=+1, -b at T=-1
      CALL MITC6_INPLANE_AS ( R, S, 1, ETBT, BCOV )
      CALL MITC6_TRANSFORM ( R, S, +ONE, 1, BCOV, BTOP )
      BCOV(:,:) = ZERO
      CALL MITC6_INPLANE_AS ( R, S, 1, ETBB, BCOV )
      CALL MITC6_TRANSFORM ( R, S, -ONE, 1, BCOV, BBOT )
      KAP(1) = (BTOP(1,1) - BBOT(1,1)) / EPROP(1)
      KAP(2) = (BTOP(2,1) - BBOT(2,1)) / EPROP(1)
      KAP(3) = (BTOP(4,1) - BBOT(4,1)) / EPROP(1)

      BCOV(:,:) = ZERO                                     ! Transverse shear
      CALL MITC6_SHEAR_AS ( R, S, 1, ETS, BCOV )
      CALL MITC6_TRANSFORM ( R, S, ZERO, 1, BCOV, BM )
      GAM(1) = BM(6,1)
      GAM(2) = BM(5,1)

      RETURN

      END SUBROUTINE MITC6_THERM_STRAIN

! ##################################################################################################################################

      SUBROUTINE MITC6_K6ROT

! Adds the PARAM K6ROT drilling penalty stiffness to KE (element coordinates) for the CTRIA6, in the same form as for the CTRIA3 and
! CQUAD4 (Hughes and Brezzi, Comput. Methods Appl. Mech. Engrg. 72 (1989) 105-121, penalty on (OMEGA - THETA)), evaluated at the
! grid points:
!
!    sum over the 6 grids i of   1.E-6 * K6ROT * SHELL_A(3,3) * AREA * (OMEGA_i - THETA_i)**2
!
!    OMEGA_i = (1/2) ( e2 . du/dx - e1 . du/dy )  at grid i, from the quadratic displacement field (local x, y at the grid)
!    THETA_i = rotation of grid i about the mid-surface normal e3 at the grid
!    W       = element area (provisional weight per grid, to be calibrated against Simcenter/MSC results)
!
! OMEGA_i equals THETA_i for any rigid body motion (also for a curved element: for u = w x (x - x0), e2 . (w x e1) = w . e3), so the
! penalty does not resist rigid body motion, and it is exact for constant strain states.

      USE PENTIUM_II_KIND, ONLY       :  LONG, DOUBLE
      USE MODEL_STUF, ONLY            :  INTL_MID, SHELL_A, KE
      USE PARAMS, ONLY                :  K6ROT
      USE CONSTANTS_1, ONLY           :  ZERO, HALF
      USE MITC_STUF, ONLY             :  GP_RS

      IMPLICIT NONE

      INTEGER(LONG)                   :: I, J, N, K
      REAL(DOUBLE)                    :: PEN, AREA, DETJ
      REAL(DOUBLE)                    :: BR(NDOF)          ! (OMEGA_i - THETA_i) = BR * element displacements
      REAL(DOUBLE)                    :: DPSHX(2,NG), EL(3,3)
      REAL(DOUBLE)                    :: R(NIP), S(NIP), W(NIP)

! **********************************************************************************************************************************

      IF (INTL_MID(2) <= 0)  RETURN                        ! No K6ROT for shells that only use MID1 (as for TRIA3, QUAD4)
      IF (K6ROT <= ZERO)     RETURN

      CALL MITC6_QUADRATURE ( R, S, W )
      AREA = ZERO
      DO I=1,NIP
         CALL MITC6_LOCAL_SHAPE_DERIVS ( R(I), S(I), DPSHX, DETJ )
         AREA = AREA + DETJ*W(I)
      ENDDO

      PEN = 1.0D-6*K6ROT*SHELL_A(3,3)*AREA

      DO N=1,NG
         CALL MITC6_LOCAL_SHAPE_DERIVS ( GP_RS(1,N), GP_RS(2,N), DPSHX, DETJ )
         CALL MITC6_LOCAL_BASIS ( GP_RS(1,N), GP_RS(2,N), EL )
         BR(:) = ZERO
         DO K=1,NG
            J = 6*(K-1)
            BR(J+1:J+3) = HALF*( DPSHX(1,K)*EL(:,2) - DPSHX(2,K)*EL(:,1) )
         ENDDO
         J = 6*(N-1)
         BR(J+4:J+6) = BR(J+4:J+6) - EL(:,3)
         DO I=1,NDOF
            DO J=1,NDOF
               KE(I,J) = KE(I,J) + PEN*BR(I)*BR(J)
            ENDDO
         ENDDO
      ENDDO

      RETURN

      END SUBROUTINE MITC6_K6ROT

! ##################################################################################################################################

      SUBROUTINE MITC6_OFFSET_NORMALS

! ZOFFS for the CTRIA6 is the offset from the surface of the grid points to the element reference surface, along the surface normal.
! Subr ELMDAT1 puts ZOFFS in OFFDIS(i,3) (along element z, which is the surface normal only for a flat element). Here OFFDIS(i,:) is
! reset to ZOFFS times the unit mid-surface normal at grid i (element coordinates), from the quadratic geometry. Subr ELMOFF and the
! result recovery routines then apply the rigid offset at each grid in that direction. Called by EMG right after ELMGM1.

      USE PENTIUM_II_KIND, ONLY       :  LONG, DOUBLE
      USE MODEL_STUF, ONLY            :  OFFDIS, OFFSET
      USE CONSTANTS_1, ONLY           :  ZERO, ONE, HALF

      IMPLICIT NONE

      INTEGER(LONG)                   :: GP
      REAL(DOUBLE), PARAMETER         :: RN(NG) = (/ 0.0D0, 1.0D0, 0.0D0, 0.5D0, 0.5D0, 0.0D0 /)
      REAL(DOUBLE), PARAMETER         :: SN(NG) = (/ 0.0D0, 0.0D0, 1.0D0, 0.0D0, 0.5D0, 0.5D0 /)
      REAL(DOUBLE)                    :: GMID(3,2), NORMAL(3), ZOFF, MAG

      CALL MITC6_SET_NODES ( .FALSE. )                ! Normals of the grid surface

      DO GP=1,NG
         IF (OFFSET(GP) /= 'Y') CYCLE
         ZOFF = OFFDIS(GP,3)
         CALL MITC6_MIDSURFACE_TANGENTS ( RN(GP), SN(GP), GMID )
         NORMAL = CROSS3( GMID(:,1), GMID(:,2) )
         MAG    = DSQRT(DOT_PRODUCT(NORMAL, NORMAL))
         IF (MAG <= ZERO) CYCLE
         OFFDIS(GP,1:3) = ZOFF*NORMAL(1:3)/MAG
      ENDDO

      END SUBROUTINE MITC6_OFFSET_NORMALS

   END MODULE MITC6_MOD
