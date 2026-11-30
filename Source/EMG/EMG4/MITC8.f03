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


   MODULE MITC8_MOD

! CQUAD8 8-node quadrilateral shell element: MITC8 (classical Dvorkin-Bathe assumed strain fields) on generalized mid-surface strains.
!
! Reference [1]:
!  "A formulation of general shell elements - the use of mixed interpolation of tensorial components", E.N. Dvorkin, K.J. Bathe,
!   Int. J. Numer. Meth. Engng. 22 (1986) 697-722.
! Reference [2]:
!  "A continuum mechanics based four-node shell element for general nonlinear analysis", E.N. Dvorkin, K.J. Bathe, Engineering
!   Computations 1 (1984) 77-88 (MITC4).
! Reference [3]:
!  FEMaster (github.com/Luecx/FEMaster) MITC8 shell (frt_shell_s8): the same classical fields applied to the generalized membrane
!  strains, curvatures and transverse shear strains of a shell on the curved reference surface, interpolated as physical tensors.
!
! The element is the continuum-based (degenerated) shell on the 8-node serendipity quadrilateral:
!    x(r,s,t) = sum_i h_i x_i + (t/2) sum_i h_i a_i V_n^i
!    u(r,s,t) = sum_i h_i u_i + (t/2) sum_i h_i a_i (theta_i x V_n^i)          i = 1,8
! The mid-surface covariant membrane strains, curvatures (bending part of the covariant strain, (top - bottom)/thickness) and
! transverse shear strains are evaluated at 20 tying points (subr MITC8_TYING_POINTS) and replaced by the assumed fields:
!    in-layer (membrane and curvature): 8 physical strain tensors on the reduced square [-a,a]x[-a,a], a = 1/sqrt3, interpolated with
!               the serendipity functions of r/a, s/a. The 4 corner tensors are the compatible ones; at the 4 mid-side points the
!               edge-normal component (e_ss on the s = -a, +a lines, e_rr on the r = -a, +a lines) is the compatible one and the
!               other components are the average of the 2 adjacent corner tensors, in an orthogonalized basis of the point (ref [1]).
!    shear:     e_rt from 4 points (r = -a, +a; s = -1, +1) plus an internal term whose coefficient is the mean of e_rt at (+-a, 0),
!               5 interpolation functions; e_st the same with r and s interchanged (ref [1]).
! Material integration is done as in the MITC3+, MITC4+ and MITC6: the mid-surface operators are combined with the laminate
! matrices SHELL_A, SHELL_B, SHELL_D, SHELL_T from subr SHELL_ABD_MATRICES. PCOMP thermal loads use ply-wise thermal moments;
! offsets are applied by subr ELMOFF along the surface normal at each grid.
!
! Coordinate systems:
!  Element:   subr ELMGM2 (MSC/NX CQUAD4 definition, mean plane of the corners). XEL and the 48 element DOF are in this system.
!  Local:     at each mid-surface point e3 = unit (g_r x g_s); e1 = the material reference direction, either
!               (THETA)  the tangent of the line of constant eta (g_r) at the point, the material axes being THETA from it (THETAM
!                        is applied to the material matrices by EMG). This convention has not been verified against MSC.
!               (MCID)   the x axis of coordinate system MCID projected on the tangent plane at the point.
!             Strains, laminate matrices and stress recovery are in this system.
!  Output:    Nastran CQUAD8 element system at each output point (x_l, y_l from the double bisection of the r, s lines). Stresses,
!             strains and forces are rotated to it in LK9 with SHELL_STR_ANGLE (angle from local e1 to x_l at each output point).
!  Isoparametric: r, s in [-1,1] (corners 1-4 at (-1,-1), (1,-1), (1,1), (-1,1), mid-sides 5-8 on sides 1-2, 2-3, 3-4, 4-1).
! Stress recovery points (BE1, BE2, BE3, THERM_KAPPA third index): 1 = centroid, 2-5 = corner grids 1-4.

   USE MITC_KERNELS, ONLY :  MITC_CONTRAVARIANT_BASIS

   IMPLICIT NONE

   PRIVATE

   PUBLIC :: MITC8, MITC8_K6ROT, MITC8_STRESS_POINT_RS, MITC8_OFFSET_NORMALS

   INTEGER, PARAMETER, PRIVATE     :: NG   = 8               ! Number of grids
   INTEGER, PARAMETER, PRIVATE     :: NDOF = 48              ! 6 DOF per grid
   INTEGER, PARAMETER, PRIVATE     :: NIP  = 9               ! Number of in-plane integration points (3 x 3 Gauss)
   INTEGER, PARAMETER, PRIVATE     :: NSTR = 5               ! Number of stress recovery points
   INTEGER, PARAMETER, PRIVATE     :: NTP  = 20              ! Number of tying points

                                                           ! Element node coordinates (element system) used for the geometry: the
                                                           ! grid points moved by their offsets (OFFDIS), so that the element is
                                                           ! built on its own reference surface, which subr ELMOFF connects rigidly
                                                           ! to the grids. Set by MITC8_SET_NODES.
   REAL(KIND(1.0D0)), PRIVATE      :: XG(8,3)

                                                           ! Compatible strains at the tying points (depend only on the element
                                                           ! geometry): set once per element by subr MITC8_TYING_STRAINS
   REAL(KIND(1.0D0)), PRIVATE      :: TY_EVM(3,NDOF,8)     ! Membrane (e_rr, e_ss, 2 e_rs) at in-layer points 1-8
   REAL(KIND(1.0D0)), PRIVATE      :: TY_EVB(3,NDOF,8)     ! Curvature (same rows) at in-layer points 1-8
   REAL(KIND(1.0D0)), PRIVATE      :: TY_ESH(NDOF,NTP)     ! e_rt at points 9-14, e_st at points 15-20

   CONTAINS
! ##################################################################################################################################

      SUBROUTINE MITC8 ( OPT, INT_ELEM_ID )

! Calculates MITC8 quadrilateral element matrices:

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
                                         SHELL_T, SHELL_STR_ANGLE, INTL_PID, RPCOMP
      USE CONSTANTS_1, ONLY           :  ZERO, HALF, ONE, QUARTER
      USE MITC_STUF, ONLY             :  THERM_KAPPA, THERM_EPSM, THERM_GAM, THERM_EPSM_B, THERM_EPSM_4, THERM_KAPPA_4
      USE RESULT_COORDINATES, ONLY    :  ELMDIS
      USE ELEMENT_RECOVERY_SUPPORT, ONLY:  ELEM_STRE_STRN_ARRAYS
      USE MASS_DOF_EXPANSION, ONLY    :  EXPAND_MASS_DOFS
      USE COMPOSITE_SHELL_PREPARATION, ONLY:  GET_ELEM_NUM_PLIES, SHELL_ABD_MATRICES, GET_SHELL_PLY_THERMAL_DATA

      IMPLICIT NONE

      CHARACTER(LEN=LEN(BLNK_SUB_NAM)):: SUBR_NAME = 'MITC8'
      CHARACTER(1*BYTE), INTENT(IN)   :: OPT(6)            ! 'Y'/'N' flags for whether to calc certain elem matrices

      INTEGER(LONG), INTENT(IN)       :: INT_ELEM_ID       ! Internal element ID
      INTEGER(LONG)                   :: I,J,K,L           ! DO loop indices
      INTEGER(LONG)                   :: GP                ! Element grid point number
      INTEGER(LONG)                   :: JPLY              ! PLY_NUM in a DO loop
      INTEGER(LONG)                   :: KI, KJ            ! For converting grid point number to element DOF number

      REAL(DOUBLE)                    :: RIP(NIP), SIP(NIP), WIP(NIP)   ! In-plane integration points and weights (sum to 4)
      REAL(DOUBLE)                    :: R, S              ! Isoparametric coordinates of a point
      REAL(DOUBLE)                    :: DETJ              ! Mid-surface area Jacobian |g_r x g_s|
      REAL(DOUBLE)                    :: INTFAC            ! Integration factor DETJ*weight
      REAL(DOUBLE)                    :: PGAUSS            ! Pressure at a point (PLOAD4 corner values interpolated)
      REAL(DOUBLE)                    :: G(3,3)            ! Covariant basis vectors
      REAL(DOUBLE)                    :: AREAV(3)          ! g_r x g_s
      REAL(DOUBLE)                    :: H(NG), DH(2,NG)   ! Shape functions and derivatives
      REAL(DOUBLE)                    :: TGP               ! Temperature at an integration point
      REAL(DOUBLE)                    :: FULL_THICK, PLY_THICK, SAVED_THICK
      REAL(DOUBLE)                    :: H4(4)             ! Bilinear corner functions (PLOAD4 pressure interpolation)

      REAL(DOUBLE)                    :: BMI3(3,NDOF)      ! Mid-surface membrane strain-disp operator
      REAL(DOUBLE)                    :: BBI3(3,NDOF)      ! Mid-surface curvature strain-disp operator
      REAL(DOUBLE)                    :: BSI2(2,NDOF)      ! Mid-surface trans shear strain-disp operator

      REAL(DOUBLE)                    :: PT_TH(NDOF)       ! Thermal load vector per unit temperature change at an integration pt
      REAL(DOUBLE)                    :: UNIT_PTE_G(NDOF)  ! Thermal load vector for unit through-thickness temperature gradient
      REAL(DOUBLE)                    :: KAP_TH(3)         ! Free thermal curvature per unit temperature (curved shells)
      REAL(DOUBLE)                    :: EPSM_TH(3)        ! Free thermal membrane strain per unit temperature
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
      REAL(DOUBLE)                    :: EL(3,3), EO(3,3)  ! Local and output (element) bases at a stress point

! **********************************************************************************************************************************
! Initialize

      PHI_SQ  = ONE                                        ! No shear correction factor for this element (MIN3 only)

      SAVED_THICK = EPROP(1)
      IF ((PCOMP_PROPS == 'Y') .AND. (PLY_NUM > 0)) EPROP(1) = RPCOMP(INTL_PID,6)

      CALL MITC8_INITIALIZE

      CALL MITC8_TYING_STRAINS

      CALL MITC8_QUADRATURE ( RIP, SIP, WIP )

! **********************************************************************************************************************************
! Mass matrix (translational, at the mid-surface, no rotary inertia - same as MITC3+, MITC4+ and MITC6). Consistent; subr
! EXPAND_MASS_DOFS row-sum lumps it for all solutions but eigenvalue analysis.

      IF (OPT(1) == 'Y') THEN

         M_1DOF(:,:) = ZERO

         DO I=1,NIP
            CALL MITC8_SHAPE_FUNCTIONS ( RIP(I), SIP(I), H, DH )
            CALL MITC8_COVARIANT_BASIS ( RIP(I), SIP(I), ZERO, G )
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

            CALL MITC8_BMBS ( R, S, BMI3, BBI3, BSI2 )

            CALL MITC8_COVARIANT_BASIS ( R, S, ZERO, G )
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

            CALL MITC8_BMBS ( R, S, BMI3, BBI3, BSI2 )
            CALL MITC8_SHAPE_FUNCTIONS ( R, S, H, DH )

            CALL MITC8_COVARIANT_BASIS ( R, S, ZERO, G )
            AREAV  = CROSS3( G(:,1), G(:,2) )
            INTFAC = DSQRT(DOT_PRODUCT(AREAV, AREAV))*WIP(I)

            NALP = ZERO  ;  MALP = ZERO  ;  QALP = ZERO
            NGRAD = ZERO ;  MGRAD = ZERO ;  QGRAD = ZERO
            IF (PCOMP_PROPS == 'Y') THEN
               DO JPLY=1,NUM_PLIES
                  CALL MITC8_THERM_STRAIN ( R, S, EPSM_TH, KAP_TH, GAM_TH, EPS_EQ, PLY_ALPHA(:,JPLY) )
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
               CALL MITC8_THERM_STRAIN ( R, S, EPSM_TH, KAP_TH, GAM_TH, EPS_EQ,                                      &
                                         (/ ALPVEC(1,1), ALPVEC(2,1), ALPVEC(4,1) /) )
               CALL MITC8_THERM_STRAIN ( R, S, EPS_B, KAP_B, GAM_AUX, EPS_EQ,                                         &
                                         (/ ALPVEC(1,2), ALPVEC(2,2), ALPVEC(4,2) /) )
               CALL MITC8_THERM_STRAIN ( R, S, EPS_4, KAP_4, GAM_AUX, EPS_EQ,                                         &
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
! Strain recovery matrices at the centroid (stress point 1) and at the corner grids 1-4 (stress points 2-5), in the local system at
! each point, and the angle SHELL_STR_ANGLE from local e1 to the output (element) x axis at each point, about the normal.

      IF ((OPT(3) == 'Y') .OR. (OPT(6) == 'Y')) THEN

         THERM_KAPPA(:,:) = ZERO
         THERM_EPSM(:,:)  = ZERO
         THERM_GAM(:,:)   = ZERO
         THERM_EPSM_B(:,:) = ZERO
         THERM_EPSM_4(:,:) = ZERO
         THERM_KAPPA_4(:,:) = ZERO

         DO K=1,NSTR
            CALL MITC8_STRESS_POINT_RS ( K, R, S )
            CALL MITC8_BMBS ( R, S, BMI3, BBI3, BSI2 )
            BE1(1:3,1:NDOF,K) = BMI3(1:3,1:NDOF)
            BE2(1:3,1:NDOF,K) = BBI3(1:3,1:NDOF)
            BE3(1:2,1:NDOF,K) = BSI2(1:2,1:NDOF)
            CALL MITC8_THERM_STRAIN ( R, S, EPSM_TH, KAP_TH, THERM_GAM(1:2,K), EPS_EQ,                                     &
                                      (/ ALPVEC(1,1), ALPVEC(2,1), ALPVEC(4,1) /) )
            THERM_EPSM(1:3,K) = EPSM_TH - EPS_EQ
            CALL MITC8_THERM_STRAIN ( R, S, EPS_B, THERM_KAPPA(1:3,K), GAM_AUX, EPS_EQ,                                      &
                                      (/ ALPVEC(1,2), ALPVEC(2,2), ALPVEC(4,2) /) )
            THERM_EPSM_B(1:3,K) = EPS_B - EPS_EQ
            CALL MITC8_THERM_STRAIN ( R, S, EPS_4, THERM_KAPPA_4(1:3,K), GAM_AUX, EPS_EQ,                                    &
                                      (/ ALPVEC(1,4), ALPVEC(2,4), ALPVEC(4,4) /) )
            THERM_EPSM_4(1:3,K) = EPS_4 - EPS_EQ
            CALL MITC8_LOCAL_BASIS ( R, S, EL )
            CALL MITC8_OUTPUT_BASIS ( R, S, EO )
            SHELL_STR_ANGLE(K) = ATAN2( DOT_PRODUCT( EL(:,3), CROSS3( EL(:,1), EO(:,1) ) ), DOT_PRODUCT( EL(:,1), EO(:,1) ) )
         ENDDO

      ENDIF

! **********************************************************************************************************************************
! Pressure loads: work equivalent grid forces of the pressure acting along the mid-surface normal (PLOAD4 corner pressures P1-P4
! interpolated bilinearly over the element), plus the in-plane components PRESS(1), PRESS(2) along element x, y.

      IF (OPT(5) == 'Y') THEN

         PPE(1:NDOF,1:NSUB) = ZERO

         CALL MITC8_SET_NODES ( .FALSE. )             ! Pressure acts on the grid surface

         DO I=1,NIP
            R = RIP(I)
            S = SIP(I)

            CALL MITC8_SHAPE_FUNCTIONS ( R, S, H, DH )
            CALL MITC8_COVARIANT_BASIS ( R, S, ZERO, G )
            AREAV = CROSS3( G(:,1), G(:,2) )               ! = unit normal * dA/(dr ds)
            DETJ  = DSQRT(DOT_PRODUCT(AREAV, AREAV))

            H4(1) = QUARTER*(ONE - R)*(ONE - S)
            H4(2) = QUARTER*(ONE + R)*(ONE - S)
            H4(3) = QUARTER*(ONE + R)*(ONE + S)
            H4(4) = QUARTER*(ONE - R)*(ONE + S)

            DO J=1,NSUB
               PGAUSS = H4(1)*PRESS(4,J) + H4(2)*PRESS(5,J) + H4(3)*PRESS(6,J) + H4(4)*PRESS(7,J)
               DO GP=1,NG
                  K = (GP-1)*6
                  PPE(K+1:K+3,J) = PPE(K+1:K+3,J) + AREAV(1:3)*H(GP)*WIP(I)*PGAUSS
                  PPE(K+1,J)     = PPE(K+1,J) + H(GP)*DETJ*WIP(I)*PRESS(1,J)
                  PPE(K+2,J)     = PPE(K+2,J) + H(GP)*DETJ*WIP(I)*PRESS(2,J)
               ENDDO
            ENDDO
         ENDDO


         CALL MITC8_SET_NODES ( .TRUE. )
      ENDIF

! **********************************************************************************************************************************
! Linear differential stiffness matrix. At each integration point the membrane forces are summed over the plies from the ply
! strains e0 + z*k, as in the MITC6, so that N = [A]{e0} + [B]{k} for coupled laminates and thermal strains are
! removed as in stress recovery. Then
!
!    [k_sigma] = int  DPSHX' [ Nx Nxy ; Nxy Ny ] DPSHX dA      (Cook, Malkus, Plesha, 3rd ed, section 14.3)
!
! with DPSHX the derivatives of the 8 shape functions wrt the local x, y. Applied to the 3 translations of each grid.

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
            CALL MITC8_BMBS ( R, S, BMI3, BBI3, BSI2 )
            CALL MITC8_SHAPE_FUNCTIONS ( R, S, H, DH )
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
               CALL MITC8_THERM_STRAIN ( R, S, EPSM_TH, KAP_TH, THERM_GAM(1:2,1), EPS_EQ,                                   &
                                         (/ ALPVEC(1,1), ALPVEC(2,1), ALPVEC(4,1) /) )
               THERM_EPSM(1:3,1) = EPSM_TH - EPS_EQ
               CALL MITC8_THERM_STRAIN ( R, S, EPS_B, THERM_KAPPA(1:3,1), GAM_AUX, EPS_EQ,                                  &
                                         (/ ALPVEC(1,2), ALPVEC(2,2), ALPVEC(4,2) /) )
               THERM_EPSM_B(1:3,1) = EPS_B - EPS_EQ
               CALL MITC8_THERM_STRAIN ( R, S, EPS_4, THERM_KAPPA_4(1:3,1), GAM_AUX, EPS_EQ,                                &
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

            CALL MITC8_LOCAL_SHAPE_DERIVS ( R, S, DPSHX, DETJ )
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

      END SUBROUTINE MITC8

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

      SUBROUTINE MITC8_QUADRATURE ( R, S, W )

! 3 x 3 Gauss rule on the parent square (weights sum to 4), in full double precision.

      USE PENTIUM_II_KIND, ONLY       :  LONG, DOUBLE

      IMPLICIT NONE

      REAL(DOUBLE), INTENT(OUT)       :: R(NIP), S(NIP), W(NIP)
      REAL(DOUBLE)                    :: X(3), WX(3)
      INTEGER(LONG)                   :: I, J, K

      X(1)  = -DSQRT(0.6D0) ;  X(2)  = 0.0D0         ;  X(3)  = DSQRT(0.6D0)
      WX(1) = 5.0D0/9.0D0   ;  WX(2) = 8.0D0/9.0D0   ;  WX(3) = 5.0D0/9.0D0

      K = 0
      DO I=1,3
         DO J=1,3
            K = K + 1
            R(K) = X(I)
            S(K) = X(J)
            W(K) = WX(I)*WX(J)
         ENDDO
      ENDDO

      END SUBROUTINE MITC8_QUADRATURE

! ##################################################################################################################################

      SUBROUTINE MITC8_STRESS_POINT_RS ( K, R, S )

! Isoparametric coordinates of stress recovery point K: 1 = centroid, 2-5 = corner grids 1-4.

      USE PENTIUM_II_KIND, ONLY       :  LONG, DOUBLE
      USE CONSTANTS_1, ONLY           :  ZERO, ONE

      IMPLICIT NONE

      INTEGER(LONG), INTENT(IN)       :: K
      REAL(DOUBLE), INTENT(OUT)       :: R, S

      SELECT CASE (K)
         CASE (1)     ;  R =  ZERO  ;  S =  ZERO
         CASE (2)     ;  R = -ONE   ;  S = -ONE
         CASE (3)     ;  R =  ONE   ;  S = -ONE
         CASE (4)     ;  R =  ONE   ;  S =  ONE
         CASE DEFAULT ;  R = -ONE   ;  S =  ONE
      END SELECT

      END SUBROUTINE MITC8_STRESS_POINT_RS

! ##################################################################################################################################

      SUBROUTINE MITC8_SET_NODES ( WITH_OFFSETS )

! Element geometry nodes XG: the grid coordinates XEL, plus the offset vector OFFDIS of each offset grid if WITH_OFFSETS.

      USE PENTIUM_II_KIND, ONLY       :  LONG
      USE MODEL_STUF, ONLY            :  XEL, OFFDIS, OFFSET

      IMPLICIT NONE

      LOGICAL, INTENT(IN)             :: WITH_OFFSETS
      INTEGER(LONG)                   :: I

      DO I=1,8
         XG(I,1:3) = XEL(I,1:3)
         IF (WITH_OFFSETS .AND. (OFFSET(I) == 'Y')) XG(I,1:3) = XG(I,1:3) + OFFDIS(I,1:3)
      ENDDO

      END SUBROUTINE MITC8_SET_NODES

! ##################################################################################################################################

      SUBROUTINE MITC8_INITIALIZE

! Director vector and thickness at the 8 grids, stored in MITC_STUF (DIRECTOR, DIR_THICKNESS) along with the grid r, s (GP_RS).
!
! The director at a grid is the mid-surface normal there (g_r x g_s of the quadratic geometry at the grid) unless the grid has an
! SNORM, in which case the SNORM is used as for the TRIA3, QUAD4 and TRIA6 and the thickness along the director is scaled so that the
! normal thickness stays EPROP(1).

      USE PENTIUM_II_KIND, ONLY       :  LONG, DOUBLE
      USE IOUNT1, ONLY                :  ERR, F06
      USE SCONTR, ONLY                :  FATAL_ERR
      USE MODEL_STUF, ONLY            :  EPROP, BGRID, GRID_SNORM, TE, EID
      USE CONSTANTS_1, ONLY           :  ZERO, ONE
      USE MITC_STUF, ONLY             :  DIRECTOR, DIR_THICKNESS, GP_RS
      USE FULL_MATRIX_ALGEBRA, ONLY   :  MATMULT_FFF
      USE FILE_LIFECYCLE, ONLY        :  OUTA_HERE

      IMPLICIT NONE

      INTEGER(LONG)                   :: GP                ! Element grid point number

      REAL(DOUBLE)                    :: NORMAL(3)         ! Mid-surface normal at a grid, element coordinates
      REAL(DOUBLE)                    :: SNORM(3)          ! SNORM of a grid in basic coordinates
      REAL(DOUBLE)                    :: THICKNESS_FACTOR
      REAL(DOUBLE)                    :: GMID(3,2)         ! g_r, g_s of the mid-surface
      REAL(DOUBLE), PARAMETER         :: RN(NG) = (/ -1.0D0, 1.0D0, 1.0D0, -1.0D0,  0.0D0, 1.0D0, 0.0D0, -1.0D0 /)
      REAL(DOUBLE), PARAMETER         :: SN(NG) = (/ -1.0D0, -1.0D0, 1.0D0, 1.0D0, -1.0D0, 0.0D0, 1.0D0,  0.0D0 /)

! **********************************************************************************************************************************

      CALL MITC8_SET_NODES ( .TRUE. )

      DO GP=1,NG
         GP_RS(1,GP) = RN(GP)
         GP_RS(2,GP) = SN(GP)
      ENDDO

      DO GP=1,NG

         CALL MITC8_MIDSURFACE_TANGENTS ( GP_RS(1,GP), GP_RS(2,GP), GMID )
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

 1001 FORMAT(' *ERROR      : CQUAD8 ',I8,' HAS A ZERO MID-SURFACE AREA JACOBIAN AT ITS GRID NUMBER ',I2,' (DEGENERATE GEOMETRY)')

      END SUBROUTINE MITC8_INITIALIZE

! ##################################################################################################################################

      SUBROUTINE MITC8_SHAPE_FUNCTIONS ( R, S, H, DH )

! 8-node serendipity shape functions (CQUAD8 grid order: corners 1-4, mid-sides 5 (1-2), 6 (2-3), 7 (3-4), 8 (4-1)) and r, s
! derivatives.

      USE PENTIUM_II_KIND, ONLY       :  LONG, DOUBLE
      USE CONSTANTS_1, ONLY           :  ONE, TWO, HALF, QUARTER

      IMPLICIT NONE

      REAL(DOUBLE), INTENT(IN)        :: R, S
      REAL(DOUBLE), INTENT(OUT)       :: H(NG)
      REAL(DOUBLE), INTENT(OUT)       :: DH(2,NG)

      INTEGER(LONG)                   :: I
      REAL(DOUBLE), PARAMETER         :: RN(4) = (/ -1.0D0, 1.0D0, 1.0D0, -1.0D0 /)
      REAL(DOUBLE), PARAMETER         :: SN(4) = (/ -1.0D0, -1.0D0, 1.0D0, 1.0D0 /)

! **********************************************************************************************************************************

      DO I=1,4                                             ! Corners
         H(I)    = QUARTER*(ONE + RN(I)*R)*(ONE + SN(I)*S)*(RN(I)*R + SN(I)*S - ONE)
         DH(1,I) = QUARTER*RN(I)*(ONE + SN(I)*S)*(TWO*RN(I)*R + SN(I)*S)
         DH(2,I) = QUARTER*SN(I)*(ONE + RN(I)*R)*(RN(I)*R + TWO*SN(I)*S)
      ENDDO
                                                           ! Mid-sides on s = -1, r = 1, s = 1, r = -1
      H(5) = HALF*(ONE - R*R)*(ONE - S)  ;  DH(1,5) = -R*(ONE - S)        ;  DH(2,5) = -HALF*(ONE - R*R)
      H(6) = HALF*(ONE + R)*(ONE - S*S)  ;  DH(1,6) =  HALF*(ONE - S*S)   ;  DH(2,6) = -S*(ONE + R)
      H(7) = HALF*(ONE - R*R)*(ONE + S)  ;  DH(1,7) = -R*(ONE + S)        ;  DH(2,7) =  HALF*(ONE - R*R)
      H(8) = HALF*(ONE - R)*(ONE - S*S)  ;  DH(1,8) = -HALF*(ONE - S*S)   ;  DH(2,8) = -S*(ONE - R)

      RETURN

      END SUBROUTINE MITC8_SHAPE_FUNCTIONS

! ##################################################################################################################################

      SUBROUTINE MITC8_MIDSURFACE_TANGENTS ( R, S, GMID )

! g_r, g_s of the mid-surface (from the grid coordinates only), element coordinates

      USE PENTIUM_II_KIND, ONLY       :  LONG, DOUBLE
      USE MODEL_STUF, ONLY            :  XEL
      USE CONSTANTS_1, ONLY           :  ZERO

      IMPLICIT NONE

      REAL(DOUBLE), INTENT(IN)        :: R, S
      REAL(DOUBLE), INTENT(OUT)       :: GMID(3,2)

      INTEGER(LONG)                   :: I
      REAL(DOUBLE)                    :: H(NG), DH(2,NG)

      CALL MITC8_SHAPE_FUNCTIONS ( R, S, H, DH )

      GMID(:,:) = ZERO
      DO I=1,NG
         GMID(:,1) = GMID(:,1) + DH(1,I)*XG(I,1:3)
         GMID(:,2) = GMID(:,2) + DH(2,I)*XG(I,1:3)
      ENDDO

      END SUBROUTINE MITC8_MIDSURFACE_TANGENTS

! ##################################################################################################################################

      SUBROUTINE MITC8_COVARIANT_BASIS ( R, S, T, G )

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

      CALL MITC8_SHAPE_FUNCTIONS ( R, S, H, DH )

      G(:,:) = ZERO
      DO I=1,NG
         AV = DIR_THICKNESS(I)*DIRECTOR(:,I)
         G(:,1) = G(:,1) + DH(1,I)*XG(I,1:3) + HALF*T*DH(1,I)*AV
         G(:,2) = G(:,2) + DH(2,I)*XG(I,1:3) + HALF*T*DH(2,I)*AV
         G(:,3) = G(:,3) + HALF*H(I)*AV
      ENDDO

      RETURN

      END SUBROUTINE MITC8_COVARIANT_BASIS

! ##################################################################################################################################

      SUBROUTINE MITC8_LOCAL_BASIS ( R, S, EL )

! Local Cartesian basis at mid-surface point (R,S), as columns of EL in element coordinates (see the module header):
!    e3 = unit (g_r x g_s)
!    e1 = (THETA) unit tangent of the line of constant eta, g_r, or
!         (MCID)  the MCID x axis projected on the tangent plane
!    e2 = e3 x e1

      USE PENTIUM_II_KIND, ONLY       :  DOUBLE
      USE IOUNT1, ONLY                :  ERR, F06
      USE SCONTR, ONLY                :  FATAL_ERR
      USE MODEL_STUF, ONLY            :  EID
      USE MITC_STUF, ONLY             :  Q8_MCID_USED, Q8_MCID_X, Q8_MCID_CID
      USE CONSTANTS_1, ONLY           :  ZERO, ONE
      USE FILE_LIFECYCLE, ONLY        :  OUTA_HERE

      IMPLICIT NONE

      REAL(DOUBLE), INTENT(IN)        :: R, S
      REAL(DOUBLE), INTENT(OUT)       :: EL(3,3)

      REAL(DOUBLE)                    :: GMID(3,2), E1(3), E2(3), E3(3), MAG

! **********************************************************************************************************************************

      CALL MITC8_MIDSURFACE_TANGENTS ( R, S, GMID )
      E3  = CROSS3( GMID(:,1), GMID(:,2) )
      E3  = E3/DSQRT(DOT_PRODUCT(E3, E3))

      IF (Q8_MCID_USED) THEN
         E1  = Q8_MCID_X - E3*DOT_PRODUCT(Q8_MCID_X, E3)
         MAG = DSQRT(DOT_PRODUCT(E1, E1))
         IF (MAG <= 1.0D-6) THEN
            WRITE(ERR,1001) Q8_MCID_CID, EID, R, S
            WRITE(F06,1001) Q8_MCID_CID, EID, R, S
            FATAL_ERR = FATAL_ERR + 1
            CALL OUTA_HERE ( 'Y' )
         ENDIF
         E1 = E1/MAG
         EL(:,1) = E1
         EL(:,2) = CROSS3( E3, E1 )
         EL(:,3) = E3
         RETURN
      ENDIF

      E1  = GMID(:,1) - E3*DOT_PRODUCT(GMID(:,1), E3)       ! Unit tangent of the line of constant eta
      E1  = E1/DSQRT(DOT_PRODUCT(E1, E1))
      E2  = CROSS3( E3, E1 )

      EL(:,1) = E1
      EL(:,2) = E2
      EL(:,3) = E3

 1001 FORMAT(' *ERROR: MCID ',I8,' X AXIS CANNOT BE PROJECTED ON CQUAD8 ',I8,' AT (R,S) = (',ES12.4,',',ES12.4,')')

      END SUBROUTINE MITC8_LOCAL_BASIS

! ##################################################################################################################################

      SUBROUTINE MITC8_OUTPUT_BASIS ( R, S, EO )

! Nastran CQUAD8 element (output) coordinate system at point (R,S): e_r, e_s the unit tangents of the r, s lines, A = bisector of
! e_r and e_s, B = unit normal, x_l and y_l at -45 and +45 degrees from A in the tangent plane (MSC/NX definition).

      USE PENTIUM_II_KIND, ONLY       :  DOUBLE
      USE CONSTANTS_1, ONLY           :  TWO

      IMPLICIT NONE

      REAL(DOUBLE), INTENT(IN)        :: R, S
      REAL(DOUBLE), INTENT(OUT)       :: EO(3,3)

      REAL(DOUBLE)                    :: GMID(3,2), ER(3), ES(3), A(3), B(3), C(3), RT2

      CALL MITC8_MIDSURFACE_TANGENTS ( R, S, GMID )
      ER = GMID(:,1)/DSQRT(DOT_PRODUCT(GMID(:,1), GMID(:,1)))
      ES = GMID(:,2)/DSQRT(DOT_PRODUCT(GMID(:,2), GMID(:,2)))
      A  = ER + ES
      A  = A/DSQRT(DOT_PRODUCT(A, A))
      B  = CROSS3( ER, ES )
      B  = B/DSQRT(DOT_PRODUCT(B, B))
      C  = CROSS3( B, A )
      RT2 = DSQRT(TWO)

      EO(:,1) = (A - C)/RT2
      EO(:,2) = (A + C)/RT2
      EO(:,3) = B

      END SUBROUTINE MITC8_OUTPUT_BASIS

! ##################################################################################################################################

      SUBROUTINE MITC8_LOCAL_SHAPE_DERIVS ( R, S, DPSHX, DETJ )

! Derivatives of the 8 shape functions wrt the local x, y at mid-surface point (R,S), and the area Jacobian |g_r x g_s|.

      USE PENTIUM_II_KIND, ONLY       :  DOUBLE

      IMPLICIT NONE

      REAL(DOUBLE), INTENT(IN)        :: R, S
      REAL(DOUBLE), INTENT(OUT)       :: DPSHX(2,NG)
      REAL(DOUBLE), INTENT(OUT)       :: DETJ

      REAL(DOUBLE)                    :: H(NG), DH(2,NG), GMID(3,2), EL(3,3), JAC(2,2), JACI(2,2)

      CALL MITC8_SHAPE_FUNCTIONS ( R, S, H, DH )
      CALL MITC8_MIDSURFACE_TANGENTS ( R, S, GMID )
      CALL MITC8_LOCAL_BASIS ( R, S, EL )

      JAC(1,1) = DOT_PRODUCT(GMID(:,1), EL(:,1))  ;  JAC(1,2) = DOT_PRODUCT(GMID(:,1), EL(:,2))
      JAC(2,1) = DOT_PRODUCT(GMID(:,2), EL(:,1))  ;  JAC(2,2) = DOT_PRODUCT(GMID(:,2), EL(:,2))
      DETJ = JAC(1,1)*JAC(2,2) - JAC(1,2)*JAC(2,1)
      JACI(1,1) =  JAC(2,2)/DETJ
      JACI(1,2) = -JAC(1,2)/DETJ
      JACI(2,1) = -JAC(2,1)/DETJ
      JACI(2,2) =  JAC(1,1)/DETJ
      DPSHX = MATMUL( JACI, DH )

      END SUBROUTINE MITC8_LOCAL_SHAPE_DERIVS

! ##################################################################################################################################

      SUBROUTINE MITC8_DISP_GRAD ( R, S, T, UM, UB )

! Displacement gradient operators:
!    u(r,s,t) = sum_i h_i u_i + (t/2) sum_i h_i a_i (theta_i x V_n^i)
! d u / d xi_J = ( UM(:,:,J) + UB(:,:,J) ) * q,  J = 1 (r), 2 (s), 3 (t), q = the 48 element DOF. UM holds the grid translation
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

      CALL MITC8_SHAPE_FUNCTIONS ( R, S, H, DH )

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

      END SUBROUTINE MITC8_DISP_GRAD

! ##################################################################################################################################

      SUBROUTINE MITC8_COVARIANT_STRAINS ( R, S, T, MEMBRANE, BENDING, E )

! Covariant strain components e_ij = 1/2 ( g_i . u_,j + g_j . u_,i ) at (R,S,T), directly from the interpolations, as rows of a
! strain-displacement matrix. Rows: 1 rr, 2 ss, 3 tt (not used, left 0), 4 rs, 5 st, 6 rt.
! The geometry is split into the mid-surface part (g_r, g_s at T = 0) and the director part, and the displacement into translations
! (u_m) and rotations (u_b), so that the membrane (x_m . u_m) and bending (all other products) parts can be returned separately.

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

      CALL MITC8_COVARIANT_BASIS ( R, S, ZERO, G0 )
      CALL MITC8_COVARIANT_BASIS ( R, S, T   , G  )
      GB(:,1:2) = G(:,1:2) - G0(:,1:2)
      GB(:,3)   = G(:,3)
      G0(:,3)   = ZERO

      CALL MITC8_DISP_GRAD ( R, S, T, UM, UB )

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

      END SUBROUTINE MITC8_COVARIANT_STRAINS

! ##################################################################################################################################

      SUBROUTINE MITC8_TYING_POINTS ( PR, PS )

! The 20 tying points (a = 1/sqrt3), in the order of ref [3]:
!    1-8   in-layer: the grid positions scaled by a: (-a,-a), (a,-a), (a,a), (-a,a), (0,-a), (a,0), (0,a), (-a,0)
!    9-12  e_rt boundary points (a,1), (-a,1), (-a,-1), (a,-1);   13, 14  e_rt internal pair (a,0), (-a,0)
!    15-18 e_st boundary points (1,a), (1,-a), (-1,-a), (-1,a);   19, 20  e_st internal pair (0,a), (0,-a)

      USE PENTIUM_II_KIND, ONLY       :  DOUBLE
      USE CONSTANTS_1, ONLY           :  ZERO, ONE, THREE

      IMPLICIT NONE

      REAL(DOUBLE), INTENT(OUT)       :: PR(NTP), PS(NTP)
      REAL(DOUBLE)                    :: A

      A = ONE/DSQRT(THREE)

      PR = (/ -A, A, A, -A, ZERO, A, ZERO, -A,   A, -A, -A, A, A, -A,   ONE, ONE, -ONE, -ONE, ZERO, ZERO /)
      PS = (/ -A, -A, A, A, -A, ZERO, A, ZERO,   ONE, ONE, -ONE, -ONE, ZERO, ZERO,   A, -A, -A, A, A, -A /)

      END SUBROUTINE MITC8_TYING_POINTS

! ##################################################################################################################################

      SUBROUTINE MITC8_DUAL2 ( B1, B2, D1, D2 )

! Dual (contravariant) vectors of two tangent vectors B1, B2 within their plane: D_i . B_j = delta_ij

      USE PENTIUM_II_KIND, ONLY       :  DOUBLE

      IMPLICIT NONE

      REAL(DOUBLE), INTENT(IN)        :: B1(3), B2(3)
      REAL(DOUBLE), INTENT(OUT)       :: D1(3), D2(3)
      REAL(DOUBLE)                    :: G11, G12, G22, DET

      G11 = DOT_PRODUCT(B1, B1)
      G12 = DOT_PRODUCT(B1, B2)
      G22 = DOT_PRODUCT(B2, B2)
      DET = G11*G22 - G12*G12
      D1  = ( G22*B1 - G12*B2)/DET
      D2  = (-G12*B1 + G11*B2)/DET

      END SUBROUTINE MITC8_DUAL2

! ##################################################################################################################################

      SUBROUTINE MITC8_TO_DIRECTIONS ( D1, D2, U, V, M )

! Matrix M taking the components (e_11, e_22, gamma_12 = 2 e_12) of a surface tensor in a basis whose dual vectors are D1, D2, to the
! components (eps_uu, eps_vv, gamma_uv) along the two directions U, V (ref [3]: e_uu = sum e_ij (U . D_i)(U . D_j), ...).

      USE PENTIUM_II_KIND, ONLY       :  DOUBLE
      USE CONSTANTS_1, ONLY           :  TWO

      IMPLICIT NONE

      REAL(DOUBLE), INTENT(IN)        :: D1(3), D2(3), U(3), V(3)
      REAL(DOUBLE), INTENT(OUT)       :: M(3,3)
      REAL(DOUBLE)                    :: U1, U2, V1, V2

      U1 = DOT_PRODUCT(U, D1)  ;  U2 = DOT_PRODUCT(U, D2)
      V1 = DOT_PRODUCT(V, D1)  ;  V2 = DOT_PRODUCT(V, D2)

      M(1,1) = U1*U1      ;  M(1,2) = U2*U2      ;  M(1,3) = U1*U2
      M(2,1) = V1*V1      ;  M(2,2) = V2*V2      ;  M(2,3) = V1*V2
      M(3,1) = TWO*U1*V1  ;  M(3,2) = TWO*U2*V2  ;  M(3,3) = U1*V2 + U2*V1

      END SUBROUTINE MITC8_TO_DIRECTIONS

! ##################################################################################################################################

      SUBROUTINE MITC8_INLAYER_AS ( R, S, NC, EV, BL )

! Assumed in-layer strains (membrane strain or curvature) at (R,S) in the local system, from the covariant natural components
! EV(1:3,:,k) = (e_rr, e_ss, 2 e_rs) of the compatible field at the in-layer tying points k = 1-8 (ref [1], ref [3]). BL rows: xx, yy,
! xy (engineering). NC columns.

      USE PENTIUM_II_KIND, ONLY       :  LONG, DOUBLE
      USE CONSTANTS_1, ONLY           :  ZERO, ONE, HALF, THREE

      IMPLICIT NONE

      INTEGER(LONG), INTENT(IN)       :: NC
      REAL(DOUBLE), INTENT(IN)        :: R, S
      REAL(DOUBLE), INTENT(IN)        :: EV(3,NC,8)
      REAL(DOUBLE), INTENT(OUT)       :: BL(3,NC)

      INTEGER(LONG)                   :: K, MID, C1, C2
      REAL(DOUBLE)                    :: PR(NTP), PS(NTP), A
      REAL(DOUBLE)                    :: EL(3,3), GM(3,2), DS1(3,8), DS2(3,8)
      REAL(DOUBLE)                    :: B1(3), B2(3), DB1(3), DB2(3), ALPHA
      REAL(DOUBLE)                    :: M(3,3), MC1(3,3), MC2(3,3), MM(3,3), MT(3,3)
      REAL(DOUBLE)                    :: H(NG), DH(2,NG)
      REAL(DOUBLE)                    :: SAMP(3,NC), AVG(3,NC), DIR(3,NC), CMP(3,NC)
      LOGICAL                         :: KEEP_SS

! **********************************************************************************************************************************

      A = ONE/DSQRT(THREE)
      CALL MITC8_TYING_POINTS ( PR, PS )
      CALL MITC8_LOCAL_BASIS ( R, S, EL )

      DO K=1,8                                             ! Surface dual vectors at the in-layer tying points
         CALL MITC8_MIDSURFACE_TANGENTS ( PR(K), PS(K), GM )
         CALL MITC8_DUAL2 ( GM(:,1), GM(:,2), DS1(:,K), DS2(:,K) )
      ENDDO

      CALL MITC8_SHAPE_FUNCTIONS ( R/A, S/A, H, DH )

      BL(:,:) = ZERO

      DO K=1,4                                             ! Corner tensors: compatible
         CALL MITC8_TO_DIRECTIONS ( DS1(:,K), DS2(:,K), EL(:,1), EL(:,2), M )
         BL = BL + H(K)*MATMUL( M, EV(:,:,K) )
      ENDDO

      DO MID=5,8                                           ! Mid-side tensors
         SELECT CASE (MID)
            CASE (5) ; C1 = 1 ; C2 = 2 ; KEEP_SS = .TRUE.
            CASE (6) ; C1 = 2 ; C2 = 3 ; KEEP_SS = .FALSE.
            CASE (7) ; C1 = 4 ; C2 = 3 ; KEEP_SS = .TRUE.
            CASE DEFAULT ; C1 = 1 ; C2 = 4 ; KEEP_SS = .FALSE.
         END SELECT
         CALL MITC8_MIDSURFACE_TANGENTS ( PR(MID), PS(MID), GM )
         IF (KEEP_SS) THEN                                 ! Orthogonalized basis keeping g_s
            ALPHA = DOT_PRODUCT(GM(:,1), GM(:,2))/DOT_PRODUCT(GM(:,2), GM(:,2))
            B1 = GM(:,1) - ALPHA*GM(:,2)
            B2 = GM(:,2)
         ELSE                                              ! Orthogonalized basis keeping g_r
            ALPHA = DOT_PRODUCT(GM(:,1), GM(:,2))/DOT_PRODUCT(GM(:,1), GM(:,1))
            B1 = GM(:,1)
            B2 = GM(:,2) - ALPHA*GM(:,1)
         ENDIF
         CALL MITC8_TO_DIRECTIONS ( DS1(:,C1) , DS2(:,C1) , B1, B2, MC1 )
         CALL MITC8_TO_DIRECTIONS ( DS1(:,C2) , DS2(:,C2) , B1, B2, MC2 )
         CALL MITC8_TO_DIRECTIONS ( DS1(:,MID), DS2(:,MID), B1, B2, MM  )
         AVG = HALF*( MATMUL( MC1, EV(:,:,C1) ) + MATMUL( MC2, EV(:,:,C2) ) )
         DIR = MATMUL( MM, EV(:,:,MID) )
         CMP = AVG
         IF (KEEP_SS) THEN
            CMP(2,:) = DIR(2,:)
         ELSE
            CMP(1,:) = DIR(1,:)
         ENDIF
         CALL MITC8_DUAL2 ( B1, B2, DB1, DB2 )
         CALL MITC8_TO_DIRECTIONS ( DB1, DB2, EL(:,1), EL(:,2), MT )
         SAMP = MATMUL( MT, CMP )
         BL = BL + H(MID)*SAMP
      ENDDO

      END SUBROUTINE MITC8_INLAYER_AS

! ##################################################################################################################################

      SUBROUTINE MITC8_SHEAR_AS ( R, S, NC, ES, BS )

! Assumed transverse shear strains at (R,S) in the local system (ref [1], ref [3]), from the compatible covariant e_rt at tying points
! 9-14 and e_st at points 15-20 (ES(:,k)). Each sample is the physical tensor e_it (g^i g^t + g^t g^i) with the contravariant basis
! of its own point; the internal term uses the basis at the element center and the mean of the internal pair. BS rows: zx, yz
! (engineering). NC columns.

      USE PENTIUM_II_KIND, ONLY       :  LONG, DOUBLE
      USE CONSTANTS_1, ONLY           :  ZERO, ONE, HALF, QUARTER, TWO, THREE

      IMPLICIT NONE

      INTEGER(LONG), INTENT(IN)       :: NC
      REAL(DOUBLE), INTENT(IN)        :: R, S
      REAL(DOUBLE), INTENT(IN)        :: ES(NC,NTP)
      REAL(DOUBLE), INTENT(OUT)       :: BS(2,NC)

      INTEGER(LONG)                   :: K
      INTEGER(LONG), PARAMETER        :: IRT(4) = (/ 9, 10, 11, 12 /)
      INTEGER(LONG), PARAMETER        :: IST(4) = (/ 15, 18, 17, 16 /)
      REAL(DOUBLE)                    :: PR(NTP), PS(NTP), A, RA, SA, H5, HRT(4), HST(4)
      REAL(DOUBLE)                    :: EL(3,3), F(2)

! **********************************************************************************************************************************

      A  = ONE/DSQRT(THREE)
      RA = R/A
      SA = S/A
      CALL MITC8_TYING_POINTS ( PR, PS )
      CALL MITC8_LOCAL_BASIS ( R, S, EL )

      BS(:,:) = ZERO
                                                           ! e_rt field
      H5     = (ONE - RA*RA)*(ONE - S*S)
      HRT(1) = QUARTER*(ONE + RA)*(ONE + S) - QUARTER*H5
      HRT(2) = QUARTER*(ONE - RA)*(ONE + S) - QUARTER*H5
      HRT(3) = QUARTER*(ONE - RA)*(ONE - S) - QUARTER*H5
      HRT(4) = QUARTER*(ONE + RA)*(ONE - S) - QUARTER*H5
      DO K=1,4
         CALL SHEAR_FACTORS ( PR(IRT(K)), PS(IRT(K)), 1, F )
         BS(1,:) = BS(1,:) + HRT(K)*F(1)*ES(:,IRT(K))
         BS(2,:) = BS(2,:) + HRT(K)*F(2)*ES(:,IRT(K))
      ENDDO
      CALL SHEAR_FACTORS ( ZERO, ZERO, 1, F )
      BS(1,:) = BS(1,:) + H5*F(1)*HALF*(ES(:,13) + ES(:,14))
      BS(2,:) = BS(2,:) + H5*F(2)*HALF*(ES(:,13) + ES(:,14))
                                                           ! e_st field
      H5     = (ONE - SA*SA)*(ONE - R*R)
      HST(1) = QUARTER*(ONE + SA)*(ONE + R) - QUARTER*H5
      HST(2) = QUARTER*(ONE + SA)*(ONE - R) - QUARTER*H5
      HST(3) = QUARTER*(ONE - SA)*(ONE - R) - QUARTER*H5
      HST(4) = QUARTER*(ONE - SA)*(ONE + R) - QUARTER*H5
      DO K=1,4
         CALL SHEAR_FACTORS ( PR(IST(K)), PS(IST(K)), 2, F )
         BS(1,:) = BS(1,:) + HST(K)*F(1)*ES(:,IST(K))
         BS(2,:) = BS(2,:) + HST(K)*F(2)*ES(:,IST(K))
      ENDDO
      CALL SHEAR_FACTORS ( ZERO, ZERO, 2, F )
      BS(1,:) = BS(1,:) + H5*F(1)*HALF*(ES(:,19) + ES(:,20))
      BS(2,:) = BS(2,:) + H5*F(2)*HALF*(ES(:,19) + ES(:,20))

      CONTAINS

         SUBROUTINE SHEAR_FACTORS ( RP, SP, IDIR, FAC )
                                                           ! Local engineering (zx, yz) of the unit tensor g^i g^t + g^t g^i
         REAL(DOUBLE), INTENT(IN)     :: RP, SP
         INTEGER(LONG), INTENT(IN)    :: IDIR
         REAL(DOUBLE), INTENT(OUT)    :: FAC(2)
         REAL(DOUBLE)                 :: GP(3,3), GC(3,3)

         CALL MITC8_COVARIANT_BASIS ( RP, SP, ZERO, GP )
         CALL MITC_CONTRAVARIANT_BASIS ( GP, GC )
                                                           ! gamma_xz = 2 e1 . T . e3, gamma_yz = 2 e2 . T . e3
         FAC(1) = TWO*( DOT_PRODUCT(EL(:,1), GC(:,IDIR))*DOT_PRODUCT(GC(:,3), EL(:,3))                                             &
                      + DOT_PRODUCT(EL(:,1), GC(:,3))*DOT_PRODUCT(GC(:,IDIR), EL(:,3)) )
         FAC(2) = TWO*( DOT_PRODUCT(EL(:,2), GC(:,IDIR))*DOT_PRODUCT(GC(:,3), EL(:,3))                                             &
                      + DOT_PRODUCT(EL(:,2), GC(:,3))*DOT_PRODUCT(GC(:,IDIR), EL(:,3)) )

         END SUBROUTINE SHEAR_FACTORS

      END SUBROUTINE MITC8_SHEAR_AS

! ##################################################################################################################################

      SUBROUTINE MITC8_TYING_STRAINS

! Compatible covariant strains at the 20 tying points (subr MITC8_TYING_POINTS): membrane strains (T = 0), curvatures ((bending part
! at T = +1 minus T = -1) / thickness) and transverse shear strains (T = 0), into TY_EVM, TY_EVB, TY_ESH. They depend only on the
! element geometry, so this is done once per element (after MITC8_INITIALIZE) and used by MITC8_BMBS at every point.

      USE PENTIUM_II_KIND, ONLY       :  LONG, DOUBLE
      USE MODEL_STUF, ONLY            :  EPROP
      USE CONSTANTS_1, ONLY           :  ZERO, ONE, TWO

      IMPLICIT NONE

      INTEGER(LONG)                   :: K
      REAL(DOUBLE)                    :: PR(NTP), PS(NTP)
      REAL(DOUBLE)                    :: E0(6,NDOF), EP(6,NDOF), EN(6,NDOF)

      CALL MITC8_TYING_POINTS ( PR, PS )

      DO K=1,8
         CALL MITC8_COVARIANT_STRAINS ( PR(K), PS(K), ZERO, .TRUE., .FALSE., E0 )
         TY_EVM(1,:,K) = E0(1,:)
         TY_EVM(2,:,K) = E0(2,:)
         TY_EVM(3,:,K) = TWO*E0(4,:)
         CALL MITC8_COVARIANT_STRAINS ( PR(K), PS(K), +ONE, .FALSE., .TRUE., EP )
         CALL MITC8_COVARIANT_STRAINS ( PR(K), PS(K), -ONE, .FALSE., .TRUE., EN )
         TY_EVB(1,:,K) = (EP(1,:) - EN(1,:))/EPROP(1)
         TY_EVB(2,:,K) = (EP(2,:) - EN(2,:))/EPROP(1)
         TY_EVB(3,:,K) = TWO*(EP(4,:) - EN(4,:))/EPROP(1)
      ENDDO

      TY_ESH(:,:) = ZERO
      DO K=9,NTP
         CALL MITC8_COVARIANT_STRAINS ( PR(K), PS(K), ZERO, .TRUE., .TRUE., E0 )
         IF (K <= 14) THEN
            TY_ESH(:,K) = E0(6,:)                          ! e_rt
         ELSE
            TY_ESH(:,K) = E0(5,:)                          ! e_st
         ENDIF
      ENDDO

      END SUBROUTINE MITC8_TYING_STRAINS

! ##################################################################################################################################

      SUBROUTINE MITC8_BMBS ( R, S, BM, BB, BS )

! Mid-surface membrane (BM: xx, yy, xy), curvature (BB: kxx, kyy, kxy) and transverse shear (BS: zx, yz) strain-displacement
! operators in the local system at (R,S): the compatible tying point strains of subr MITC8_TYING_STRAINS through the assumed fields
! MITC8_INLAYER_AS and MITC8_SHEAR_AS.

      USE PENTIUM_II_KIND, ONLY       :  DOUBLE

      IMPLICIT NONE

      REAL(DOUBLE), INTENT(IN)        :: R, S
      REAL(DOUBLE), INTENT(OUT)       :: BM(3,NDOF)
      REAL(DOUBLE), INTENT(OUT)       :: BB(3,NDOF)
      REAL(DOUBLE), INTENT(OUT)       :: BS(2,NDOF)

      CALL MITC8_INLAYER_AS ( R, S, NDOF, TY_EVM, BM )
      CALL MITC8_INLAYER_AS ( R, S, NDOF, TY_EVB, BB )
      CALL MITC8_SHEAR_AS   ( R, S, NDOF, TY_ESH, BS )

      RETURN

      END SUBROUTINE MITC8_BMBS

! ##################################################################################################################################

      SUBROUTINE MITC8_THERM_STRAIN ( R, S, EPSM, KAP, GAM, EPS_EQ, ALPHA )

! Free thermal strains per unit temperature at mid-surface point (R,S), in the local system and in the same rows and sign convention
! as the operators of MITC8_BMBS:
!
!    EPSM(3)   membrane (xx, yy, xy)       KAP(3) curvature (kxx, kyy, kxy)       GAM(2) transverse shear (zx, yz)
!    EPS_EQ(3) the supplied material or ply CTE in local coordinates
!
! As for the MITC6 (subr MITC6_THERM_STRAIN): the free thermal strain tensor E (EPS_EQ in the local system at each tying point,
! embedded in 3-D) gives covariant thermal strains at the tying points from the same products as the element kinematics of the
! homothety u = E x (no rotation):
!
!    membrane  e_ij = g_i . E . g_j                     curvature  (d_i . E . g_j + d_j . E . g_i) / thickness
!    shear     e_it = 1/2 g_t . E . g_i                 (g_i mid-surface tangents, d_i = g_i(T=+1) - g_i(T=0))
!
! and these go through the same assumed strain fields. For isotropic E = alpha*(I - n n') they equal the assumed strains of the
! homothety, so free thermal expansion is exactly stress free on curved elements.

      USE PENTIUM_II_KIND, ONLY       :  LONG, DOUBLE
      USE MODEL_STUF, ONLY            :  EPROP
      USE CONSTANTS_1, ONLY           :  ZERO, HALF, ONE, TWO

      IMPLICIT NONE

      REAL(DOUBLE), INTENT(IN)        :: R, S
      REAL(DOUBLE), INTENT(OUT)       :: EPSM(3), KAP(3), GAM(2), EPS_EQ(3)
      REAL(DOUBLE), INTENT(IN)        :: ALPHA(3)

      INTEGER(LONG)                   :: IP
      REAL(DOUBLE)                    :: ET2(2,2), E3(3,3), EL(3,3), G0(3,3), G1(3,3), GD(3,2)
      REAL(DOUBLE)                    :: PR(NTP), PS(NTP)
      REAL(DOUBLE)                    :: EVM(3,1,8), EVB(3,1,8), ESH(1,NTP), BL(3,1), BS(2,1)

! **********************************************************************************************************************************

      EPSM(:) = ZERO  ;  KAP(:) = ZERO  ;  GAM(:) = ZERO  ;  EPS_EQ(:) = ZERO

      EPS_EQ = ALPHA
      IF (ALL(EPS_EQ == ZERO)) RETURN

      ET2(1,1) = EPS_EQ(1)       ;  ET2(1,2) = HALF*EPS_EQ(3)
      ET2(2,1) = HALF*EPS_EQ(3)  ;  ET2(2,2) = EPS_EQ(2)

      CALL MITC8_TYING_POINTS ( PR, PS )

      ESH(:,:) = ZERO

      DO IP=1,NTP
         CALL MITC8_LOCAL_BASIS ( PR(IP), PS(IP), EL )
         E3 = MATMUL( EL(:,1:2), MATMUL( ET2, TRANSPOSE(EL(:,1:2)) ) )
         CALL MITC8_COVARIANT_BASIS ( PR(IP), PS(IP), ZERO, G0 )
         IF (IP <= 8) THEN
            CALL MITC8_COVARIANT_BASIS ( PR(IP), PS(IP), ONE , G1 )
            GD(:,1:2) = G1(:,1:2) - G0(:,1:2)
            EVM(1,1,IP) = DOT_PRODUCT( G0(:,1), MATMUL( E3, G0(:,1) ) )
            EVM(2,1,IP) = DOT_PRODUCT( G0(:,2), MATMUL( E3, G0(:,2) ) )
            EVM(3,1,IP) = TWO*DOT_PRODUCT( G0(:,1), MATMUL( E3, G0(:,2) ) )
            EVB(1,1,IP) = TWO*DOT_PRODUCT( GD(:,1), MATMUL( E3, G0(:,1) ) )/EPROP(1)
            EVB(2,1,IP) = TWO*DOT_PRODUCT( GD(:,2), MATMUL( E3, G0(:,2) ) )/EPROP(1)
            EVB(3,1,IP) = TWO*( DOT_PRODUCT( GD(:,1), MATMUL( E3, G0(:,2) ) )                                                      &
                              + DOT_PRODUCT( GD(:,2), MATMUL( E3, G0(:,1) ) ) )/EPROP(1)
         ELSE IF (IP <= 14) THEN
            ESH(1,IP) = HALF*DOT_PRODUCT( G0(:,3), MATMUL( E3, G0(:,1) ) )
         ELSE
            ESH(1,IP) = HALF*DOT_PRODUCT( G0(:,3), MATMUL( E3, G0(:,2) ) )
         ENDIF
      ENDDO

      CALL MITC8_INLAYER_AS ( R, S, 1, EVM, BL )
      EPSM(1:3) = BL(1:3,1)
      CALL MITC8_INLAYER_AS ( R, S, 1, EVB, BL )
      KAP(1:3)  = BL(1:3,1)
      CALL MITC8_SHEAR_AS ( R, S, 1, ESH, BS )
      GAM(1:2)  = BS(1:2,1)

      RETURN

      END SUBROUTINE MITC8_THERM_STRAIN

! ##################################################################################################################################

      SUBROUTINE MITC8_K6ROT

! Adds the PARAM K6ROT drilling penalty stiffness to KE (element coordinates) for the CQUAD8, in the same form as for the CTRIA6
! (Hughes and Brezzi, Comput. Methods Appl. Mech. Engrg. 72 (1989) 105-121, penalty on (OMEGA - THETA)), evaluated at the grid points:
!
!    sum over the 8 grids i of   1.E-6 * K6ROT * SHELL_A(3,3) * AREA * (OMEGA_i - THETA_i)**2
!
!    OMEGA_i = (1/2) ( e2 . du/dx - e1 . du/dy )  at grid i, from the quadratic displacement field (local x, y at the grid)
!    THETA_i = rotation of grid i about the mid-surface normal e3 at the grid
!    W       = element area (provisional weight per grid, to be calibrated against Simcenter/MSC results)
!
! OMEGA_i equals THETA_i for any rigid body motion, so the penalty does not resist rigid body motion.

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

      CALL MITC8_QUADRATURE ( R, S, W )
      AREA = ZERO
      DO I=1,NIP
         CALL MITC8_LOCAL_SHAPE_DERIVS ( R(I), S(I), DPSHX, DETJ )
         AREA = AREA + DETJ*W(I)
      ENDDO

      PEN = 1.0D-6*K6ROT*SHELL_A(3,3)*AREA

      DO N=1,NG
         CALL MITC8_LOCAL_SHAPE_DERIVS ( GP_RS(1,N), GP_RS(2,N), DPSHX, DETJ )
         CALL MITC8_LOCAL_BASIS ( GP_RS(1,N), GP_RS(2,N), EL )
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

      END SUBROUTINE MITC8_K6ROT

! ##################################################################################################################################

      SUBROUTINE MITC8_OFFSET_NORMALS

! ZOFFS for the CQUAD8 is the offset from the surface of the grid points to the element reference surface, along the surface normal.
! Subr ELMDAT1 puts ZOFFS in OFFDIS(i,3) (along element z, which is the surface normal only for a flat element). Here OFFDIS(i,:) is
! reset to ZOFFS times the unit mid-surface normal at grid i (element coordinates), from the quadratic geometry. Subr ELMOFF and the
! result recovery routines then apply the rigid offset at each grid in that direction. Called by EMG right after ELMGM2.

      USE PENTIUM_II_KIND, ONLY       :  LONG, DOUBLE
      USE MODEL_STUF, ONLY            :  OFFDIS, OFFSET
      USE CONSTANTS_1, ONLY           :  ZERO

      IMPLICIT NONE

      INTEGER(LONG)                   :: GP
      REAL(DOUBLE), PARAMETER         :: RN(NG) = (/ -1.0D0, 1.0D0, 1.0D0, -1.0D0,  0.0D0, 1.0D0, 0.0D0, -1.0D0 /)
      REAL(DOUBLE), PARAMETER         :: SN(NG) = (/ -1.0D0, -1.0D0, 1.0D0, 1.0D0, -1.0D0, 0.0D0, 1.0D0,  0.0D0 /)
      REAL(DOUBLE)                    :: GMID(3,2), NORMAL(3), ZOFF, MAG

      CALL MITC8_SET_NODES ( .FALSE. )                ! Normals of the grid surface

      DO GP=1,NG
         IF (OFFSET(GP) /= 'Y') CYCLE
         ZOFF = OFFDIS(GP,3)
         CALL MITC8_MIDSURFACE_TANGENTS ( RN(GP), SN(GP), GMID )
         NORMAL = CROSS3( GMID(:,1), GMID(:,2) )
         MAG    = DSQRT(DOT_PRODUCT(NORMAL, NORMAL))
         IF (MAG <= ZERO) CYCLE
         OFFDIS(GP,1:3) = ZOFF*NORMAL(1:3)/MAG
      ENDDO

      END SUBROUTINE MITC8_OFFSET_NORMALS

   END MODULE MITC8_MOD
