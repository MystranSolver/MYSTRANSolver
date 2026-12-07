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

      MODULE MITC_STUF

! This module contains variables that are calculated once for each element and used in various places.

      USE PENTIUM_II_KIND, ONLY       :  LONG, DOUBLE

      IMPLICIT NONE

      SAVE


! **********************************************************************************************************************************

                                                           ! Maximum number of nodes for an element
      INTEGER(LONG), PARAMETER        :: MELGP = 8

                                                           ! Director vector at each element node
      REAL(DOUBLE)                    :: DIRECTOR(3,MELGP)

                                                           ! Thickness in the direction of the director vector at element nodes.
                                                           ! Called a_k in ref [2] where k is node number.
      REAL(DOUBLE)                    :: DIR_THICKNESS(MELGP)

                                                           ! R and S coordinates of each element node
      REAL(DOUBLE)                    :: GP_RS(2,MELGP)

                                                           ! MITC3+ only: V1 and V2 vectors (orthogonal to the director) at the
                                                           ! internal bubble node, whose 2 rotation DOF are alpha4 (about V1) and
                                                           ! beta4 (about V2). The bubble node's director and thickness are stored
                                                           ! in DIRECTOR(:,4), DIR_THICKNESS(4) by subr MITC3_INITIALIZE.
      REAL(DOUBLE)                    :: BUB_V1(3)
      REAL(DOUBLE)                    :: BUB_V2(3)

                                                           ! Number of stress recovery points MITC4 fills (centre + 4 Gauss pts).
                                                           ! MITC3+ fills only point 1 (the centroid).
      INTEGER(LONG), PARAMETER        :: MSTRPT = 5

                                                           ! Free thermal curvature per unit temperature at each stress recovery
                                                           ! point, in element coordinates, (kxx, kyy, kxy engineering). Set by
                                                           ! subr MITC4 (or MITC3) alongside BE1/BE2/BE3 and consumed by subr
                                                           ! ELEM_STRE_STRN_ARRAYS, which subtracts it from the recovered
                                                           ! curvature so the reported bending stress is mechanical only. Zero
                                                           ! for a flat element whose director is normal to it.
      REAL(DOUBLE)                    :: THERM_KAPPA(3,MSTRPT)

                                                           ! CTRIA6 and CQUAD8, at each stress recovery point, per unit
                                                           ! temperature: THERM_EPSM = correction to the material or ply
                                                           ! free membrane strain (zero for a flat element), THERM_GAM = transverse
                                                           ! shear (zx, yz) free thermal strain of the assumed strain field
                                                           ! (zero unless the director is not normal to the mid-surface). Added
                                                           ! to the thermal strains in subr ELEM_STRE_STRN_ARRAYS so a freely
                                                           ! expanding curved shell reports zero stress.
      REAL(DOUBLE)                    :: THERM_EPSM(3,MSTRPT)
      REAL(DOUBLE)                    :: THERM_GAM(2,MSTRPT)
      REAL(DOUBLE)                    :: THERM_EPSM_B(3,MSTRPT)
      REAL(DOUBLE)                    :: THERM_EPSM_4(3,MSTRPT), THERM_KAPPA_4(3,MSTRPT)

                                                           ! CQUAD8 material reference direction: if Q8_MCID_USED, the x axis of
                                                           ! the element's MCID coordinate system in element coordinates (set by
                                                           ! EMG); MITC8 projects it on the tangent plane at each point. Otherwise
                                                           ! MITC8 uses the tangent of the line of constant eta (g_r) at each
                                                           ! point, with THETA = THETAM. MSC compatibility is not yet verified.
      LOGICAL                         :: Q8_MCID_USED = .FALSE.
      INTEGER(LONG)                   :: Q8_MCID_CID = 0
      REAL(DOUBLE)                    :: Q8_MCID_X(3)


! **********************************************************************************************************************************

      END MODULE MITC_STUF
