!-------------------------------------------------------------------------------!
!
! ADCIRC - The ADvanced CIRCulation model
! Copyright (C) 1994-2025 R.A. Luettich, Jr., J.J. Westerink
! 
! This program is free software: you can redistribute it and/or modify
! it under the terms of the GNU Lesser General Public License as published by
! the Free Software Foundation, either version 3 of the License, or
! (at your option) any later version.
! 
! This program is distributed in the hope that it will be useful,
! but WITHOUT ANY WARRANTY; without even the implied warranty of
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
! GNU General Public License for more details.
! 
! You should have received a copy of the GNU Lesser General Public License
! along with this program.  If not, see <http://www.gnu.org/licenses/>.
!
!-------------------------------------------------------------------------------!

#include "logging_macros.h"

C
C                       M O D U L E   M O M E N T U M
C
C - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - *
C
C Sets up and solves the momentum equations. 
C
C******************************************************************************
C Logical Variable List (default value .FALSE., set in global.f)              *
C - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - *
C     C2DDI            - 2D Depth Integrated model run                        *
C     C3D              - 3D model run                                         *
C     C3DDSS           - Stress form of the 3D momentum equations             *
C     C3DVS            - Velocity form of the 3D momentum equations           *
C - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - *
C     C2D_BTrans       - Include a 2D baroclinic transport calculation        *
C     C2D_PTrans       - Include a 2D passive transport calculation           *
C     C3D_BTrans       - Include a 3D baroclinic transport calculation        *
C                        (used in 3D subroutines only)                        *
C     C3D_PTrans       - Include a 3D passive transport calculation           *
C                        (used in 3D subroutines only)                        *
C - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - *
C     CBaroclinic      - Include baroclinic terms                             *
C - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - *
C     CME_Orig         - Original Momentum Eq. formulation                    *
C     CME_New_NC       - Non-conservative advection formulation in the        *
C                        Momentum Eqs. (same as original formulation)         *
C     CME_New_C1       - Conservative advection formulation 1 in the          *
C                        Momentum Eqs.                                        *
C     CME_New_C2       - Conservative advection formulation 2 in the          *
C                        Momentum Eqs.                                        *
C - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - *
C     The following are not available in Mom_Eqs_Original()                   *
C     CME_LS_IBPQ      - Integration by parts, flux-based, lateral stress     *
C                        formulation in the Momentum Eqs.                     *
C     CME_LS_IBPV      - Integration by parts, velocity-based, lateral stress *
C                        formulation in the Momentum Eqs.                     *
C                        (same as original formulation)                       *
C     CME_LS_IBPSQ     - Integration by parts, flux-based, symmetric lateral  *
C                        stress formulation in the Momentum Eqs.              *
C     CME_LS_IBPSV     - Integration by parts, velocity-based, symmetric      *
C                        lateral stress formulation in the Momentum Eqs.      *
C     CME_LS_2PartQ    - 2 Part, flux-based, lateral stress formulation in    *
C                        the Momentum Eqs.  (NOT IMPLEMENTED)                 *
C     CME_LS_2PartV    - 2 Part, velocity-based, lateral stress formulation in*
C                        the Momentum Eqs.  (NOT IMPLEMENTED)                 *
C - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - *
C     CME_AreaInt_Orig - Original area integration in the Momentum Eqs.       *
C                        (incorrect, but same as original formulation)        *
C     CME_AreaInt_Corr - Corrected area integration in the Momentum Eqs.      *
C - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - *
C     CSmag_Eh         - Use Smagorinski, spatially varying, vertically       *
C                        integrated lateral viscosity coefficient             *
C - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - *
C   See header.f for a summary history of code modifications.                 *
C******************************************************************************
      module momentum2d
      use mod_logging, only : allMessage, logMessage,
     &   DEBUG, INFO, WARNING, ERROR
      implicit none

      private

      real(8),allocatable :: auv(:,:) ! WJP allowing for the case auv11 ~= auv22
      real(8),allocatable :: auv11(:), auv12(:)! For the pc subroutine
      real(8) :: dto2  ! time step divided by 2.0
      real(8) :: go2   ! gravitational acceleration divided by 2.0
      integer, allocatable :: flgNodesMultipliedByTotalArea(:)

      public :: init2DMomentumEq, solve2DMomentumEq, mom_eqs_new_nc

      contains



!----------------------------------------------------------------------
!                    S U B R O U T I N E
!         I N I T    M O M E N T U M     E Q U A T I O N
!----------------------------------------------------------------------
!     Allocates arrays and initializes constants.
!----------------------------------------------------------------------
      subroutine init2DMomentumEq()
      use mod_sizes, only : mnp
      use global, only : dt
      USE ADC_CONSTANTS, only: g
      implicit none

      !WJP 02.24.2018 I only put this in Mom_Eqs_New_NC so far..
      allocate(auv(4,mnp))
      dto2=dt/2.d0
      go2 = g/2.d0

C     Allocate array for VEW1D (moved from global.F ALLOC_MAIN10)
      allocate(flgNodesMultipliedByTotalArea(mnp))
      flgNodesMultipliedByTotalArea = 0

!----------------------------------------------------------------------
      end subroutine init2DMomentumEq
!----------------------------------------------------------------------

!----------------------------------------------------------------------
!                    S U B R O U T I N E
!         I N I T    M O M E N T U M     E Q U A T I O N
!----------------------------------------------------------------------
!     Allocates arrays and initializes constants.
!----------------------------------------------------------------------
      subroutine solve2DMomentumEq(IT, TimeLoc)
      use global, only : C2DDI, CME_New_NC, CME_New_C1, CME_New_C2,
     &   CPRECOR, UU2, VV2, QX2, QY2
#ifdef CMPI
      use global, only: DUMY1
      use messenger, only: updater
#endif
      implicit none

      integer, intent(in) :: IT
      real(8), intent(in) :: TimeLoc

      IF (CME_New_NC) THEN
        CALL Mom_Eqs_New_NC()
      ELSEIF ((CME_New_C1).OR.(CME_New_C2)) THEN
        CALL Mom_Eqs_New_Conserv()
      ELSEIF(CPRECOR) THEN
        CALL Mom_Eqs_Non_Conserv_pc()
      ENDIF
C...  If running in parallel, update velocities & fluxes on all processors
#ifdef CMPI
      CALL UPDATER(UU2,VV2,DUMY1,2)
      CALL UPDATER(QX2,QY2,DUMY1,2)
#endif
!----------------------------------------------------------------------
      end subroutine solve2DMomentumEq
!----------------------------------------------------------------------


C*******************************************************************************
C                                                                              *
C   Subroutine to compute the velocity and from that the flux/unit width using *
C   a 2DDI non conservative momentum equation.                                 *
C                                                                              *
C   Options are provided for either the correct area integration or the        *
C   original incorrect area integration.                                       *
C                                                                              *
C   Options are provided to use either flux or velocity based lateral          *
C   viscosity.                                                                 *
C                                                                              *
C   For a uniform grid and velocity based lateral viscosity, this subroutine   *
C   should give the same results as the original nonconservative formulation.  *
C                                                                              *
C   This subroutine follows the naming convention and formulation in the new   *
C   ADCIRC theory report.                                                      *
C                                                                              *
C                            r.l.  06/22/2005                                  *
C*******************************************************************************

      SUBROUTINE Mom_Eqs_New_NC()
      use DG, only : ze, modal_to_nodal, ze_nodal, jumpX, jumpY,
     &               trace_node
      USE GLOBAL, ONLY : UU2, VV2, QX2, QY2, ALPHAL, CBaroclinic, C3D, IDEN,
     &  CME_AreaInt_Corr, CME_AreaInt_Orig, CME_LS_IBPQ, CME_LS_IBPSQ,
     &  CME_LS_IBPSV, CSmag_Eh, Smag_Comp_Flag, CTIP, DT, CME_LS_IBPV,
     &  IFNLCT, IFNLTG, IFNLFA, IFWIND, NRS, NWS, SMAG_LOWER_LIM,
     &  SMAG_UPPER_LIM,
     &  NODECODE, NOFF, UU1, VV1, ETA2, ETA1, QX1, QX2, QY1, PR1, PR2,
     &  TiP1, TiP2, WSX2, WSY2, TK, CORIF, WSX1, WSY1, VIDBCPDXOH,
     &  VIDBCPDYOH, QN2, MOM_LV_X, MOM_LV_Y, TKM, NPERSEG, NNPERBC,
     &  IPERCONN, VIDispDXOH, VIDispDYOH, IFSFM, CAliDisp,
     &  usingDynamicWaterLevelCorrection, windlim,
     &  dynamicWaterLevelCorrection1, dynamicWaterLevelCorrection2, H0,
     &  ilump, H1, H2
#ifdef CMPI
     &  , dumy1
#endif
      USE ADC_CONSTANTS, ONLY: Cs2, Ad, Bd, G
      USE dg_control, ONLY: dg_cont
      USE MESH, ONLY : NE, NP, NM, DP, Areas, TotalArea,
     &     NNeigh, NeiTab, NeiTabEle, MJU, FDXE, FDYE,
     &     SWITCH_ELTAB_PERBC, SFacEle, SFMYEle, SFMXEle, TANPHI,
     &     X, Y
      USE BOUNDARIES, ONLY : NFLUXGBC, NVELME, ME2GW, NBV, LBCODEI,
     &    NBOU, NVELL, IBCONN, ISSUBMERGED64, NFLUXIB, NFLUXIB64_GBL,
     &    CSII, SIII, NEleZNG, ZNGIF1, ZNGIF2, ZNGIF3, NBD
      USE NodalAttributes, ONLY: EVM,LoadAdvectionState,advectlocal,
     &     NOLIBF,
C----- DW: begin !c absorbing layer
     &     LoadAbsLayerSigma, absorblayer_sigma_eta,
     &     absorblayer_sigma_mnx, absorblayer_sigma_mny,
C----- END DW
     &     LoadCondensedNodes, CondensedNodes, NCondensedNodes,
     &     ListCondensedNodes, NListCondensedNodes,
     &     NNodesListCondensedNodes
      USE MOD_SUBDOMAIN, ONLY : subdomainOn, enforceBN, enforceUVOB, 
     &                       enforceUVCB
      USE SPONGELAYER
      USE WIND, ONLY: PRBCKGRND_MH2O, windLimiter
      use mod_logging, only: t_log_scope, init_log_scope
C... SB
      USE VEW1D, ONLY :
     &     ROTATE_AT_CONDENSEDNODES_ALL,
     &     ROTATEBACK_AT_CONDENSEDNODES_ALL,
     &     REMOVE_NORMAL_AT_CONDENSEDNODES
C... SB
#ifdef CMPI
      USE MESSENGER, ONLY: UPDATER, UPDATEM4R
#endif

      IMPLICIT NONE

      INTEGER IE, I, J, N, K, L                       !local loop counters
      INTEGER  NM1, NM2, NM3
      INTEGER NC1, NC2, NC3, NCEle, NCI
      INTEGER NBDI
      INTEGER NNFirst
      INTEGER NWETCN                    ! wet members of a condensed group
      REAL(8) A1CN, A2CN, A3CN, A4CN, MXCN, MYCN ! sums over its wet members

      REAL(8) ADVFAC, TRADVX, TRADVY, TRPX, TRPY, TRTA
      REAL(8) ADVF(3), XCE, YCE, DXK, DYK, UK, VK, WUP, TRUPX, TRUPY
      INTEGER NMK
      REAL(8), ALLOCATABLE, SAVE :: UPWX(:), UPWY(:), UPWW(:)
      LOGICAL, ALLOCATABLE, SAVE :: OBNODE(:)
      REAL(8) BTP1N1, BTP1N2, BTP1N3, BTP2N1, BTP2N2, BTP2N3
      REAL(8) DBTPDXA, DBTPDYA, DBTPDX1A, DBTPDY1A, DBTPDX2A, DBTPDY2A
      REAL(8) DBCPDX1A, DBCPDY1A, DBCPDX2A, DBCPDY2A
      REAL(8) DBCPDX3A, DBCPDY3A, DDU
      REAL(8) DQX1DX, DQX1DY, DQY1DX, DQY1DY
      REAL(8) DU1DX, DU1DY, DV1DX, DV1DY
      REAL(8) DU1DXA, DU1DYA, DV1DXA, DV1DYA
      REAL(8) EVMH1N1, EVMH1N2, EVMH1N3, EVMEle, EVMSmag
      REAL(8) H1N1, H1N2, H1N3, H1Avg
      REAL(8) H2N1, H2N2, H2N3, H2Avg, H2s
      REAL(8) LSXXN1, LSXXN2, LSXXN3
      REAL(8) LSXYN1, LSXYN2, LSXYN3
      REAL(8) LSYXN1, LSYXN2, LSYXN3
      REAL(8) LSYYN1, LSYYN2, LSYYN3
      REAL(8) QX1N1, QX1N2, QX1N3
      REAL(8) QY1N1, QY1N2, QY1N3
      REAL(8) SFacAvg, SFmxAvg, SFmyAvg, sfdxfac, sfdyfac 
      REAL(8) TEMP_LV_A1, TEMP_LV_A2, TEMP_LV_A3
      REAL(8) TEMP_LV_B1, TEMP_LV_B2, TEMP_LV_B3
      REAL(8) TGS1, TGS2, TGS3, TGDU, TGDV, TGC
      REAL(8) U1N1, U1N2, U1N3, U1Avg
      REAL(8) U2N1, U2N2, U2N3
      REAL(8) U1AvgDU1DXA, U1AvgDV1DXA
      REAL(8) V1N1, V1N2, V1N3, V1Avg
      REAL(8) V2N1, V2N2, V2N3
      REAL(8) V1AvgDU1DYA, V1AvgDV1DYA
      REAL(8) VelNorm, VelTan
      REAL(8) VIDBCPDX, VIDBCPDY
      REAL(8) WSX, WSY, fwind
      REAL(8) ZNGLHS,ZNGRHS1,ZNGRHS2
      REAL(8) DispX, DispY, CorifA

      REAL(8) AreaIE, AreaIE2
      REAL(8) FDX1, FDX2, FDX3, FDY1, FDY2, FDY3
      INTEGER :: nele
      REAL(8) :: VCOEFXX, VCOEFYY, VCOEFXY, VCOEFYX
      REAL(8) :: Ma2, Cfac1 = 1.0D0, Cfac2 = 1.0D0
      REAL(8), PARAMETER :: THIRD = 1.0D0/3.0D0
C..... DW
      LOGICAL :: MOM_SPONGE = .false.
      REAL(8) :: SPNGCOEF_X, SPNGCOEF_Y
      REAL(8):: pr1_NM1, pr1_NM2, pr1_NM3
      REAL(8):: pr2_NM1, pr2_NM2, pr2_NM3
C......DW
C..... SB
      INTEGER:: NNBB1, NNBB2
      INTEGER:: NCIBC
      INTEGER:: IA1, IA2, IB1, IB2
      INTEGER:: ROT_STATUS
      REAL(8):: fBUF1, fBUF2
      REAL(8):: COEFIB64
      REAL(8):: CS, SI, CSCS, CSSI, SISI ! cos, sin, cos*cos, cos*sin (=sin*cos), sin*sin
      REAL(8):: SX, SY, LEN
C.....
C......SB For Elemental summation form
      REAL(8):: TotalArea1, TotalArea2
C......

      LOG_SCOPE_TRACED("mom_eqs_new_nc", TIMESTEP_TRACING)

C...
C...  UPDATE LOAD VECTOR MOM_LV_X(I) AND MOM_LV_Y(I)
C...  NOTE: MOM_LV_X, MOM_LV_Y AND AUV ARE ZEROED OUT AT THE TOP OF
C...        THE TIME STEPPING LOOP.

C.....FIRST TREAT THE NON-LUMPED PART OF THE EQUATIONS.
      
      !C DW
      IF ( LoadAbsLayerSigma .AND. SUM(NumNodesAbsLayer(2:3)) > 0 ) THEN
         MOM_SPONGE = .true.
      ENDIF
C..... DW, periodic boundary condition      
C     Switch to the periodic node numbering 
      CALL SWITCH_ELTAB_PERBC( IDIREC = 1 ) ;
C..... DW
            
C     WJP: initialize baroclinic pressure gradients to zero
      DBCPDX1A = 0d0; DBCPDX2A = 0d0; DBCPDX3A = 0d0;
      DBCPDY1A = 0d0; DBCPDY2A = 0d0; DBCPDY3A = 0d0;


      TRADVX=0.D0; TRADVY=0.D0; TRPX=0.D0; TRPY=0.D0
      TRUPX=0.D0; TRUPY=0.D0
      IF (DG_CONT) THEN
         IF (.NOT.ALLOCATED(UPWX)) THEN
            ALLOCATE(UPWX(NP), UPWY(NP), UPWW(NP), OBNODE(NP))
            OBNODE = .FALSE.
            DO I=1,SIZE(NBD)
               IF (NBD(I).GE.1.AND.NBD(I).LE.NP) OBNODE(NBD(I))=.TRUE.
            ENDDO
         ENDIF
         UPWX=0.D0; UPWY=0.D0; UPWW=0.D0
      ENDIF
      DO IE=1,NE

C...  SET NODAL VALUES FOR EACH ELEMENT


Corbitt 120322: Localized Advection
         IF (LoadAdvectionState) CALL ADVECTLOCAL(IE)

         NM1=NM(IE,1)
         NM2=NM(IE,2)
         NM3=NM(IE,3)
         NC1=NODECODE(NM1)
         NC2=NODECODE(NM2)
         NC3=NODECODE(NM3)
         IF (DG_CONT) THEN
            ! DG: assemble over every wet element (NOFF = elemental
            ! wet/dry flag); NODECODE is only an output flag here.
            NCELE=NOFF(IE)
         ELSE
            NCELE=NC1*NC2*NC3*NOFF(IE)
         ENDIF
         U1N1=UU1(NM1)
         U1N2=UU1(NM2)
         U1N3=UU1(NM3)
         V1N1=VV1(NM1)
         V1N2=VV1(NM2)
         V1N3=VV1(NM3)
         U2N1=UU2(NM1)
         U2N2=UU2(NM2)
         U2N3=UU2(NM3)
         V2N1=VV2(NM1)
         V2N2=VV2(NM2)
         V2N3=VV2(NM3)
         H1N1=H1(NM1)
         H1N2=H1(NM2)
         H1N3=H1(NM3)
         H2N1=H2(NM1)
         H2N2=H2(NM2)
         H2N3=H2(NM3)
         QX1N1=QX1(NM1)
         QX1N2=QX1(NM2)
         QX1N3=QX1(NM3)
         QY1N1=QY1(NM1)
         QY1N2=QY1(NM2)
         QY1N3=QY1(NM3)
C..... SB
C        For condensed nodes 2022-09-14
C        Remove the normal component of the load vector at the condensed nodes
         IF (LoadCondensedNodes) THEN
            CALL ROTATE_AT_CONDENSEDNODES_ALL
     &        (NM1,NM2,NM3,
     &         U1N1,V1N1,U1N2,V1N2,U1N3,V1N3,
     &         QX1N1,QY1N1,QX1N2,QY1N2,QX1N3,QY1N3,
     &         ROT_STATUS)
         ENDIF
C..... SB
         SFacAvg = SFacEle(IE)
C..... BEG DW/WJP
         SFmxAvg= SFMXEle(IE) ; 
         SFmyAvg= SFMYEle(IE) ; 
         sfdxfac = (1 - IFSFM)*SFacAvg + IFSFM*SFmxAvg ;
         sfdyfac = (1 - IFSFM)*1.0D0 + IFSFM*SFmyAvg ;
C..... END DW/WJP

         AreaIE2 = Areas(IE)
         AreaIE  = 0.5d0*AreaIE2
C..... DW
         FDX1 = FDXE(1,IE)*sfdxfac ; !c FDX1=(Y(NM2)-Y(NM3))*MX !b1*mx
         FDX2 = FDXE(2,IE)*sfdxfac ; !c FDX2=(Y(NM3)-Y(NM1))*MX !b2*mx
         FDX3 = FDXE(3,IE)*sfdxfac ; !c FDX3=(Y(NM1)-Y(NM2))*MX !b3*mx
         FDY1 = FDYE(1,IE)*sfdyfac ; !c FDY1=(X(NM3)-X(NM2))*MY !a1*my
         FDY2 = FDYE(2,IE)*sfdyfac ; !c FDY2=(X(NM1)-X(NM3))*MY !a2*my
         FDY3 = FDYE(3,IE)*sfdyfac ; !c FDY3=(X(NM2)-X(NM1))*MY !a3*my         
C..... DW

C...  Compute element averaged quantities

         U1Avg = THIRD*(U1N1+U1N2+U1N3)
         V1Avg = THIRD*(V1N1+V1N2+V1N3)

         DU1DXA=(U1N1*FDX1+U1N2*FDX2+U1N3*FDX3)*0.5d0
         DU1DYA=(U1N1*FDY1+U1N2*FDY2+U1N3*FDY3)*0.5d0
         DV1DXA=(V1N1*FDX1+V1N2*FDX2+V1N3*FDX3)*0.5d0
         DV1DYA=(V1N1*FDY1+V1N2*FDY2+V1N3*FDY3)*0.5d0


         EVMEle= THIRD*(EVM(NM1)+EVM(NM2)+EVM(NM3))
         !If using Smagorinski vertically-integrated lateral stress coefficient
         IF (CSmag_Eh.or.Smag_Comp_Flag) THEN  
            EVMSmag=EVMEle*
     &              sqrt((DU1DXA-DV1DYA)*(DU1DXA-DV1DYA)
     &                  +(DU1DYA+DV1DXA)*(DU1DYA+DV1DXA))
            !tcm v52.30.01 added test for limits
            IF (Smag_Comp_Flag) then
               IF (EVMSmag .gt. SMAG_UPPER_LIM) EVMSmag = SMAG_UPPER_LIM
               IF (EVMSmag .lt. SMAG_LOWER_LIM) EVMSmag = SMAG_LOWER_LIM
            ENDIF
            EVMEle=EVMSmag
         ENDIF         

!...  Compute terms associated with the barotropic pressure
!- DMW 2022/06 Apply slope limiting for elevation gradient, if needed. The slope limiting factor ALPHAL is determined in the wetting/drying routine.         
         IF (DG_Cont) THEN
            BTP1N1=ze_nodal(1,IE,1)
            BTP2N1=ze_nodal(1,IE,2)
            BTP1N2=ze_nodal(2,IE,1)
            BTP2N2=ze_nodal(2,IE,2)
            BTP1N3=ze_nodal(3,IE,1)
            BTP2N3=ze_nodal(3,IE,2)

C...        Elevation-specified boundary nodes use the specified elevation
C...        (computeOceanPressure overwrites ETA2 there), not the DG value
            if (any(nbd == nm1)) then
               btp1n1 = eta1(nm1)
               btp2n1 = eta2(nm1)
            endif
            if (any(nbd == nm2)) then
               btp1n2 = eta1(nm2)
               btp2n2 = eta2(nm2)
            endif
            if (any(nbd == nm3)) then
               btp1n3 = eta1(nm3)
               btp2n3 = eta2(nm3)
            endif

            H1N1=ze_nodal(1,IE,1) + dp(nm1)
            H1N2=ze_nodal(2,IE,1) + dp(nm2)
            H1N3=ze_nodal(3,IE,1) + dp(nm3)
            H2N1=ze_nodal(1,IE,2) + dp(nm1)
            H2N2=ze_nodal(2,IE,2) + dp(nm2)
            H2N3=ze_nodal(3,IE,2) + dp(nm3)
         ELSE
            BTP1N1=ALPHAL(IE)*ETA1(NM1)
            BTP2N1=ALPHAL(IE)*ETA2(NM1)
            BTP1N2=ALPHAL(IE)*ETA1(NM2)
            BTP2N2=ALPHAL(IE)*ETA2(NM2)
            BTP1N3=ALPHAL(IE)*ETA1(NM3)
            BTP2N3=ALPHAL(IE)*ETA2(NM3)
         ENDIF
C.....If using atm pressure add it into the barotropic pressure
C....... DW
         IF (NWS.NE.0) THEN
            pr1_NM1 = PR1(NM1) 
            pr1_NM2 = PR1(NM2)  
            pr1_NM3 = PR1(NM3) 

            pr2_NM1 = PR2(NM1) 
            pr2_NM2 = PR2(NM2)  
            pr2_NM3 = PR2(NM3) 

            IF ( NO_MET_IN_SPONGE ) THEN
               ! 
               IF ( absorblayer_sigma_eta(NM1,1) > 1e-9 ) THEN
                  pr1_NM1  =  PRBCKGRND_MH2O
                  pr2_NM1  =  PRBCKGRND_MH2O
               END IF
               IF ( absorblayer_sigma_eta(NM2,1) > 1e-9 ) THEN
                  pr1_NM2  =  PRBCKGRND_MH2O
                  pr2_NM2  =  PRBCKGRND_MH2O
               END IF
               IF ( absorblayer_sigma_eta(NM3,1) > 1e-9 ) THEN
                  pr1_NM3  =  PRBCKGRND_MH2O
                  pr2_NM3  =  PRBCKGRND_MH2O
               END IF
               !
            END IF
             
            BTP1N1=BTP1N1+PR1_NM1
            BTP2N1=BTP2N1+PR2_NM1
            BTP1N2=BTP1N2+PR1_NM2
            BTP2N2=BTP2N2+PR2_NM2
            BTP1N3=BTP1N3+PR1_NM3
            BTP2N3=BTP2N3+PR2_NM3
         ENDIF
C....    DW
 
         !jgf: Subtract dynamic water level offset from barotropic pressure 
         IF (usingDynamicWaterLevelCorrection.eqv..true.) THEN
            BTP1N1=BTP1N1-dynamicWaterLevelCorrection1(NM1)
            BTP2N1=BTP2N1-dynamicWaterLevelCorrection2(NM1)
            BTP1N2=BTP1N2-dynamicWaterLevelCorrection1(NM2)
            BTP2N2=BTP2N2-dynamicWaterLevelCorrection2(NM2)
            BTP1N3=BTP1N3-dynamicWaterLevelCorrection1(NM3)
            BTP2N3=BTP2N3-dynamicWaterLevelCorrection2(NM3)
         ENDIF

C.......If using tidal potential terms, add these into the barotropic pressure

         IF (CTIP) THEN
            BTP1N1=BTP1N1-TiP1(NM1)
            BTP2N1=BTP2N1-TiP2(NM1)
            BTP1N2=BTP1N2-TiP1(NM2)
            BTP2N2=BTP2N2-TiP2(NM2)
            BTP1N3=BTP1N3-TiP1(NM3)
            BTP2N3=BTP2N3-TiP2(NM3)
         ENDIF

C...  Compute the barotropic pressure gradient x area for the element
         DBTPDX1A = BTP1N1*FDX1+BTP1N2*FDX2+BTP1N3*FDX3
         DBTPDX2A = BTP2N1*FDX1+BTP2N2*FDX2+BTP2N3*FDX3 
         DBTPDY1A = BTP1N1*FDY1+BTP1N2*FDY2+BTP1N3*FDY3
         DBTPDY2A = BTP2N1*FDY1+BTP2N2*FDY2+BTP2N3*FDY3

C...  WJP: For the new dispersion relation
         IF (CAliDisp) THEN
            ! time 1
            H1Avg = THIRD*(H1N1 + H1N2 + H1N3)
            Ma2   = G*H1Avg/Cs2
            Cfac1 = (1.0D0 - 0.25D0*Ma2 - Ad*H1Avg**Bd)**2
            ! time 2
            H2Avg = THIRD*(H2N1 + H2N2 + H2N3)
            Ma2   = G*H2Avg/Cs2
            Cfac2 = (1.0D0 - 0.25D0*Ma2 - Ad*H2Avg**Bd)**2
         ENDIF

         if (DG_CONT) then
            ! DG uses Forward Euler, so we only use the future elevation
            DBTPDXA =  Cfac2*DBTPDX2A
            DBTPDYA =  Cfac2*DBTPDY2A
         else
            DBTPDXA = 0.5D0*(Cfac1*DBTPDX1A + Cfac2*DBTPDX2A)
            DBTPDYA = 0.5D0*(Cfac1*DBTPDY1A + Cfac2*DBTPDY2A)
         endif
 
C...  WJP: Compute the baroclinic pressure gradient from a 3D ocean model
         IF (CBaroclinic) THEN
            DBCPDX1A = VIDBCPDXOH(NM1) * AreaIE
            DBCPDX2A = VIDBCPDXOH(NM2) * AreaIE 
            DBCPDX3A = VIDBCPDXOH(NM3) * AreaIE
            DBCPDY1A = VIDBCPDYOH(NM1) * AreaIE
            DBCPDY2A = VIDBCPDYOH(NM2) * AreaIE
            DBCPDY3A = VIDBCPDYOH(NM3) * AreaIE
         ENDIF

C...  Compute the advective term gradients x area for the element
         
         U1AvgDU1DXA=U1Avg*DU1DXA
         V1AvgDU1DYA=V1Avg*DU1DYA
         U1AvgDV1DXA=U1Avg*DV1DXA
         V1AvgDV1DYA=V1Avg*DV1DYA

C...  Compute the lateral viscous terms for the element (flux formulation)

         IF (CME_LS_IBPQ) THEN
            DQX1DX=(QX1N1*FDX1+QX1N2*FDX2+QX1N3*FDX3)/AreaIE2
            DQX1DY=(QX1N1*FDY1+QX1N2*FDY2+QX1N3*FDY3)/AreaIE2
            DQY1DX=(QY1N1*FDX1+QY1N2*FDX2+QY1N3*FDX3)/AreaIE2
            DQY1DY=(QY1N1*FDY1+QY1N2*FDY2+QY1N3*FDY3)/AreaIE2
            LSXXN1=EVMEle*DQX1DX
            LSXXN2=LSXXN1
            LSXXN3=LSXXN1
            LSXYN1=EVMEle*DQX1DY
            LSXYN2=LSXYN1
            LSXYN3=LSXYN1
            LSYXN1=EVMEle*DQY1DX
            LSYXN2=LSYXN1
            LSYXN3=LSYXN1
            LSYYN1=EVMEle*DQY1DY
            LSYYN2=LSYYN1
            LSYYN3=LSYYN1
         ENDIF

C...  Compute the lateral viscous terms for the element (symmetric flux formulation)

         IF (CME_LS_IBPSQ) THEN
            DQX1DX=(QX1N1*FDX1+QX1N2*FDX2+QX1N3*FDX3)/AreaIE2
            DQX1DY=(QX1N1*FDY1+QX1N2*FDY2+QX1N3*FDY3)/AreaIE2
            DQY1DX=(QY1N1*FDX1+QY1N2*FDX2+QY1N3*FDX3)/AreaIE2
            DQY1DY=(QY1N1*FDY1+QY1N2*FDY2+QY1N3*FDY3)/AreaIE2
            LSXXN1=EVMEle*DQX1DX
            LSXXN2=LSXXN1
            LSXXN3=LSXXN1
            LSXYN1=0.5d0*EVMEle*(DQX1DY+DQY1DX)
            LSXYN2=LSXYN1
            LSXYN3=LSXYN1
            LSYXN1=LSXYN1
            LSYXN2=LSXYN2
            LSYXN3=LSXYN3
            LSYYN1=EVMEle*DQY1DY
            LSYYN2=LSYYN1
            LSYYN3=LSYYN1
         ENDIF

C...  Compute the lateral viscous terms for the element (velocity formulation)

         IF (CME_LS_IBPV) THEN
            DU1DX=DU1DXA/AreaIE
            DU1DY=DU1DYA/AreaIE
            DV1DX=DV1DXA/AreaIE
            DV1DY=DV1DYA/AreaIE
            EVMH1N1=EVMEle*H1N1
            EVMH1N2=EVMEle*H1N2
            EVMH1N3=EVMEle*H1N3
            LSXXN1=EVMH1N1*DU1DX
            LSXXN2=EVMH1N2*DU1DX
            LSXXN3=EVMH1N3*DU1DX
            LSXYN1=EVMH1N1*DU1DY
            LSXYN2=EVMH1N2*DU1DY
            LSXYN3=EVMH1N3*DU1DY
            LSYXN1=EVMH1N1*DV1DX
            LSYXN2=EVMH1N2*DV1DX
            LSYXN3=EVMH1N3*DV1DX
            LSYYN1=EVMH1N1*DV1DY
            LSYYN2=EVMH1N2*DV1DY
            LSYYN3=EVMH1N3*DV1DY
         ENDIF

C...  Compute the lateral viscous terms for the element (symmetric velocity formulation)

         IF (CME_LS_IBPSV) THEN
            DU1DX=DU1DXA/AreaIE
            DU1DY=DU1DYA/AreaIE
            DV1DX=DV1DXA/AreaIE
            DV1DY=DV1DYA/AreaIE
            EVMH1N1=EVMEle*H1N1
            EVMH1N2=EVMEle*H1N2
            EVMH1N3=EVMEle*H1N3
            LSXXN1=EVMH1N1*DU1DX
            LSXXN2=EVMH1N2*DU1DX
            LSXXN3=EVMH1N3*DU1DX
            LSXYN1=0.5d0*EVMH1N1*(DU1DY+DV1DX)
            LSXYN2=0.5d0*EVMH1N2*(DU1DY+DV1DX)
            LSXYN3=0.5d0*EVMH1N3*(DU1DY+DV1DX)
            LSYXN1=LSXYN1
            LSYXN2=LSXYN2
            LSYXN3=LSXYN3
            LSYYN1=EVMH1N1*DV1DY
            LSYYN2=EVMH1N2*DV1DY
            LSYYN3=EVMH1N3*DV1DY
         ENDIF

         ADVFAC = IFNLCT
C...  DG continuity: upwinded advection at elevation-specified boundary
C...  nodes. Central advection there destabilizes open boundaries. At such
C...  a node i the central lumped term, the area average of
C...  (u_avg.grad u)_K over the elements around i, is replaced by an
C...  average of (u_i.grad u)_K weighted by A_K max(0, -cos(u_i, x_cK-x_i)),
C...  so only elements upstream of i contribute. With no upstream element
C...  (inflow) advection is zero, i.e. the exterior state equals the
C...  boundary state. The upstream direction uses true distances (CPP
C...  scale factors) but is not adjusted for periodic boundaries or
C...  condensed nodes.
         ADVF(:) = ADVFAC
         IF (DG_CONT.AND.NCEle.NE.0) THEN
            XCE = THIRD*(X(NM1)+X(NM2)+X(NM3))
            YCE = THIRD*(Y(NM1)+Y(NM2)+Y(NM3))
            DO K=1,3
               NMK = NM(IE,K)
               IF (.NOT.OBNODE(NMK)) CYCLE
               ADVF(K) = 0.D0
               UK = UU1(NMK)
               VK = VV1(NMK)
C...           true distances: d/dx = sfdxfac d/dX, so dx = dX/sfdxfac
C...           (ICS=2 CPP stretching; both factors are 1 for ICS=1)
               DXK = (XCE - X(NMK))/sfdxfac
               DYK = (YCE - Y(NMK))/sfdyfac
               WUP = SQRT((UK*UK+VK*VK)*(DXK*DXK+DYK*DYK))
               IF (WUP.LE.0.D0) CYCLE
               WUP = MAX(0.D0, -(UK*DXK+VK*DYK)/WUP)*AreaIE
               IF (WUP.LE.0.D0) CYCLE
C...           DU1DXA etc. are gradient x area, so divide by AreaIE
               UPWX(NMK) = UPWX(NMK)
     &              + ADVFAC*WUP*(UK*DU1DXA+VK*DU1DYA)/AreaIE
               UPWY(NMK) = UPWY(NMK)
     &              + ADVFAC*WUP*(UK*DV1DXA+VK*DV1DYA)/AreaIE
               UPWW(NMK) = UPWW(NMK) + WUP
            ENDDO
         ENDIF
C
C...  LOAD NON-LUMPED ELEMENTAL COMPONENTS FOR X-MOMENTUM EQUATION INTO
C...  TEMP_LV_A VECTOR FOR NODE NM1

         TEMP_LV_A1=NCEle*DT*(
C...  ADVECTIVE TERMS
     &             -ADVF(1)*(U1AvgDU1DXA+V1AvgDU1DYA)
C...  BAROTROPIC & BAROCLINIC PRESSURE GRADIENT TERMS
     &             -GO2*DBTPDXA - DBCPDX1A
C...  LATERAL VISCOUS TERMS
     &             -(1.5d0*(LSXXN1*FDX1+LSXYN1*FDY1)
     &               - AreaIE*TANPHI(NM1)*(LSXYN1+LSYXN1))/H1N1
C...  STILL NEED TO DIVIDE BY TOTAL AREA AROUND A NODE
     &             )

C...
C...  LOAD NON-LUMPED ELEMENTAL COMPONENTS FOR X-MOMENTUM EQUATION INTO
C...  TEMP_LV_A VECTOR FOR NODE NM2
C...
         TEMP_LV_A2=NCEle*DT*(
C...  ADVECTIVE TERMS
     &             -ADVF(2)*(U1AvgDU1DXA+V1AvgDU1DYA)
C...  BAROTROPIC & BAROCLINIC PRESSURE GRADIENT TERMS
     &             -GO2*DBTPDXA - DBCPDX2A
C...  LATERAL VISCOUS TERMS
     &             -(1.5d0*(LSXXN2*FDX2+LSXYN2*FDY2)
     &               - AreaIE*TANPHI(NM2)*(LSXYN2+LSYXN2))/H1N2
C...  STILL NEED TO DIVIDE BY TOTAL AREA AROUND A NODE
     &             )

C...
C...  LOAD NON-LUMPED ELEMENTAL COMPONENTS FOR X-MOMENTUM EQUATION INTO
C...  TEMP_LV_A VECTOR FOR NODE NM3
C...
         TEMP_LV_A3=NCEle*DT*(
C...  ADVECTIVE TERMS
     &             -ADVF(3)*(U1AvgDU1DXA+V1AvgDU1DYA)
C...  BAROTROPIC & BAROCLINIC PRESSURE GRADIENT TERMS
     &             -GO2*DBTPDXA - DBCPDX3A
C...  LATERAL VISCOUS TERMS
     &             -(1.5d0*(LSXXN3*FDX3+LSXYN3*FDY3)
     &               - AreaIE*TANPHI(NM3)*(LSXYN3+LSYXN3))/H1N3
C...  STILL NEED TO DIVIDE BY TOTAL AREA AROUND A NODE
     &             )

C...  LOAD NON-LUMPED ELEMENTAL COMPONENTS FOR Y-MOMENTUM EQUATION INTO
C...  TEMP_LV_B VECTOR FOR NODE NM1

         TEMP_LV_B1=NCEle*DT*(
C...  ADVECTIVE TERMS
     &             -ADVF(1)*(U1AvgDV1DXA+V1AvgDV1DYA)
C...  BAROTROPIC & BAROCLINIC PRESSURE GRADIENT TERMS
     &             -GO2*DBTPDYA - DBCPDY1A
C...  LATERAL VISCOUS TERMS
     &             -(1.5d0*(LSYXN1*FDX1+LSYYN1*FDY1) 
     &               + AreaIE*TANPHI(NM1)*(LSXXN1-LSYYN1))/H1N1

C...  STILL NEED TO DIVIDE BY TOTAL AREA AROUND A NODE
     &             )

C...  LOAD NON-LUMPED ELEMENTAL COMPONENTS FOR Y-MOMENTUM EQUATION INTO
C...  TEMP_LV_B VECTOR FOR NODE NM2

         TEMP_LV_B2=NCEle*DT*(
C...  ADVECTIVE TERMS
     &             -ADVF(2)*(U1AvgDV1DXA+V1AvgDV1DYA)
C...  BAROTROPIC & BAROCLINIC PRESSURE GRADIENT TERMS
     &             -GO2*DBTPDYA - DBCPDY2A
C...  LATERAL VISCOUS TERMS
     &             -(1.5d0*(LSYXN2*FDX2+LSYYN2*FDY2)
     &               + AreaIE*TANPHI(NM2)*(LSXXN2-LSYYN2))/H1N2
C...  STILL NEED TO DIVIDE BY TOTAL AREA AROUND A NODE
     &             )

C...  LOAD NON-LUMPED ELEMENTAL COMPONENTS FOR Y-MOMENTUM EQUATION INTO
C...  TEMP_LV_B VECTOR FOR NODE NM3

         TEMP_LV_B3=NCEle*DT*(
C...  ADVECTIVE TERMS
     &             -ADVF(3)*(U1AvgDV1DXA+V1AvgDV1DYA)
C...  BAROTROPIC & BAROCLINIC PRESSURE GRADIENT TERMS
     &             -GO2*DBTPDYA - DBCPDY3A
C...  LATERAL VISCOUS TERMS
     &             -(1.5d0*(LSYXN3*FDX3+LSYYN3*FDY3)
     &               + AreaIE*TANPHI(NM3)*(LSXXN3-LSYYN3))/H1N3
C...  STILL NEED TO DIVIDE BY TOTAL AREA AROUND A NODE
     &             )

C...  TAYLOR-GALERKIN STREAMLINE CORRECTION OF THE ADVECTIVE TERMS (NOLICA=2)
C...  Stepping the advection forward from level n leaves a per-step error
C...  of -(DT**2/2)(Ubar.grad)**2 u, a negative diffusion along the
C...  streamlines that grows with u**2 DT. This block adds the second-order
C...  Taylor-Galerkin (Lax-Wendroff) term back in its weak form,
C...  -(DT**2/2)*integral((Ubar.grad phi_i)(Ubar.grad u)) dA, with the
C...  element gradients the advection uses. TGS_i = Ubar.(FDX_i,FDY_i) is
C...  2A Ubar.grad phi_i and TGDU = A (Ubar.grad) u, so the weak form is
C...  -DT**2*TGS_i*TGDU/(4A). Times 3, the lumping weight the TotalArea
C...  division assumes, the load is -0.75*DT**2*TGS_i*TGDU/A.
         IF ((IFNLTG.EQ.1).AND.(IFNLCT.EQ.1)) THEN
            TGS1=U1Avg*FDX1+V1Avg*FDY1
            TGS2=U1Avg*FDX2+V1Avg*FDY2
            TGS3=U1Avg*FDX3+V1Avg*FDY3
            TGDU=U1AvgDU1DXA+V1AvgDU1DYA
            TGDV=U1AvgDV1DXA+V1AvgDV1DYA
            TGC=NCEle*DT*0.75d0*DT/AreaIE
            TEMP_LV_A1=TEMP_LV_A1-TGC*TGS1*TGDU
            TEMP_LV_A2=TEMP_LV_A2-TGC*TGS2*TGDU
            TEMP_LV_A3=TEMP_LV_A3-TGC*TGS3*TGDU
            TEMP_LV_B1=TEMP_LV_B1-TGC*TGS1*TGDV
            TEMP_LV_B2=TEMP_LV_B2-TGC*TGS2*TGDV
            TEMP_LV_B3=TEMP_LV_B3-TGC*TGS3*TGDV
         ENDIF

C... SB 2022-09-14
C        For condensed nodes
C        Remove the normal component of the load vector at the condensed nodes
         IF (LoadCondensedNodes.AND.ROT_STATUS.EQ.0) THEN
            CALL ROTATEBACK_AT_CONDENSEDNODES_ALL
     &        (NM1,NM2,NM3,
     &         TEMP_LV_A1,TEMP_LV_B1,
     &         TEMP_LV_A2,TEMP_LV_B2,
     &         TEMP_LV_A3,TEMP_LV_B3,
     &         ROT_STATUS)
         ENDIF
Csb...

C     Original (incorrect) area integration - for historical comparison

         IF (CME_AreaInt_Orig) THEN
            TEMP_LV_A1=TEMP_LV_A1/AreaIE
            TEMP_LV_A2=TEMP_LV_A2/AreaIE
            TEMP_LV_A3=TEMP_LV_A3/AreaIE
            TEMP_LV_B1=TEMP_LV_B1/AreaIE
            TEMP_LV_B2=TEMP_LV_B2/AreaIE
            TEMP_LV_B3=TEMP_LV_B3/AreaIE
         ENDIF

         MOM_LV_X(NM1)=MOM_LV_X(NM1)+TEMP_LV_A1
         MOM_LV_X(NM2)=MOM_LV_X(NM2)+TEMP_LV_A2
         MOM_LV_X(NM3)=MOM_LV_X(NM3)+TEMP_LV_A3
         MOM_LV_Y(NM1)=MOM_LV_Y(NM1)+TEMP_LV_B1
         MOM_LV_Y(NM2)=MOM_LV_Y(NM2)+TEMP_LV_B2
         MOM_LV_Y(NM3)=MOM_LV_Y(NM3)+TEMP_LV_B3
         IF (trace_node.GT.0) THEN
            IF (NM1.EQ.trace_node.OR.NM2.EQ.trace_node
     &          .OR.NM3.EQ.trace_node) THEN
               DO K=1,3
                  IF (NM(IE,K).NE.trace_node) CYCLE
                  TRADVX=TRADVX
     &                 -NCEle*DT*ADVF(K)*(U1AvgDU1DXA+V1AvgDU1DYA)
                  TRADVY=TRADVY
     &                 -NCEle*DT*ADVF(K)*(U1AvgDV1DXA+V1AvgDV1DYA)
               ENDDO
               TRPX=TRPX-NCEle*DT*GO2*DBTPDXA
               TRPY=TRPY-NCEle*DT*GO2*DBTPDYA
            ENDIF
         ENDIF

      ENDDO



C...  Update the momentum equation LHS coefficients and load vectors at each
C...  node by dividing by the area of all active elements attached to the node
C...  and adding in the lumped terms, bottom friction and boundary conditions

      WSX=0.D0
      WSY=0.D0
      VIDBCPDX=0.D0
      VIDBCPDY=0.D0
C      DispX=0.D0
C      DispY=0.D0
      SPNGCOEF_X = 0.D0
      SPNGCOEF_Y = 0.D0
      DO I=1,NP
         NCI=NODECODE(I)
         IF (I.EQ.trace_node) THEN
            TRTA=TotalArea(I)
            IF (TRTA.EQ.0.D0) TRTA=1.D0
            WRITE(*,'(A,I3,7ES12.4)') ' TRACE mom nc,TA,dU adv,',
     &        NCI, TotalArea(I), TRADVX/TRTA, TRADVY/TRTA
            WRITE(*,'(A,6ES12.4)') ' TRACE   dU p,jump; u1,v1    ',
     &        TRPX/TRTA, TRPY/TRTA, 3.D0*DT*G*jumpX(I)/TRTA,
     &        3.D0*DT*G*jumpY(I)/TRTA, UU1(I), VV1(I)
         ENDIF
         if (DG_CONT) then
            mom_lv_x(i) = mom_lv_x(i) + 3.d0*dt*g*jumpX(i)
            mom_lv_y(i) = mom_lv_y(i) + 3.d0*dt*g*jumpY(i)
C...        Upwinded advection at elevation-specified boundary nodes,
C...        scaled by the divisor applied below (TotalArea, or MJU for
C...        CME_AreaInt_Orig)
            if (UPWW(i).gt.0.d0) then
               TRTA = TotalArea(i)
               IF (CME_AreaInt_Orig) TRTA = MJU(i)
               mom_lv_x(i) = mom_lv_x(i) - dt*TRTA*UPWX(i)/UPWW(i)
               mom_lv_y(i) = mom_lv_y(i) - dt*TRTA*UPWY(i)/UPWW(i)
               IF (I.EQ.trace_node) THEN
                  TRUPX = -dt*UPWX(i)/UPWW(i)
                  TRUPY = -dt*UPWY(i)/UPWW(i)
               ENDIF
            endif
         endif
         IF (I.EQ.trace_node.AND.DG_CONT) THEN
            WRITE(*,'(A,2ES12.4)') ' TRACE   dU upwind adv       ',
     &        TRUPX, TRUPY
         ENDIF
         IF (TotalArea(I).ne.0.d0) THEN
            IF (CME_AreaInt_Corr) THEN       !Correct area integration
               MOM_LV_X(I)=MOM_LV_X(I)/TotalArea(I)
               MOM_LV_Y(I)=MOM_LV_Y(I)/TotalArea(I)
            ENDIF
            IF (CME_AreaInt_Orig) THEN       !Original (incorrect) area integration
               MOM_LV_X(I)=MOM_LV_X(I)/MJU(I)
               MOM_LV_Y(I)=MOM_LV_Y(I)/MJU(I)
            ENDIF
         ENDIF
         IF((NWS.NE.0).OR.(NRS.NE.0)) THEN
            WSX=DTO2*IFWIND*(WSX1(I)/H1(I)+WSX2(I)/H2(I))
            WSY=DTO2*IFWIND*(WSY1(I)/H1(I)+WSY2(I)/H2(I))
            
!.....      DMW 202207 tail off wind forcing in very shallow water
            IF (WINDLIM.eqv..true.) THEN
               CALL windLimiter(H2(I),fwind)
               WSX = fwind*WSX
               WSY = fwind*WSY
            ENDIF

         ENDIF

C......  DW : BEGIN !c absorbing layer
         IF (NO_MET_IN_SPONGE) THEN
           IF ( absorblayer_sigma_mnx(I,1) > 1e-9 ) WSX = 0.D0 
           IF ( absorblayer_sigma_mny(I,1) > 1e-9 ) WSY = 0.D0 
         ENDIF

         IF (MOM_SPONGE) THEN
            SPNGCOEF_X = absorblayer_sigma_mnx(I,1)*sponge_dis_mthd
            SPNGCOEF_Y = absorblayer_sigma_mny(I,1)*sponge_dis_mthd
         END IF
C......  END DW

C        WJP 02.24.2018: Get the cofficients of the matrix
         VCOEFXX = DTO2*(TKM(1,I) + SPNGCOEF_X) 
         VCOEFYY = DTO2*(TKM(2,I) + SPNGCOEF_Y)
C        WJP 05.28.2019: Add the Spherical coordinate correction term 
C        (refer; Kolar et al., 1994, doi:10.1080/00221689409498786)
C        Equation (41) [refer also Eq. (37)]
         CorifA  = CORIF(I) + IFNLCT*TANPHI(I)*UU1(I)

Csb...   For condensed nodes 2022-08-22
C        Remove the normal component of the load vector at the condensed nodes
         IF (LoadCondensedNodes) THEN
            CALL REMOVE_NORMAL_AT_CONDENSEDNODES
     &           (MOM_LV_X(I),MOM_LV_Y(I),I,ROT_STATUS)
            IF (ROT_STATUS.EQ.0) THEN
               CorifA = 0.D0    ! Coriolis force is removed here.
               CALL REMOVE_NORMAL_AT_CONDENSEDNODES ! Surface friction in the channel normal direction is removed.
     &              (WSX,WSY,I,ROT_STATUS)
            ENDIF
         ENDIF
Csb...
         VCOEFXY = DTO2*(TKM(3,I) - CorifA)
         VCOEFYX = DTO2*(TKM(3,I) + CorifA)
         IF (I.EQ.trace_node) THEN
            WRITE(*,'(A,4ES12.4)') ' TRACE   H1,H2; fric dt/2*TK ',
     &        H1(I), H2(I), VCOEFXX, VCOEFYY
            IF ((NWS.NE.0).OR.(NRS.NE.0)) WRITE(*,'(A,2ES12.4)')
     &        ' TRACE   dU wind            ', WSX, WSY
         ENDIF
      
C...     WJP: Use the spatial gradients of the baroclinic pressure
C        gradient and momentum dispersion terms from a 3D ocean model
C         IF (CBaroclinic) THEN
C            VIDBCPDX = DT*VIDBCPDXOH(I)
C            VIDBCPDY = DT*VIDBCPDYOH(I)
C            DispX    = DT*VIDispDXOH(I)
C            DispY    = DT*VIDispDYOH(I)
C         ENDIF

C        WJP 02.24.2018 Get the righthand side momentum 
         MOM_LV_X(I) = NCI*(MOM_LV_X(I)+WSX+(1.D0-VCOEFXX)*UU1(I) 
     &               - VCOEFXY*VV1(I))
         MOM_LV_Y(I) = NCI*(MOM_LV_Y(I)+WSY+(1.D0-VCOEFYY)*VV1(I)
     &               - VCOEFYX*UU1(I))


C...     DW, absorbing layers
         IF (MOM_SPONGE) THEN
           MOM_LV_X(I) = NCI*(MOM_LV_X(I) + 
     &          DTO2*SPNGCOEF_X*(uu2_AbsLayer(I) + uu1_AbsLayer(I)))

           MOM_LV_Y(I) = NCI*(MOM_LV_Y(I) +  
     &          DTO2*SPNGCOEF_Y*(vv2_AbsLayer(I) + vv1_AbsLayer(I)))
         END IF
C...     DW

C        WJP 02.24.2018 Get the lefthand side momentum 
        AUV(1,I) = 1d0 + VCOEFXX*NCI
        AUV(2,I) = 1d0 + VCOEFYY*NCI
        AUV(3,I) = VCOEFXY*NCI
        AUV(4,I) = VCOEFYX*NCI
      END DO

C...  Modify the momentum equations to impose velocity boundary
C...  conditions In each case the equations are manipulated to
C...  maintain the LHS matrix structure of AUV11=AUV22;
C...  AUV12=-AUV21)

      DO J=1,NVELME
         I=ME2GW(J)
         NBDI=NBV(I)
         NCI=NODECODE(NBDI)

C      Specified essential normal flow and free tangential slip
         IF((LBCODEI(I).GE.0).AND.(LBCODEI(I).LE.9)) THEN
            VelNorm=-QN2(I)/H2(NBDI)
            IF (abs(norm2(TKM(:,NBDI))-sqrt(2d0)*TK(NBDI))
     &          .lt.epsilon(H2(NBDI))) THEN
            ! WJP 03.6.2018 In the case of the symmetric matrix..
            ! Should be equivalent to the non-symmetric formula below
            ! but for consistency when testing using this formula helps
            ! to keep the same solution
                MOM_LV_X(NBDI) = (SIII(I)*MOM_LV_X(NBDI)
     &                     - CSII(I)*MOM_LV_Y(NBDI)
     &                     - VelNorm*AUV(3,NBDI))*NCI !Tangential Eqn RHS
                MOM_LV_Y(NBDI) = VelNorm*AUV(1,NBDI)*NCI   !Normal Eqn RHS
                AUV(3,NBDI) = -CSII(I)*AUV(1,NBDI)
                AUV(4,NBDI) = -AUV(3,NBDI)
                AUV(1,NBDI) = SIII(I)*AUV(1,NBDI)
                AUV(2,NBDI) = AUV(1,NBDI)
            ELSE
            ! WJP 02.24.2018 in the case of the non-symmetric matrix
                MOM_LV_X(NBDI) = (SIII(I)*MOM_LV_X(NBDI)
     &                         - CSII(I)*MOM_LV_Y(NBDI)
     &                         )*NCI                      !Tangetial Eqn RHS
                MOM_LV_Y(NBDI) = VelNorm*NCI              !Normal Eqn RHS
                AUV(1,NBDI) = AUV(1,NBDI)*SIII(I) - AUV(4,NBDI)*CSII(I)
                AUV(3,NBDI) = AUV(3,NBDI)*SIII(I) - AUV(2,NBDI)*CSII(I)
                AUV(4,NBDI) = CSII(I)
                AUV(2,NBDI) = SIII(I)
            ENDIF
         ENDIF

C     Specified essential normal flow and no tangential slip

         IF (LBCODEI(I).GE.10.AND.LBCODEI(I).LE.19) THEN
            VelNorm=-QN2(I)/H2(NBDI)
            VelTan=0.D0
            MOM_LV_X(NBDI)=VelTan*NCI !Tangential Eqn RHS
            MOM_LV_Y(NBDI)=VelNorm*NCI !Normal Eqn RHS
            !WJP 02.24.2018 considering the symmetric matrix
            AUV(1,NBDI) = SIII(I)
            AUV(3,NBDI) = -CSII(I) 
            AUV(4,NBDI) = CSII(I)
            AUV(2,NBDI) = SIII(I)
         ENDIF

C     Zero normal velocity gradient using a Galerkin approximation to
C     the normal derivatives. Note: this is fully explicit and therefore
C     the velocity at the boundary is computed entirely from surrounding
C     velocities at the previous time step.

         IF (LBCODEI(I).EQ.41) THEN
            NM1 = NBDI
            ZNGRHS1 = 0.d0     !Zero Norm Grad of U Eqn
            ZNGRHS2 = 0.d0     !Zero Norm Grad of V Eqn
            ZNGLHS  = 0.d0
            NM2 = NeiTab(NBDI,2) !operate on 1st neighbor
            NNFirst = NM2      !save these values until end
            DO N=3,NNeigh(NBDI) !operate on rest of neighbors
               NM3 = NM2       !shift previously computed values
               NM2 = NEITAB(NBDI,N) !select new neighbor to work on
               NEle = NeiTabEle(NBDI,N-2) !element # defined by nodes NM1,NM2,NM3
               NCEle = NCI*NodeCode(NM2)*NodeCode(NM3)*NOFF(NEle)
               IF (NEle.NE.0.AND.NCEle.NE.0) THEN !if element is active, compute contribution
C.....DW
                  SFacAvg = SFacEle(NEle)
                  SFmxAvg = SFMXEle(NEle)
                  SFmyAvg = SFMYEle(NEle)
                  sfdxfac = (1 - IFSFM)*SFacAvg + IFSFM*SFmxAvg ;
                  sfdyfac = (1 - IFSFM)*1.0D0 + IFSFM*SFmyAvg ;
                  FDX1 = FDXE(1,NEle)*sfdxfac ; !c FDX1=(Y(NM2)-Y(NM3))*SFacAvg !b1
                  FDX2 = FDXE(2,NEle)*sfdxfac ; !c FDX2=(Y(NM3)-Y(NM1))*SFacAvg !b2
                  FDX3 = FDXE(3,NEle)*sfdxfac ; !c FDX3=(Y(NM1)-Y(NM2))*SFacAvg !b3
                  FDY1 = FDYE(1,NEle)*sfdyfac ; !c  FDY1=X(NM3)-X(NM2) !a1
                  FDY2 = FDYE(2,NEle)*sfdyfac ; !c  FDY2=X(NM1)-X(NM3) !a2
                  FDY3 = FDYE(3,NEle)*sfdyfac ; !c  FDY3=X(NM2)-X(NM1) !a3
C.....DW
                  ZNGRHS1=ZNGRHS1-(CSII(I)*FDX2+SIII(I)*FDY2)*UU1(NM2)
     &                           -(CSII(I)*FDX3+SIII(I)*FDY3)*UU1(NM3)
                  ZNGRHS2=ZNGRHS2-(CSII(I)*FDX2+SIII(I)*FDY2)*VV1(NM2)
     &                           -(CSII(I)*FDX3+SIII(I)*FDY3)*VV1(NM3)
                  ZNGLHS =ZNGLHS  +  CSII(I)*FDX1+SIII(I)*FDY1
               ENDIF
            END DO
            NM3=NM2          !wrap back to beginning to get final contribution
            NM2=NNFirst
            NEle=NeiTabEle(NBDI,NNeigh(NBDI)-1)
            NCEle=NCI*NodeCode(NM2)*NodeCode(NM3)*NOFF(NELE)
            IF (NEle.NE.0.AND.NCEle.NE.0) THEN
C.....DW
               SFacAvg = SFacEle(NEle)
               SFmxAvg = SFMXEle(NEle)
               SFmyAvg = SFMYEle(NEle)
               sfdxfac = (1 - IFSFM)*SFacAvg + IFSFM*SFmxAvg ;
               sfdyfac = (1 - IFSFM)*1.0D0 + IFSFM*SFmyAvg ;
               FDX1 = FDXE(1,NEle)*sfdxfac ; 
               FDX2 = FDXE(2,NEle)*sfdxfac ;
               FDX3 = FDXE(3,NEle)*sfdxfac ; 
               FDY1 = FDYE(1,NEle)*sfdyfac ; 
               FDY2 = FDYE(2,NEle)*sfdyfac ; 
               FDY3 = FDYE(3,NEle)*sfdyfac ; 
C.....DW
               ZNGRHS1=ZNGRHS1-(CSII(I)*FDX2+SIII(I)*FDY2)*UU1(NM2)
     &                        -(CSII(I)*FDX3+SIII(I)*FDY3)*UU1(NM3)
               ZNGRHS2=ZNGRHS2-(CSII(I)*FDX2+SIII(I)*FDY2)*VV1(NM2)
     &                        -(CSII(I)*FDX3+SIII(I)*FDY3)*VV1(NM3)
               ZNGLHS =ZNGLHS + CSII(I)*FDX1+SIII(I)*FDY1
            ENDIF
            IF (NCI.EQ.0) THEN
               MOM_LV_X(NBDI)=0.d0
               MOM_LV_Y(NBDI)=0.d0
            ELSE
               MOM_LV_X(NBDI)=ZNGRHS1/ZNGLHS
               MOM_LV_Y(NBDI)=ZNGRHS2/ZNGLHS
            ENDIF
            AUV(1,NBDI) = 1.d0
            AUV(2,NBDI) = 1.d0
            AUV(3,NBDI) = 0.d0
            AUV(4,NBDI) = 0.d0
         ENDIF

      ENDDO

C<<.. SECTION FOR VEW1D (=1D channel)   08-11-2022 SB
C.... Nodal equations at IBTYPE=64 VEW boundary nodes and at condensed nodes are
C.... summed up together in the following part. First, the value on the front side,
C.... i.e., the floodplain side, is summed to the back side, i.e., the channel side.
C.... Secondly, the values at the condensed nodes which are most likely on channel
C.... beds are summed together. Notice that by this second step the nodes on channel
C.... bed hold the sum of all the values on the floodplain side and the grouped 
C.... condensed nodes. And then finally, the value on the backside, i.e. on the
C.... channel bed, is copied to the front side, i.e., the floodplain side. Through
C.... this procedure, the values at the floodplain nodes and (condensed) channel nodes
C.... have the same values on both sides of the equations.
C 
C     

C     VEW: Sum front side values to back side
      IF((NFLUXIB64_GBL.GT.0).AND.(ILUMP.NE.0)) THEN
         flgNodesMultipliedByTotalArea(:) = 0  ! Initialize flags for nodes multiplied by total areas

         I = 0                         
         DO K = 1, NBOU
            SELECT CASE(LBCODEI(I+1))
               CASE(64)
               DO J = 1,NVELL(K)
                  I = I + 1
                  IF(ISSUBMERGED64(I).NE.0) THEN
                     NNBB1=NBV(I)     ! GLOBAL NODE NUMBER ON THIS SIDE OF BARRIER
                     NNBB2=IBCONN(I)  ! GLOBAL NODE NUMBER ON OPPOSITE SIDE OF BARRIER
                      IF(LoadCondensedNodes.AND.
     &                CONDENSEDNODES(NNBB1,1).NE.0) THEN
                         NNBB2=NBV(I)     ! FLIP NNBB1 and NNBB2 IF NNBB1 BELONGS
                         NNBB1=IBCONN(I)  ! TO A CONDENSED NODE GROUP.
                      ENDIF
              
                     IF(NODECODE(NNBB1).NE.0.AND.NODECODE(NNBB2).NE.0) THEN
                        IF ((flgNodesMultipliedByTotalArea(NNBB1).eq.0).and.
     &                      (TotalArea(NNBB1).ne.0.d0)) THEN
                           IF (CME_AreaInt_Corr) THEN       !Correct area integration
                              TotalArea1 = TotalArea(NNBB1)
                           ENDIF
                           IF (CME_AreaInt_Orig) THEN       !Original (incorrect) area integration
                              TotalArea1 = MJU(NNBB1)
                           ENDIF
                        ELSE
                           TotalArea1 = 1.D0
                        ENDIF
                        IF ((flgNodesMultipliedByTotalArea(NNBB2).eq.0).and.
     &                      (TotalArea(NNBB2).ne.0.d0)) THEN
                           IF (CME_AreaInt_Corr) THEN       !Correct area integration
                              TotalArea2 = TotalArea(NNBB2)
                           ENDIF
                           IF (CME_AreaInt_Orig) THEN       !Original (incorrect) area integration
                              TotalArea2 = MJU(NNBB2)
                           ENDIF
                        ELSE
                           TotalArea2 = 1.D0
                        ENDIF

                        AUV(1,NNBB2) = TotalArea1*AUV(1,NNBB1) + TotalArea2*AUV(1,NNBB2)
                        AUV(2,NNBB2) = TotalArea1*AUV(2,NNBB1) + TotalArea2*AUV(2,NNBB2)
                        AUV(3,NNBB2) = TotalArea1*AUV(3,NNBB1) + TotalArea2*AUV(3,NNBB2)
                        AUV(4,NNBB2) = TotalArea1*AUV(4,NNBB1) + TotalArea2*AUV(4,NNBB2)

                        MOM_LV_X(NNBB2) =
     &                       TotalArea1*MOM_LV_X(NNBB1) + TotalArea2*MOM_LV_X(NNBB2)
                        MOM_LV_Y(NNBB2) =
     &                       TotalArea1*MOM_LV_Y(NNBB1) + TotalArea2*MOM_LV_Y(NNBB2)

                        AUV(1,NNBB1) = 0.D0    ! Set zero to avoid duplicated additions
                        AUV(2,NNBB1) = 0.D0    !
                        AUV(3,NNBB1) = 0.D0    !
                        AUV(4,NNBB1) = 0.D0    !
                        MOM_LV_X(NNBB1) = 0.D0 !
                        MOM_LV_Y(NNBB1) = 0.D0 !
                        
                        flgNodesMultipliedByTotalArea(NNBB1) = 1
                        flgNodesMultipliedByTotalArea(NNBB2) = 1
                     ENDIF
                  ENDIF
               ENDDO
               I = I + NVELL(K)
               CASE(4,24,5,25)
               I = I + NVELL(K)*2
               CASE DEFAULT
               I = I + NVELL(K)
            END SELECT    
         ENDDO 
      ENDIF

C.... CONDENSED NODES: Summing up the values at condensed nodes
C.... Only wet members (NODECODE.NE.0) take part, as in the GWCE.
      IF((LoadCondensedNodes).AND.(ILump.NE.0)) THEN
         DO K=1,NListCondensedNodes
            IF(ListCondensedNodes(K,1)==0) CYCLE
            ! 1) Sum the area-weighted LHS & RHS of the wet members
            NWETCN = 0
            A1CN = 0.D0
            A2CN = 0.D0
            A3CN = 0.D0
            A4CN = 0.D0
            MXCN = 0.D0
            MYCN = 0.D0
            DO L=1,NNodesListCondensedNodes(K)
               J = ListCondensedNodes(K,L)
               IF(NODECODE(J).EQ.0) CYCLE
               NWETCN = NWETCN + 1
               IF ((flgNodesMultipliedByTotalArea(J).eq.0).and.
     &            (TotalArea(J).ne.0.d0)) THEN
                  IF (CME_AreaInt_Corr) THEN       !Correct area integration
                     TotalArea1 = TotalArea(J)
                  ENDIF
                  IF (CME_AreaInt_Orig) THEN       !Original (incorrect) area integration
                     TotalArea1 = MJU(J)
                  ENDIF
               ELSE
                  TotalArea1 = 1.D0
               ENDIF
               A1CN = A1CN + TotalArea1*AUV(1,J)
               A2CN = A2CN + TotalArea1*AUV(2,J)
               A3CN = A3CN + TotalArea1*AUV(3,J)
               A4CN = A4CN + TotalArea1*AUV(4,J)
               MXCN = MXCN + TotalArea1*MOM_LV_X(J)
               MYCN = MYCN + TotalArea1*MOM_LV_Y(J)
            ENDDO
            IF(NWETCN.EQ.0) CYCLE
            ! 2) Distribute them to the wet members
            DO L=1,NNodesListCondensedNodes(K)
               J = ListCondensedNodes(K,L)
               IF(NODECODE(J).EQ.0) CYCLE
               AUV(1,J) = A1CN
               AUV(2,J) = A2CN
               AUV(3,J) = A3CN
               AUV(4,J) = A4CN
               MOM_LV_X(J) = MXCN
               MOM_LV_Y(J) = MYCN
            ENDDO
         ENDDO
      ENDIF

#ifdef CMPI
      IF ((NFLUXIB64_GBL.GT.0.OR.LoadCondensedNodes)
     &    .AND.(ILump.NE.0)) THEN
         CALL UPDATEM4R(AUV)
         CALL UPDATER(MOM_LV_X,MOM_LV_Y,DUMY1,2)
      ENDIF
#endif            

C     VEW: Copy values from back side to front side
      IF((NFLUXIB64_GBL.GT.0).AND.(ILUMP.NE.0)) THEN
         I = 0                         
         DO K = 1, NBOU
            SELECT CASE(LBCODEI(I+1))
                CASE(64)
                    DO J = 1,NVELL(K)
                        I = I + 1
                        IF(ISSUBMERGED64(I).NE.0) THEN
                           NNBB1=NBV(I)     ! GLOBAL NODE NUMBER ON THIS SIDE OF BARRIER
                           NNBB2=IBCONN(I)  ! GLOBAL NODE NUMBER ON OPPOSITE SIDE OF BARRIER
                           IF(LoadCondensedNodes.AND.
     &                CONDENSEDNODES(NNBB1,1).NE.0) THEN
                              NNBB2=NBV(I)     ! FLIP NNBB1 and NNBB2 IF NNBB1 BELONGS
                              NNBB1=IBCONN(I)  ! TO A CONDENSED NODE GROUP.
                           ENDIF
                           IF(NODECODE(NNBB1).NE.0.AND.NODECODE(NNBB2).NE.0) THEN
                              AUV(1,NNBB1) = AUV(1,NNBB2)
                              AUV(2,NNBB1) = AUV(2,NNBB2)
                              AUV(3,NNBB1) = AUV(3,NNBB2)
                              AUV(4,NNBB1) = AUV(4,NNBB2)
                              MOM_LV_X(NNBB1) = MOM_LV_X(NNBB2)
                              MOM_LV_Y(NNBB1) = MOM_LV_Y(NNBB2)
                           ENDIF
                        ENDIF
                     ENDDO
                     I = I + NVELL(K)
                  CASE(4,24,5,25)
                     I = I + NVELL(K)*2
                  CASE DEFAULT
                     I = I + NVELL(K)
            END SELECT    
         ENDDO 
      ENDIF


C...
C...  SOLVE FOR VELOCITY AT NEW LEVEL  (s+1)
C...

C.....Note: This includes the comparison between MJU and NODELE to
C.....determine if the node is an interface node.  If MJU < NODELE the
C.....velocity can be zeroed out to obtain an essential zero velocity at
C.....interface nodes.

      DO I = 1,NP
         ! WJP 02.24.2018 Performing the final solve
         DDU    = AUV(1,I)*AUV(2,I)-AUV(3,I)*AUV(4,I)
         UU2(I) = (MOM_LV_X(I)*AUV(2,I)-MOM_LV_Y(I)*AUV(3,I))/DDU
         VV2(I) = (MOM_LV_Y(I)*AUV(1,I)-MOM_LV_X(I)*AUV(4,I))/DDU
         IF (I.EQ.trace_node) WRITE(*,'(A,2ES12.4)')
     &      ' TRACE   u2,v2              ', UU2(I), VV2(I)

c        IF(MJU(I).NE.NODELE(I)) THEN !uncomment for essential
c           UBAR2(I)=0.D0    !no slip and normal flux
c           VBAR2(I)=0.D0    !on wet/dry interface nodes
c        ENDIF
      END DO

      if (subdomainOn.and.enforceBN.eq.1) call enforceUVcb() ! NCSU Subdomain
      if (subdomainOn.and.enforceBN.eq.2) call enforceUVob() ! NCSU Subdomain

C....... DW
      CALL SWITCH_ELTAB_PERBC( IDIREC = 2 ) ; 
      CALL UPDATE_U_PERSLNODES() ; 
C....... DW

C...
C...  Impose a zero normal velocity gradient based on interpolating the
C...  velocity at a fictitious point in the interior of the domain,
C...  normal to a specified boundary node and setting the boundary
C...  velocity equal to the interpolated value at the fictitious point.
C...  Provided the fictitious point does not lie in an element that
C...  contains a boundary point, this is an entirely implicit
C...  calculation.
C...
      IF (NFLUXGBC.EQ.1) THEN
         DO J = 1,NVELME
            I = ME2GW(J)
            NBDI = NBV(I)
            IF (LBCODEI(I).EQ.40) THEN
               NM1=NM(NEleZNG(I),1)
               NM2=NM(NEleZNG(I),2)
               NM3=NM(NEleZNG(I),3)
               NC1=NODECODE(NM1)
               NC2=NODECODE(NM2)
               NC3=NODECODE(NM3)
               NCEle=NC1*NC2*NC3*NOFF(NEleZNG(I))
               UU2(NBDI)=NCEle*(UU2(NM1)*ZNGIF1(I)+UU2(NM2)*ZNGIF2(I)
     &                                            +UU2(NM3)*ZNGIF3(I))
               VV2(NBDI)=NCEle*(VV2(NM1)*ZNGIF1(I)+VV2(NM2)*ZNGIF2(I)
     &                                            +VV2(NM3)*ZNGIF3(I))
            ENDIF
         ENDDO
      ENDIF

C...  Compute fluxes

      DO I=1,NP
         QX2(I) = UU2(I)*H2(I)
         QY2(I) = VV2(I)*H2(I)
      ENDDO

      RETURN
C*******************************************************************************
      CONTAINS
C     DW 
          SUBROUTINE UPDATE_U_PERSLNODES()
          IMPLICIT NONE
          
          INTEGER:: I, I1, I2

          IF ( NPERSEG > 0 ) THEN
C     Update values of slave node ! 
             DO I = 1, NNPERBC
                I1 = IPERCONN(I,1) ; 
                I2 = IPERCONN(I,2) ;
                
                UU2(I2)=UU2(I1) ; 
                VV2(I2)=VV2(I1) ;
             END DO
          END IF 
          
          RETURN ;
          END SUBROUTINE UPDATE_U_PERSLNODES
C     END DW
C*******************************************************************************
      END SUBROUTINE MOM_EQS_NEW_NC
C*******************************************************************************



C*******************************************************************************
C                                                                              *
C   Subroutine to compute the flux/unit width and from that the velocity using *
C   2DDI conservative momentum equation formulations version 1 or 2.           *
C                                                                              *
C   Options are provided for either the correct area integration or the        *
C   original incorrect area integration.                                       *
C                                                                              *
C   Options are provided to use either flux or velocity based lateral          *
C   viscosity.                                                                 *
C                                                                              *
C   This subroutine follows the naming convention and formulation in the new   *
C   ADCIRC theory report.                                                      *
C                                                                              *
C                            r.l.  06/22/2005                                  *
C*******************************************************************************

      SUBROUTINE Mom_Eqs_New_Conserv()
C
      use dg, only : ze_nodal
      USE GLOBAL, only: NWS, CTIP, PR2, PR1, TIP1, TIP2, CME_NEW_C1, DT,
     & CME_NEW_C2, CME_LS_IBPSQ, CME_LS_IBPV, CME_LS_IBPSV, CME_LS_IBPQ,
     & IFNLCT, MOM_LV_X, MOM_LV_Y, TKM, CORIF, VIDBCPDXOH, VIDBCPDYOH,
     & NRS, IFWIND, WSX1, WSY1, WSX2, WSY2, QX2, QY2, QN2, UU2, VV2,
     & CME_AREAINT_ORIG, CME_AREAINT_CORR, ETA1, ETA2, QX1, QY1, UU1,
     & VV1, IFNLFA, CSMAG_EH, SMAG_COMP_FLAG, SMAG_UPPER_LIM, NOFF, 
     & SMAG_LOWER_LIM, NODECODE, VIDISPDXOH, VIDISPDYOH, IFSFM, 
     & CBaroclinic, CAliDisp, windlim, H1, H2
      USE dg_control, ONLY : dg_cont
      USE MESH, ONLY : NE, NP, NM, DP, X, Y, AREAS, TotalArea, MJU,
     &   NEITAB, NEITABELE, NNEIGH, FDXE, FDYE,
     &   SFacEle, SFMYEle, SFMXEle, TANPHI   
      USE BOUNDARIES, ONLY : NFLUXGBC, NVELME, ME2GW, NBV, LBCODEI, 
     &   CSII, SIII, NEleZNG, ZNGIF1, ZNGIF2, ZNGIF3
      USE NodalAttributes, ONLY: EVM,LoadAdvectionState,advectlocal
      USE WIND, ONLY: windLimiter
      USE ADC_CONSTANTS, ONLY: Cs2, Ad, Bd, G
      use mod_logging, only: t_log_scope, init_log_scope
!JLW: add subgrd additions
      USE subgrid, ONLY: subgrid_level0, subgrid_level1
     &   , wetFracVertETA2, subgridVertList
     &   , gridDepthVertETA2
     &   , gridDepthVertETA1
     &   , cadvVertETA2
       
      IMPLICIT NONE

      INTEGER IE, I, J, N                           !local loop counters
      INTEGER  NM1, NM2, NM3
      INTEGER NC1, NC2, NC3, NCEle, NCI
      INTEGER NBDI
      INTEGER NNFirst

      REAL(8) BTP1N1, BTP1N2, BTP1N3, BTP2N1, BTP2N2, BTP2N3
      REAL(8) DBTPDXA, DBTPDYA
      REAL(8) DDU
      REAL(8) DU1DX, DU1DY, DV1DX, DV1DY
      REAL(8) DU1DX2A, DU1DY2A, DV1DX2A, DV1DY2A
      REAL(8) DQX1DX, DQX1DY, DQY1DX, DQY1DY
      REAL(8) DQX1DX2A, DQX1DY2A, DQY1DX2A, DQY1DY2A
      REAL(8) DU1QX1DXA, DV1QX1DYA, DU1QY1DXA, DV1QY1DYA
      REAL(8) EVMH1N1, EVMH1N2, EVMH1N3, EVMEle, EVMSmag
      REAL(8) H1N1, H1N2, H1N3, H1Avg, GH1Avg
      REAL(8) H2N1, H2N2, H2N3, H2Avg, GH2Avg, H2s
      REAL(8) LSXXN1, LSXXN2, LSXXN3
      REAL(8) LSXYN1, LSXYN2, LSXYN3
      REAL(8) LSYXN1, LSYXN2, LSYXN3
      REAL(8) LSYYN1, LSYYN2, LSYYN3
      REAL(8) QTan
      REAL(8) QX1N1, QX1N2, QX1N3, QX1Avg, QX1DU1DXA, QX1DV1DYA
      REAL(8) QY1N1, QY1N2, QY1N3, QY1Avg, QY1DU1DXA, QY1DV1DYA
      REAL(8) SFacAvg, SFmxAvg, SFmyAvg, sfdxfac, sfdyfac 
      REAL(8) TEMP_LV_A1, TEMP_LV_A2, TEMP_LV_A3
      REAL(8) TEMP_LV_B1, TEMP_LV_B2, TEMP_LV_B3
      REAL(8) U1N1, U1N2, U1N3, U1Avg, U1DQX1DXA, U1DQY1DXA
      REAL(8) V1N1, V1N2, V1N3, V1Avg, V1DQX1DYA, V1DQY1DYA
      REAL(8) :: VCOEFXX, VCOEFYY, VCOEFXY, VCOEFYX
      REAL(8) VIDBCPDX, VIDBCPDY
      REAL(8) WSX, WSY, fwind
      REAL(8) ZNGLHS,ZNGRHS1,ZNGRHS2
      REAL(8) DispX, DispY, CorifA

      REAL(8) AREAIE, AREAIE2
      REAL(8) FDX1, FDX2, FDX3, FDY1, FDY2, FDY3
      INTEGER :: nele
      REAL(8) :: Ma2, Cfac 
!JLW: adding a couple of variables needed
      REAL(8) :: HGAvg2, CADV1, CADV2, CADV3

      LOG_SCOPE_TRACED("mom_eqs_new_conserv", TIMESTEP_TRACING)

C...
C...  UPDATE LOAD VECTOR MOM_LV_X(I) AND MOM_LV_Y(I)
C...  NOTE: MOM_LV_X, MOM_LV_Y AND AUV ARE ZEROED OUT AT THE TOP OF
C...        THE TIME STEPPING LOOP.

C.....FIRST TREAT THE NON-LUMPED PART OF THE EQUATIONS.

      ELE_LOOP: DO IE=1,NE

C...  SET NODAL VALUES FOR EACH ELEMENT


Corbitt 120322: Localized Advection
         IF (LoadAdvectionState) CALL ADVECTLOCAL(IE)

         NM1=NM(IE,1)
         NM2=NM(IE,2)
         NM3=NM(IE,3)
         NC1=NODECODE(NM1)
         NC2=NODECODE(NM2)
         NC3=NODECODE(NM3)
         NCELE=NC1*NC2*NC3*NOFF(IE)
         U1N1=UU1(NM1)
         U1N2=UU1(NM2)
         U1N3=UU1(NM3)
         V1N1=VV1(NM1)
         V1N2=VV1(NM2)
         V1N3=VV1(NM3)

!JLW: add subgrid lookup
         IF(subgrid_level0)THEN
            H1N1 = gridDepthVertETA1(NM1)
            H1N2 = gridDepthVertETA1(NM2)
            H1N3 = gridDepthVertETA1(NM3)
            H2N1 = gridDepthVertETA2(NM1)
            H2N2 = gridDepthVertETA2(NM2)
            H2N3 = gridDepthVertETA2(NM3)
            IF(subgrid_level1)THEN
               CADV1 = cadvVertETA2(NM1)
               CADV2 = cadvVertETA2(NM2)
               CADV3 = cadvVertETA2(NM3)
            ENDIF
         ELSE
            NCELE=NC1*NC2*NC3*NOFF(IE)
            H1N1=H1(NM1)
            H1N2=H1(NM2)
            H1N3=H1(NM3)
            H2N1=H2(NM1)
            H2N2=H2(NM2)
            H2N3=H2(NM3)
         ENDIF

         if (dg_cont) then
            H1N1=ze_nodal(1,IE,1) + dp(nm1)
            H1N2=ze_nodal(2,IE,1) + dp(nm2)
            H1N3=ze_nodal(3,IE,1) + dp(nm3)
            H2N1=ze_nodal(1,IE,2) + dp(nm1)
            H2N2=ze_nodal(2,IE,2) + dp(nm2)
            H2N3=ze_nodal(3,IE,2) + dp(nm3)
         endif

         QX1N1=QX1(NM1)
         QX1N2=QX1(NM2)
         QX1N3=QX1(NM3)
         QY1N1=QY1(NM1)
         QY1N2=QY1(NM2)
         QY1N3=QY1(NM3)
         SFacAvg= SFacEle(IE)
C..... BEG DW/WJP
         SFmxAvg= SFMXEle(IE) ; 
         SFmyAvg= SFMYEle(IE) ; 
         sfdxfac = (1 - IFSFM)*SFacAvg + IFSFM*SFmxAvg ;
         sfdyfac = (1 - IFSFM)*1.0D0 + IFSFM*SFmyAvg ;
C..... END DW/WJP

         AreaIE2 = Areas(IE)
         AreaIE  = 0.5d0*AreaIE2
C..... DW
         FDX1 = FDXE(1,IE)*sfdxfac ; !c FDX1=(Y(NM2)-Y(NM3))*MX !b1*mx
         FDX2 = FDXE(2,IE)*sfdxfac ; !c FDX2=(Y(NM3)-Y(NM1))*MX !b2*mx
         FDX3 = FDXE(3,IE)*sfdxfac ; !c FDX3=(Y(NM1)-Y(NM2))*MX !b3*mx
         FDY1 = FDYE(1,IE)*sfdyfac ; !c FDY1=(X(NM3)-X(NM2))*MY !a1*my
         FDY2 = FDYE(2,IE)*sfdyfac ; !c FDY2=(X(NM1)-X(NM3))*MY !a2*my
         FDY3 = FDYE(3,IE)*sfdyfac ; !c FDY3=(X(NM2)-X(NM1))*MY !a3*my         

C...  Compute element averaged quantities

         H1Avg = (H1N1+H1N2+H1N3)/3.d0
         H2Avg = (H2N1+H2N2+H2N3)/3.d0

         DQX1DX2A=QX1N1*FDX1+QX1N2*FDX2+QX1N3*FDX3
         DQX1DY2A=QX1N1*FDY1+QX1N2*FDY2+QX1N3*FDY3
         DQY1DX2A=QY1N1*FDX1+QY1N2*FDX2+QY1N3*FDX3
         DQY1DY2A=QY1N1*FDY1+QY1N2*FDY2+QY1N3*FDY3

         DU1DX2A=U1N1*FDX1+U1N2*FDX2+U1N3*FDX3
         DU1DY2A=U1N1*FDY1+U1N2*FDY2+U1N3*FDY3
         DV1DX2A=V1N1*FDX1+V1N2*FDX2+V1N3*FDX3
         DV1DY2A=V1N1*FDY1+V1N2*FDY2+V1N3*FDY3

         EVMEle=(EVM(NM1)+EVM(NM2)+EVM(NM3))/3.d0 
         !If using Smagorinski vertically-integrated lateral stress coefficient         
         IF (CSmag_Eh.or.Smag_Comp_Flag) THEN  
            EVMSmag=0.5d0*EVMEle*
     &             sqrt((DU1DX2A-DV1DY2A)*(DU1DX2A-DV1DY2A)
     &                 +(DU1DY2A+DV1DX2A)*(DU1DY2A+DV1DX2A))
            !tcm v52.30.01 added test for limits
            IF (Smag_Comp_Flag) then
               IF (EVMSmag .gt. SMAG_UPPER_LIM) EVMSmag = SMAG_UPPER_LIM
               IF (EVMSmag .lt. SMAG_LOWER_LIM) EVMSmag = SMAG_LOWER_LIM
            ENDIF
            EVMEle=EVMSmag
         ENDIF

C...  Compute terms associated with the barotropic pressure

         BTP1N1=ETA1(NM1)
         BTP2N1=ETA2(NM1)
         BTP1N2=ETA1(NM2)
         BTP2N2=ETA2(NM2)
         BTP1N3=ETA1(NM3)
         BTP2N3=ETA2(NM3)

         IF (DG_Cont) THEN
            BTP1N1=ze_nodal(1,IE,1)
            BTP2N1=ze_nodal(1,IE,2)
            BTP1N2=ze_nodal(2,IE,1)
            BTP2N2=ze_nodal(2,IE,2)
            BTP1N3=ze_nodal(3,IE,1)
            BTP2N3=ze_nodal(3,IE,2)

         ENDIF


C.......If using atm pressure add it into the barotropic pressure

         IF (NWS.NE.0) THEN
            BTP1N1=BTP1N1+PR1(NM1)
            BTP2N1=BTP2N1+PR2(NM1)
            BTP1N2=BTP1N2+PR1(NM2)
            BTP2N2=BTP2N2+PR2(NM2)
            BTP1N3=BTP1N3+PR1(NM3)
            BTP2N3=BTP2N3+PR2(NM3)
         ENDIF

C.......If using tidal potential terms, add these into the barotropic pressure

         IF (CTIP) THEN
            BTP1N1=BTP1N1-TIP1(NM1)
            BTP2N1=BTP2N1-TIP2(NM1)
            BTP1N2=BTP1N2-TIP1(NM2)
            BTP2N2=BTP2N2-TIP2(NM2)
            BTP1N3=BTP1N3-TIP1(NM3)
            BTP2N3=BTP2N3-TIP2(NM3)
         ENDIF

         GH1Avg = GO2*H1Avg
         GH2Avg = GO2*H2Avg

C...  Compute the element avg depth x barotropic pressure gradient x area for the element
C.... WJP: For the new dispersion relation
         IF (CAliDisp) THEN
            ! time 1
            Ma2    = G*H1avg/Cs2
            Cfac   = (1.0D0 - 0.25D0*Ma2 - Ad*H1Avg**Bd)**2
            GH1Avg = Cfac*GH1Avg
            ! time 2
            Ma2    = G*H2avg/Cs2
            Cfac   = (1.0D0 - 0.25D0*Ma2 - Ad*H2Avg**Bd)**2
            GH2Avg = Cfac*GH2Avg
         ENDIF

         DBTPDXA=(GH1Avg*(BTP1N1*FDX1+BTP1N2*FDX2+BTP1N3*FDX3)
     &           +GH2Avg*(BTP2N1*FDX1+BTP2N2*FDX2+BTP2N3*FDX3))*0.5d0
         DBTPDYA=(GH1Avg*(BTP1N1*FDY1+BTP1N2*FDY2+BTP1N3*FDY3)
     &           +GH2Avg*(BTP2N1*FDY1+BTP2N2*FDY2+BTP2N3*FDY3))*0.5d0

C...  Compute the advective term gradients for the element version 1

         IF (CME_New_C1) THEN
!JLW: add correction to advection
            IF(subgrid_level1)THEN
               DU1QX1DXA=(CADV1*U1N1*QX1N1*FDX1+CADV2*U1N2*QX1N2*FDX2
     &            +CADV3*U1N3*QX1N3*FDX3)*0.5d0
               DV1QX1DYA=(CADV1*V1N1*QX1N1*FDY1+CADV2*V1N2*QX1N2*FDY2
     &            +CADV3*V1N3*QX1N3*FDY3)*0.5d0
               DU1QY1DXA=(CADV1*U1N1*QY1N1*FDX1+CADV2*U1N2*QY1N2*FDX2
     &            +CADV3*U1N3*QY1N3*FDX3)*0.5d0
               DV1QY1DYA=(CADV1*V1N1*QY1N1*FDY1+CADV2*V1N2*QY1N2*FDY2
     &            +CADV3*V1N3*QY1N3*FDY3)*0.5d0
            ELSE
               DU1QX1DXA=(U1N1*QX1N1*FDX1+U1N2*QX1N2*FDX2
     &            +U1N3*QX1N3*FDX3)*0.5d0
               DV1QX1DYA=(V1N1*QX1N1*FDY1+V1N2*QX1N2*FDY2
     &            +V1N3*QX1N3*FDY3)*0.5d0
               DU1QY1DXA=(U1N1*QY1N1*FDX1+U1N2*QY1N2*FDX2
     &            +U1N3*QY1N3*FDX3)*0.5d0
               DV1QY1DYA=(V1N1*QY1N1*FDY1+V1N2*QY1N2*FDY2
     &            +V1N3*QY1N3*FDY3)*0.5d0
            ENDIF
         ENDIF

C...  Compute the advective term gradients for the element version 2

         IF (CME_New_C2) THEN
            U1Avg =(U1N1+U1N2+U1N3)/3.d0
            V1Avg =(V1N1+V1N2+V1N3)/3.d0
            QX1Avg=(QX1N1+QX1N2+QX1N3)/3.d0
            QY1Avg=(QY1N1+QY1N2+QY1N3)/3.d0
            U1DQX1DXA=U1Avg *DQX1DX2A/2.d0
            QX1DU1DXA=QX1Avg*DU1DX2A/2.d0
            V1DQX1DYA=V1Avg *DQX1DY2A/2.d0
            QX1DV1DYA=QX1Avg*DV1DY2A/2.d0
            U1DQY1DXA=U1Avg *DQY1DX2A/2.d0
            QY1DU1DXA=QY1Avg*DU1DX2A/2.d0
            V1DQY1DYA=V1Avg *DQY1DY2A/2.d0
            QY1DV1DYA=QY1Avg*DV1DY2A/2.d0
            DU1QX1DXA=U1DQX1DXA+QX1DU1DXA
            DV1QX1DYA=V1DQX1DYA+QX1DV1DYA
            DU1QY1DXA=U1DQY1DXA+QY1DU1DXA
            DV1QY1DYA=V1DQY1DYA+QY1DV1DYA
         ENDIF

C...  Compute the lateral viscous terms for the element (flux formulation)

         IF (CME_LS_IBPQ) THEN
            DQX1DX=DQX1DX2A/AreaIE2
            DQX1DY=DQX1DY2A/AreaIE2
            DQY1DX=DQY1DX2A/AreaIE2
            DQY1DY=DQY1DY2A/AreaIE2
            LSXXN1=EVMEle*DQX1DX
            LSXXN2=LSXXN1
            LSXXN3=LSXXN1
            LSXYN1=EVMEle*DQX1DY
            LSXYN2=LSXYN1
            LSXYN3=LSXYN1
            LSYXN1=EVMEle*DQY1DX
            LSYXN2=LSYXN1
            LSYXN3=LSYXN1
            LSYYN1=EVMEle*DQY1DY
            LSYYN2=LSYYN1
            LSYYN3=LSYYN1
         ENDIF

C...  Compute the lateral viscous terms for the element (symmetric flux formulation)

         IF (CME_LS_IBPSQ) THEN
            DQX1DX=DQX1DX2A/AreaIE2
            DQX1DY=DQX1DY2A/AreaIE2
            DQY1DX=DQY1DX2A/AreaIE2
            DQY1DY=DQY1DY2A/AreaIE2
            LSXXN1=EVMEle*DQX1DX
            LSXXN2=LSXXN1
            LSXXN3=LSXXN1
            LSXYN1=0.5d0*EVMEle*(DQX1DY+DQY1DX)
            LSXYN2=LSXYN1
            LSXYN3=LSXYN1
            LSYXN1=LSXYN1
            LSYXN2=LSXYN2
            LSYXN3=LSXYN3
            LSYYN1=EVMEle*DQY1DY
            LSYYN2=LSYYN1
            LSYYN3=LSYYN1
         ENDIF

C...  Compute the lateral viscous terms for the element (velocity formulation)

         IF (CME_LS_IBPV) THEN
            DU1DX=DU1DX2A/AreaIE2
            DU1DY=DU1DY2A/AreaIE2
            DV1DX=DV1DX2A/AreaIE2
            DV1DY=DV1DY2A/AreaIE2
            EVMH1N1=EVMEle*H1N1
            EVMH1N2=EVMEle*H1N2
            EVMH1N3=EVMEle*H1N3
            LSXXN1=EVMH1N1*DU1DX
            LSXXN2=EVMH1N2*DU1DX
            LSXXN3=EVMH1N3*DU1DX
            LSXYN1=EVMH1N1*DU1DY
            LSXYN2=EVMH1N2*DU1DY
            LSXYN3=EVMH1N3*DU1DY
            LSYXN1=EVMH1N1*DV1DX
            LSYXN2=EVMH1N2*DV1DX
            LSYXN3=EVMH1N3*DV1DX
            LSYYN1=EVMH1N1*DV1DY
            LSYYN2=EVMH1N2*DV1DY
            LSYYN3=EVMH1N3*DV1DY
         ENDIF

C...  Compute the lateral viscous terms for the element (symmetric velocity formulation)

         IF (CME_LS_IBPSV) THEN
            DU1DX=DU1DX2A/AreaIE2
            DU1DY=DU1DY2A/AreaIE2
            DV1DX=DV1DX2A/AreaIE2
            DV1DY=DV1DY2A/AreaIE2
            EVMH1N1=EVMEle*H1N1
            EVMH1N2=EVMEle*H1N2
            EVMH1N3=EVMEle*H1N3
            LSXXN1=EVMH1N1*DU1DX
            LSXXN2=EVMH1N2*DU1DX
            LSXXN3=EVMH1N3*DU1DX
            LSXYN1=0.5d0*EVMH1N1*(DU1DY+DV1DX)
            LSXYN2=0.5d0*EVMH1N2*(DU1DY+DV1DX)
            LSXYN3=0.5d0*EVMH1N3*(DU1DY+DV1DX)
            LSYXN1=LSXYN1
            LSYXN2=LSXYN2
            LSYXN3=LSXYN3
            LSYYN1=EVMH1N1*DV1DY
            LSYYN2=EVMH1N2*DV1DY
            LSYYN3=EVMH1N3*DV1DY
         ENDIF

C
C...  LOAD NON-LUMPED ELEMENTAL COMPONENTS FOR X-MOMENTUM EQUATION INTO
C...  TEMP_LV_A VECTOR FOR NODE NM1

         TEMP_LV_A1=NCELE*DT*(
C...  ADVECTIVE TERMS
     &             -IFNLCT*(DU1QX1DXA+DV1QX1DYA)
C...  BAROTROPIC PRESSURE GRADIENT
     &             -DBTPDXA
C...  LATERAL VISCOUS TERMS
     &             -1.5d0*(LSXXN1*FDX1+LSXYN1*FDY1)
     &             +AreaIE*TANPHI(NM1)*(LSXYN1+LSYXN1)
C...  STILL NEED TO DIVIDE BY TOTAL AREA AROUND A NODE
     &             )

C...
C...  LOAD NON-LUMPED ELEMENTAL COMPONENTS FOR X-MOMENTUM EQUATION INTO
C...  TEMP_LV_A VECTOR FOR NODE NM2
C...
         TEMP_LV_A2=NCELE*DT*(
C...  ADVECTIVE TERMS
     &             -IFNLCT*(DU1QX1DXA+DV1QX1DYA)
C...  BAROTROPIC PRESSURE GRADIENT
     &             -DBTPDXA
C...  LATERAL VISCOUS TERMS
     &             -1.5d0*(LSXXN2*FDX2+LSXYN2*FDY2)
     &             +AreaIE*TANPHI(NM2)*(LSXYN2+LSYXN2)
C...  STILL NEED TO DIVIDE BY TOTAL AREA AROUND A NODE
     &             )

C...
C...  LOAD NON-LUMPED ELEMENTAL COMPONENTS FOR X-MOMENTUM EQUATION INTO
C...  TEMP_LV_A VECTOR FOR NODE NM3
C...
         TEMP_LV_A3=NCELE*DT*(
C...  ADVECTIVE TERMS
     &             -IFNLCT*(DU1QX1DXA+DV1QX1DYA)
C...  BAROTROPIC PRESSURE GRADIENT
     &             -DBTPDXA
C...  LATERAL VISCOUS TERMS
     &             -1.5d0*(LSXXN3*FDX3+LSXYN3*FDY3)
     &             +AreaIE*TANPHI(NM3)*(LSXYN3+LSYXN3)
C...  STILL NEED TO DIVIDE BY TOTAL AREA AROUND A NODE
     &             )

C...  LOAD NON-LUMPED ELEMENTAL COMPONENTS FOR Y-MOMENTUM EQUATION INTO
C...  TEMP_LV_B VECTOR FOR NODE NM1

         TEMP_LV_B1=NCELE*DT*(
C...  ADVECTIVE TERMS
     &             -IFNLCT*(DU1QY1DXA+DV1QY1DYA)
C...  BAROTROPIC PRESSURE GRADIENT
     &             -DBTPDYA
C...  LATERAL VISCOUS TERMS
     &             -1.5d0*(LSYXN1*FDX1+LSYYN1*FDY1)
     &             -AreaIE*TANPHI(NM1)*(LSXXN1-LSYYN1)
C...  STILL NEED TO DIVIDE BY TOTAL AREA AROUND A NODE
     &             )

C...  LOAD NON-LUMPED ELEMENTAL COMPONENTS FOR Y-MOMENTUM EQUATION INTO
C...  TEMP_LV_B VECTOR FOR NODE NM2

         TEMP_LV_B2=NCELE*DT*(
C...  ADVECTIVE TERMS
     &             -IFNLCT*(DU1QY1DXA+DV1QY1DYA)
C...  BAROTROPIC PRESSURE GRADIENT
     &             -DBTPDYA
C...  LATERAL VISCOUS TERMS
     &             -1.5d0*(LSYXN2*FDX2+LSYYN2*FDY2)
     &             -AreaIE*TANPHI(NM2)*(LSXXN2-LSYYN2)
C...  STILL NEED TO DIVIDE BY TOTAL AREA AROUND A NODE
     &             )

C...  LOAD NON-LUMPED ELEMENTAL COMPONENTS FOR Y-MOMENTUM EQUATION INTO
C...  TEMP_LV_B VECTOR FOR NODE NM3

         TEMP_LV_B3=NCELE*DT*(
C...  ADVECTIVE TERMS
     &             -IFNLCT*(DU1QY1DXA+DV1QY1DYA)
C...  BAROTROPIC PRESSURE GRADIENT
     &             -DBTPDYA
C...  LATERAL VISCOUS TERMS
     &             -1.5d0*(LSYXN3*FDX3+LSYYN3*FDY3)
     &             -AreaIE*TANPHI(NM3)*(LSXXN3-LSYYN3)
C...  STILL NEED TO DIVIDE BY TOTAL AREA AROUND A NODE
     &             )

C     Original (incorrect) area integration - for historical comparison

         IF (CME_AreaInt_Orig) THEN
            TEMP_LV_A1=TEMP_LV_A1/AreaIE
            TEMP_LV_A2=TEMP_LV_A2/AreaIE
            TEMP_LV_A3=TEMP_LV_A3/AreaIE
            TEMP_LV_B1=TEMP_LV_B1/AreaIE
            TEMP_LV_B2=TEMP_LV_B2/AreaIE
            TEMP_LV_B3=TEMP_LV_B3/AreaIE
         ENDIF

         MOM_LV_X(NM1)=MOM_LV_X(NM1)+TEMP_LV_A1
         MOM_LV_X(NM2)=MOM_LV_X(NM2)+TEMP_LV_A2
         MOM_LV_X(NM3)=MOM_LV_X(NM3)+TEMP_LV_A3
         MOM_LV_Y(NM1)=MOM_LV_Y(NM1)+TEMP_LV_B1
         MOM_LV_Y(NM2)=MOM_LV_Y(NM2)+TEMP_LV_B2
         MOM_LV_Y(NM3)=MOM_LV_Y(NM3)+TEMP_LV_B3

      ENDDO ELE_LOOP


C...  Update the momentum equation LHS coefficients and load vectors at each
C...  node by dividing by the area of all active elements attached to the node
C...  and adding in the lumped terms, bottom friction and boundary conditions

      WSX=0.D0
      WSY=0.D0
      VIDBCPDX=0.D0
      VIDBCPDY=0.D0
      DO I=1,NP
         NCI=NODECODE(I)
         IF (TotalArea(I).ne.0.d0) THEN
            IF (CME_AreaInt_Corr) THEN !Correct area integration
               MOM_LV_X(I)=MOM_LV_X(I)/TotalArea(I)
               MOM_LV_Y(I)=MOM_LV_Y(I)/TotalArea(I)
            ENDIF
            IF (CME_AreaInt_Orig) THEN !Original (incorrect) area integration
               MOM_LV_X(I)=MOM_LV_X(I)/MJU(I)
               MOM_LV_Y(I)=MOM_LV_Y(I)/MJU(I)
            ENDIF
         ENDIF

         IF (NWS.NE.0.OR.NRS.NE.0) THEN
            WSX=DTO2*IFWIND*(WSX1(I)+WSX2(I))
            WSY=DTO2*IFWIND*(WSY1(I)+WSY2(I))
!JLW: add subgrid correction
            IF(subgrid_level0)THEN
               WSX = WSX*wetFracVertETA2(I)
               WSY = WSY*wetFracVertETA2(I)
            ENDIF
            
C...........DMW 202207 tail off wind forcing in very shallow water
            IF (WINDLIM.eqv..true.) THEN
               CALL windLimiter(H2(I),fwind)
               WSX = fwind*WSX
               WSY = fwind*WSY
            ENDIF
            
         ENDIF
         VCOEFXX = DTO2*TKM(1,I) 
         VCOEFYY = DTO2*TKM(2,I)
C        WJP 05.28.2019: Add the Spherical coordinate correction term 
C        (refer; Kolar et al., 1994, doi:10.1080/00221689409498786)
C        Equation (41) [refer also Eq. (37)]
         CorifA  = CORIF(I) + IFNLCT*TANPHI(I)*UU1(I)
         VCOEFXY = DTO2*(TKM(3,I) - CorifA)
         VCOEFYX = DTO2*(TKM(3,I) + CorifA)

C...     WJP: Use the spatial gradients of the baroclinic pressure
C        gradient and momentum dispersion terms from a 3D ocean model
C         IF (CBaroclinic) THEN
C            VIDBCPDX = DT*VIDBCPDXOH(I)*H2
C            VIDBCPDY = DT*VIDBCPDYOH(I)*H2
C            DispX    = DT*VIDispDXOH(I)*H2
C            DispY    = DT*VIDispDYOH(I)*H2
C         ENDIF

C        WJP 02.24.2018 Get the righthand side momentum 
         MOM_LV_X(I) = NCI*(MOM_LV_X(I)+WSX+(1.D0-VCOEFXX)*QX1(I) 
     &               - VCOEFXY*QY1(I)) !-VIDBCPDX) !-DispX)
         MOM_LV_Y(I) = NCI*(MOM_LV_Y(I)+WSY+(1.D0-VCOEFYY)*QY1(I)
     &               - VCOEFYX*QX1(I)) !-VIDBCPDY) !-DispY)
         
C        WJP 02.24.2018 Get the lefthand side momentum 
         AUV(1,I) = 1d0 + VCOEFXX*NCI
         AUV(2,I) = 1d0 + VCOEFYY*NCI
         AUV(3,I) = VCOEFXY*NCI
         AUV(4,I) = VCOEFYX*NCI
      ENDDO

C...  Modify the momentum equations to impose velocity boundary
C...  conditions In each case the equations are manipulated to
C...  maintain the LHS matrix structure of AUV11=AUV22;
C...  AUV12=-AUV21)

      DO J=1,NVELME
         I=ME2GW(J)
         NBDI=NBV(I)
         NCI=NODECODE(NBDI)

C      Specified essential normal flow and free tangential slip

         IF ((LBCODEI(I).GE.0).AND.(LBCODEI(I).LE.9)) THEN
             MOM_LV_X(NBDI) = (SIII(I)*MOM_LV_X(NBDI)
     &                       - CSII(I)*MOM_LV_Y(NBDI)
     &                      )*NCI                      !Tangetial Eqn RHS
             MOM_LV_Y(NBDI) = -QN2(I)*NCI              !Normal Eqn RHS
             AUV(1,NBDI) = AUV(1,NBDI)*SIII(I) - AUV(4,NBDI)*CSII(I)
             AUV(3,NBDI) = AUV(3,NBDI)*SIII(I) - AUV(2,NBDI)*CSII(I)
             AUV(4,NBDI) = CSII(I)
             AUV(2,NBDI) = SIII(I)
         ENDIF

C     Specified essential normal flow and no tangential slip

         IF((LBCODEI(I).GE.10).AND.(LBCODEI(I).LE.19)) THEN
            QTAN=0.D0
            MOM_LV_X(NBDI)=QTan*NCI                          !Tangential Eqn RHS
            MOM_LV_Y(NBDI)=-QN2(I)*NCI                       !Normal Eqn RHS
            AUV(1,NBDI) = SIII(I)
            AUV(3,NBDI) = -CSII(I) 
            AUV(4,NBDI) = CSII(I)
            AUV(2,NBDI) = SIII(I)
         ENDIF

C     Zero normal flux gradient using a Galerkin approximation to
C     the normal derivatives. Note: this is fully explicit and therefore
C     the flux at the boundary is computed entirely from surrounding
C     fluxes at the previous time step.

         IF(LBCODEI(I).EQ.41) THEN
            NM1=NBDI
            ZNGRHS1=0.d0                                     !Zero Norm Grad of U Eqn
            ZNGRHS2=0.d0                                     !Zero Norm Grad of V Eqn
            ZNGLHS=0.d0
            NM2=NeiTab(NBDI,2)                               !operate on 1st neighbor
            NNFirst=NM2                                      !save these values until end
            DO N=3,NNeigh(NBDI)                              !operate on rest of neighbors
               NM3=NM2                                       !shift previously computed values
               NM2=NEITAB(NBDI,N)                            !select new neighbor to work on
               NEle=NeiTabEle(NBDI,N-2)                      !element # defined by nodes NM1,NM2,NM3
               NCEle=NCI*NodeCode(NM2)*NodeCode(NM3)*NOFF(NEle)
               IF((NEle.NE.0).AND.(NCEle.NE.0)) THEN         !if element is active, compute contribution
                  SFacAvg = SFacEle(NEle)
                  SFmxAvg = SFMXEle(NEle)
                  SFmyAvg = SFMYEle(NEle)
                  sfdxfac = (1 - IFSFM)*SFacAvg + IFSFM*SFmxAvg ;
                  sfdyfac = (1 - IFSFM)*1.0D0 + IFSFM*SFmyAvg ;
                  FDX1 = FDXE(1,NEle)*sfdxfac ; !c FDX1=(Y(NM2)-Y(NM3))*SFacAvg !b1
                  FDX2 = FDXE(2,NEle)*sfdxfac ; !c FDX2=(Y(NM3)-Y(NM1))*SFacAvg !b2
                  FDX3 = FDXE(3,NEle)*sfdxfac ; !c FDX3=(Y(NM1)-Y(NM2))*SFacAvg !b3
                  FDY1 = FDYE(1,NEle)*sfdyfac ; !c  FDY1=X(NM3)-X(NM2) !a1
                  FDY2 = FDYE(2,NEle)*sfdyfac ; !c  FDY2=X(NM1)-X(NM3) !a2
                  FDY3 = FDYE(3,NEle)*sfdyfac ; !c  FDY3=X(NM2)-X(NM1) !a3
                  ZNGRHS1=ZNGRHS1-(CSII(I)*FDX2+SIII(I)*FDY2)*QX1(NM2)
     &                           -(CSII(I)*FDX3+SIII(I)*FDY3)*QX1(NM3)
                  ZNGRHS2=ZNGRHS2-(CSII(I)*FDX2+SIII(I)*FDY2)*QY1(NM2)
     &                           -(CSII(I)*FDX3+SIII(I)*FDY3)*QY1(NM3)
                  ZNGLHS =ZNGLHS  +  CSII(I)*FDX1+SIII(I)*FDY1
               ENDIF
            END DO
            NM3=NM2                                          !wrap back to beginning to get final contribution
            NM2=NNFirst
            NEle=NeiTabEle(NBDI,NNeigh(NBDI)-1)
            NCEle=NCI*NodeCode(NM2)*NodeCode(NM3)*NOFF(NELE)
            IF((NEle.NE.0).AND.(NCEle.NE.0)) THEN
              
               SFacAvg = SFacEle(NEle)
               SFmxAvg = SFMXEle(NEle)
               SFmyAvg = SFMYEle(NEle)
               sfdxfac = (1 - IFSFM)*SFacAvg + IFSFM*SFmxAvg ;
               sfdyfac = (1 - IFSFM)*1.0D0 + IFSFM*SFmyAvg ;
               FDX1 = FDXE(1,NEle)*sfdxfac ; 
               FDX2 = FDXE(2,NEle)*sfdxfac ;
               FDX3 = FDXE(3,NEle)*sfdxfac ; 
               FDY1 = FDYE(1,NEle)*sfdyfac ; 
               FDY2 = FDYE(2,NEle)*sfdyfac ; 
               FDY3 = FDYE(3,NEle)*sfdyfac ; 
              
               ZNGRHS1=ZNGRHS1-(CSII(I)*FDX2+SIII(I)*FDY2)*QX1(NM2)
     &                        -(CSII(I)*FDX3+SIII(I)*FDY3)*QX1(NM3)
               ZNGRHS2=ZNGRHS2-(CSII(I)*FDX2+SIII(I)*FDY2)*QY1(NM2)
     &                        -(CSII(I)*FDX3+SIII(I)*FDY3)*QY1(NM3)
               ZNGLHS =ZNGLHS + CSII(I)*FDX1+SIII(I)*FDY1
            ENDIF
            IF (NCI.EQ.0) THEN
               MOM_LV_X(NBDI)=0.d0
               MOM_LV_Y(NBDI)=0.d0
            ELSE
               MOM_LV_X(NBDI)=ZNGRHS1/ZNGLHS
               MOM_LV_Y(NBDI)=ZNGRHS2/ZNGLHS
            ENDIF
            AUV(1,NBDI) = 1.d0
            AUV(2,NBDI) = 1.d0
            AUV(3,NBDI) = 0.d0
            AUV(4,NBDI) = 0.d0
         ENDIF

      ENDDO

C...
C...  SOLVE FOR FLUX AT NEW LEVEL  (K+1)
C...

C.....Note: This includes the comparison between MJU and NODELE to
C.....determine if the node is an interface node.  If MJU < NODELE the
C.....velocity can be zeroed out to obtain an essential zero velocity at
C.....interface nodes.

      DO I=1,NP
         ! WJP 02.24.2018 Performing the final solve
         DDU = AUV(1,I)*AUV(2,I)-AUV(3,I)*AUV(4,I)

         QX2(I) = (MOM_LV_X(I)*AUV(2,I)-MOM_LV_Y(I)*AUV(3,I))/DDU
         QY2(I) = (MOM_LV_Y(I)*AUV(1,I)-MOM_LV_X(I)*AUV(4,I))/DDU
         
c        IF(MJU(I).NE.NODELE(I)) THEN !uncomment for essential
c           QX2(I)=0.D0    !no slip and normal flux
c           QY2(I)=0.D0    !on wet/dry interface nodes
c        ENDIF
       END DO

C...
C...  Impose a zero normal flux gradient based on interpolating the
C...  flux at a fictitious point in the interior of the domain,
C...  normal to a specified boundary node and setting the boundary
C...  flux equal to the interpolated value at the fictitious point.
C...  Provided the fictitious point does not lie in an element that
C...  contains a boundary point, this is an entirely implicit
C...  calculation.
C...
      IF(NFLUXGBC.EQ.1) THEN
         DO J=1,NVELME
            I=ME2GW(J)
            NBDI=NBV(I)
            IF(LBCODEI(I).EQ.40) THEN
               NM1=NM(NEleZNG(I),1)
               NM2=NM(NEleZNG(I),2)
               NM3=NM(NEleZNG(I),3)
               NC1=NODECODE(NM1)
               NC2=NODECODE(NM2)
               NC3=NODECODE(NM3)
               NCEle=NC1*NC2*NC3*NOFF(NEleZNG(I))
               QX2(NBDI)=NCEle*(QX2(NM1)*ZNGIF1(I)+QX2(NM2)*ZNGIF2(I)
     &                                            +QX2(NM3)*ZNGIF3(I))
               QY2(NBDI)=NCEle*(QY2(NM1)*ZNGIF1(I)+QY2(NM2)*ZNGIF2(I)
     &                                            +QY2(NM3)*ZNGIF3(I))
            ENDIF
         ENDDO
      ENDIF

C...  Compute velocities

      DO I=1,NP
         IF(subgrid_level0)THEN
            H2s = gridDepthVertETA2(I)
            IF(H2s.NE.0D0)THEN
              UU2(I)=QX2(I)/H2s
              VV2(I)=QY2(I)/H2s
            ELSE
               WRITE(16,*) ''
               WRITE(16,*) ''
               WRITE(16,*) '*******************************************'
               WRITE(16,*) '*******************************************'
               WRITE(16,*) 'WARNING: Total water depth = 0 at node  ',I
               WRITE(16,*) '         Velocities set = -999.'
               WRITE(16,*) '*******************************************'
               WRITE(16,*) '*******************************************'
               WRITE(16,*) ''
               WRITE(16,*) ''
               UU2(I)=-999.
               VV2(I)=-999.
            ENDIF
         ELSE
            IF(H2(I).NE.0.) THEN
               UU2(I)=QX2(I)/H2(I)
               VV2(I)=QY2(I)/H2(I)
               ELSE
               WRITE(16,*) ''
               WRITE(16,*) ''
               WRITE(16,*) '*******************************************'
               WRITE(16,*) '*******************************************'
               WRITE(16,*) 'WARNING: Total water depth = 0 at node  ',I
               WRITE(16,*) '         Velocities set = -999.'
               WRITE(16,*) '*******************************************'
               WRITE(16,*) '*******************************************'
               WRITE(16,*) ''
               WRITE(16,*) ''
               UU2(I)=-999.
               VV2(I)=-999.
            ENDIF
         ENDIF
      ENDDO

      RETURN
C**********************************************************************
      END SUBROUTINE MOM_EQS_NEW_CONSERV
C**********************************************************************


C*******************************************************************************
C                                                                              *
C   Subroutine to compute the velocity and from that the flux/unit width using *
C   a 2DDI non conservative momentum equation.                                 *
C                                                                              *
C   Options are provided for either the correct area integration or the        *
C   original incorrect area integration.                                       *
C                                                                              *
C   Options are provided to use either flux or velocity based lateral          *
C   viscosity.                                                                 *
C                                                                              *
C   For a uniform grid and velocity based lateral viscosity, this subroutine   *
C   should give the same results as the original nonconservative formulation.  *
C                                                                              *
C   This subroutine follows the naming convention and formulation in the new   *
C   ADCIRC theory report.                                                      *
C                                                                              *
C   This subroutine provides the corrector part of the momentum equation for   *
C   the predictor-corrector algorithm and obtains the corrected velocities.    *
C                                                                              *
C                            k.d.  06/24/2004                                  *
C                            r.l.  06/22/2005                                  *
C*******************************************************************************

      SUBROUTINE Mom_Eqs_Non_Conserv_pc()
C
      USE GLOBAL, only: NWS, CTIP, PR2, PR1, TIP1, TIP2, CME_NEW_C1, DT,
     & CME_NEW_C2, CME_LS_IBPSQ, CME_LS_IBPV, CME_LS_IBPSV, CME_LS_IBPQ,
     & IFNLCT, MOM_LV_X, MOM_LV_Y, TK, CORIF, VIDBCPDXOH, VIDBCPDYOH,
     & NRS, IFWIND, WSX1, WSY1, WSX2, WSY2, QX2, QY2, QN2, UU2, VV2,
     & CME_AREAINT_ORIG, CME_AREAINT_CORR, ETA1, ETA2, QX1, QY1, UU1,
     & VV1, IFNLFA, CSMAG_EH, SMAG_COMP_FLAG, SMAG_UPPER_LIM, NOFF, 
     & SMAG_LOWER_LIM, NODECODE, UU0, VV0, QX0, QY0, TK2, CBaroclinic,
     & windlim, H1, H2
      USE MESH, ONLY : NE, NP, NM, DP, X, Y, AREAS, TotalArea, MJU,
     &                  NEITAB, NEITABELE, NNEIGH, SFAC
      USE BOUNDARIES, ONLY : NFLUXGBC, NVELME, ME2GW, NBV, LBCODEI,
     &   CSII, SIII, ME2GW, NBV, LBCODEI, NEleZNG, ZNGIF1, ZNGIF2, ZNGIF3
      USE NodalAttributes, ONLY: EVM,LoadAdvectionState,advectlocal
      USE WIND, ONLY: windLimiter
      use mod_logging, only: t_log_scope, init_log_scope

      IMPLICIT NONE

      INTEGER IE, I, J, N                           !local loop counters
      INTEGER  NM1, NM2, NM3
      INTEGER NC1, NC2, NC3, NCEle, NCI
      INTEGER NBDI
      INTEGER NNFirst

      REAL(8) BTP1N1, BTP1N2, BTP1N3, BTP2N1, BTP2N2, BTP2N3
      REAL(8) DBTPDXA, DBTPDYA
      REAL(8) DDU
      REAL(8) DQX1DX, DQX1DY, DQY1DX, DQY1DY
      REAL(8) DU1DX, DU1DY, DV1DX, DV1DY
      REAL(8) DU1DXA, DU1DYA, DV1DXA, DV1DYA
      REAL(8) EVMH1N1, EVMH1N2, EVMH1N3, EVMEle, EVMSmag
      REAL(8) H1N1, H1N2, H1N3
      REAL(8) H2N1, H2N2, H2N3
      REAL(8) LSXXN1, LSXXN2, LSXXN3
      REAL(8) LSXYN1, LSXYN2, LSXYN3
      REAL(8) LSYXN1, LSYXN2, LSYXN3
      REAL(8) LSYYN1, LSYYN2, LSYYN3
      REAL(8) QX1N1, QX1N2, QX1N3
      REAL(8) QY1N1, QY1N2, QY1N3
      REAL(8) SFacAvg
      REAL(8) TEMP_LV_A1, TEMP_LV_A2, TEMP_LV_A3
      REAL(8) TEMP_LV_B1, TEMP_LV_B2, TEMP_LV_B3
      REAL(8) U1N1, U1N2, U1N3, U1Avg
      REAL(8) U1AvgDU1DXA, U1AvgDV1DXA
      REAL(8) V1N1, V1N2, V1N3, V1Avg
      REAL(8) V1AvgDU1DYA, V1AvgDV1DYA
      REAL(8) VCoef1, VCoef2
      REAL(8) VelNorm, VelTan
      REAL(8) VIDBCPDX, VIDBCPDY
      REAL(8) WSX, WSY, fwind
      REAL(8) ZNGLHS,ZNGRHS1,ZNGRHS2

ckmd   Added in parameters for the pc algorithm
      REAL(8) QX0N1, QX0N2, QX0N3
      REAL(8) QY0N1, QY0N2, QY0N3
      REAL(8) QX2N1, QX2N2, QX2N3
      REAL(8) QY2N1, QY2N2, QY2N3
      REAL(8) U0N1, U0N2, U0N3, U0Avg
      REAL(8) U0AvgDU0DXA, U0AvgDV0DXA
      REAL(8) V0N1, V0N2, V0N3, V0Avg
      REAL(8) V0AvgDU0DYA, V0AvgDV0DYA
      REAL(8) U2N1, U2N2, U2N3, U2Avg
      REAL(8) U2AvgDU2DXA, U2AvgDV2DXA
      REAL(8) V2N1, V2N2, V2N3, V2Avg
      REAL(8) V2AvgDU2DYA, V2AvgDV2DYA
      REAL(8) DU0DXA, DU0DYA, DV0DXA, DV0DYA
      REAL(8) DU2DXA, DU2DYA, DV2DXA, DV2DYA
      REAL(8) timewtmom0,timewtmom1,timewtmom2,timebfflag
      REAL(8) VCoef12, AUV22, AUV21


      REAL(8) AreaIE, AreaIE2
      REAL(8) FDX1, FDX2, FDX3, FDY1, FDY2, FDY3
      INTEGER :: nele
C
      LOG_SCOPE_TRACED("mom_eqs_non_conserv_pc", TIMESTEP_TRACING)

C...
C...  UPDATE LOAD VECTOR MOM_LV_X(I) AND MOM_LV_Y(I)
C...  NOTE: MOM_LV_X, MOM_LV_Y AND AUV ARE ZEROED OUT AT THE TOP OF
C...        THE TIME STEPPING LOOP.
ckmd    Must reset the result vectors to zero before recomputing
ckmd  the next time level.
      DO I=1,NP
         MOM_LV_X(I)=0.D0
         MOM_LV_Y(I)=0.D0
      END DO

ckmd  Add in the time weights for the corrector loop
         timewtmom0=0.0d0
         timewtmom1=0.5d0
         timewtmom2=0.5d0
         timebfflag=1.0d0

C.....FIRST TREAT THE NON-LUMPED PART OF THE EQUATIONS.

      DO IE=1,NE

C...  SET NODAL VALUES FOR EACH ELEMENT


Corbitt 120322: Localized Advection
         IF(LoadAdvectionState)CALL ADVECTLOCAL(IE)

         NM1=NM(IE,1)
         NM2=NM(IE,2)
         NM3=NM(IE,3)
         NC1=NODECODE(NM1)
         NC2=NODECODE(NM2)
         NC3=NODECODE(NM3)
         NCELE=NC1*NC2*NC3*NOFF(IE)
         U0N1=UU0(NM1)
         U0N2=UU0(NM2)
         U0N3=UU0(NM3)
         V0N1=VV0(NM1)
         V0N2=VV0(NM2)
         V0N3=VV0(NM3)
         U1N1=UU1(NM1)
         U1N2=UU1(NM2)
         U1N3=UU1(NM3)
         V1N1=VV1(NM1)
         V1N2=VV1(NM2)
         V1N3=VV1(NM3)
         U2N1=UU2(NM1)
         U2N2=UU2(NM2)
         U2N3=UU2(NM3)
         V2N1=VV2(NM1)
         V2N2=VV2(NM2)
         V2N3=VV2(NM3)
         H1N1=H1(NM1)
         H1N2=H1(NM2)
         H1N3=H1(NM3)
         H2N1=H2(NM1)
         H2N2=H2(NM2)
         H2N3=H2(NM3)
         QX0N1=QX0(NM1)
         QX0N2=QX0(NM2)
         QX0N3=QX0(NM3)
         QY0N1=QY0(NM1)
         QY0N2=QY0(NM2)
         QY0N3=QY0(NM3)
         QX1N1=QX1(NM1)
         QX1N2=QX1(NM2)
         QX1N3=QX1(NM3)
         QY1N1=QY1(NM1)
         QY1N2=QY1(NM2)
         QY1N3=QY1(NM3)
         QX2N1=QX2(NM1)
         QX2N2=QX2(NM2)
         QX2N3=QX2(NM3)
         QY2N1=QY2(NM1)
         QY2N2=QY2(NM2)
         QY2N3=QY2(NM3)

         SFacAvg=(SFAC(NM1)+SFAC(NM2)+SFAC(NM3))/3.d0

         AreaIE2=Areas(IE)
         AreaIE =AreaIE2/2.d0
         FDX1=(Y(NM2)-Y(NM3))*SFacAvg  !b1
         FDX2=(Y(NM3)-Y(NM1))*SFacAvg  !b2
         FDX3=(Y(NM1)-Y(NM2))*SFacAvg  !b3
         FDY1=X(NM3)-X(NM2)            !a1
         FDY2=X(NM1)-X(NM3)            !a2
         FDY3=X(NM2)-X(NM1)            !a3

C...  Compute element averaged quantities

         U0Avg =(U0N1+U0N2+U0N3)/3.d0
         V0Avg =(V0N1+V0N2+V0N3)/3.d0
         U1Avg =(U1N1+U1N2+U1N3)/3.d0
         V1Avg =(V1N1+V1N2+V1N3)/3.d0
         U2Avg =(U2N1+U2N2+U2N3)/3.d0
         V2Avg =(V2N1+V2N2+V2N3)/3.d0

         DU0DXA=(UU0(NM1)*FDX1+UU0(NM2)*FDX2+UU0(NM3)*FDX3)/2.d0
         DU0DYA=(UU0(NM1)*FDY1+UU0(NM2)*FDY2+UU0(NM3)*FDY3)/2.d0
         DV0DXA=(VV0(NM1)*FDX1+VV0(NM2)*FDX2+VV0(NM3)*FDX3)/2.d0
         DV0DYA=(VV0(NM1)*FDY1+VV0(NM2)*FDY2+VV0(NM3)*FDY3)/2.d0
         DU1DXA=(UU1(NM1)*FDX1+UU1(NM2)*FDX2+UU1(NM3)*FDX3)/2.d0
         DU1DYA=(UU1(NM1)*FDY1+UU1(NM2)*FDY2+UU1(NM3)*FDY3)/2.d0
         DV1DXA=(VV1(NM1)*FDX1+VV1(NM2)*FDX2+VV1(NM3)*FDX3)/2.d0
         DV1DYA=(VV1(NM1)*FDY1+VV1(NM2)*FDY2+VV1(NM3)*FDY3)/2.d0
         DU2DXA=(UU2(NM1)*FDX1+UU2(NM2)*FDX2+UU2(NM3)*FDX3)/2.d0
         DU2DYA=(UU2(NM1)*FDY1+UU2(NM2)*FDY2+UU2(NM3)*FDY3)/2.d0
         DV2DXA=(VV2(NM1)*FDX1+VV2(NM2)*FDX2+VV2(NM3)*FDX3)/2.d0
         DV2DYA=(VV2(NM1)*FDY1+VV2(NM2)*FDY2+VV2(NM3)*FDY3)/2.d0

         EVMEle=(EVM(NM1)+EVM(NM2)+EVM(NM3))/3.d0
         !If using Smagorinski vertically-integrated lateral stress coefficient
         IF ((CSmag_Eh).or.(Smag_Comp_Flag)) THEN  
            EVMSmag=EVMEle*
     &             sqrt((DU1DXA-DV1DYA)*(DU1DXA-DV1DYA)
     &                 +(DU1DYA+DV1DXA)*(DU1DYA+DV1DXA))
            !tcm v52.30.01 added test for limits
            IF(Smag_Comp_Flag) then
               IF (EVMSmag .gt. SMAG_UPPER_LIM) EVMSmag = SMAG_UPPER_LIM
               IF (EVMSmag .lt. SMAG_LOWER_LIM) EVMSmag = SMAG_LOWER_LIM
            ENDIF
            EVMEle=EVMSmag
         ENDIF

C...  Compute terms associated with the barotropic pressure

         BTP1N1=ETA1(NM1)
         BTP2N1=ETA2(NM1)
         BTP1N2=ETA1(NM2)
         BTP2N2=ETA2(NM2)
         BTP1N3=ETA1(NM3)
         BTP2N3=ETA2(NM3)

C.......If using atm pressure add it into the barotropic pressure

         IF(NWS.NE.0) THEN
            BTP1N1=BTP1N1+PR1(NM1)
            BTP2N1=BTP2N1+PR2(NM1)
            BTP1N2=BTP1N2+PR1(NM2)
            BTP2N2=BTP2N2+PR2(NM2)
            BTP1N3=BTP1N3+PR1(NM3)
            BTP2N3=BTP2N3+PR2(NM3)
            ENDIF

C.......If using tidal potential terms, add these into the barotropic pressure

         IF (CTIP) THEN
            BTP1N1=BTP1N1-TiP1(NM1)
            BTP2N1=BTP2N1-TiP2(NM1)
            BTP1N2=BTP1N2-TiP1(NM2)
            BTP2N2=BTP2N2-TiP2(NM2)
            BTP1N3=BTP1N3-TiP1(NM3)
            BTP2N3=BTP2N3-TiP2(NM3)
            ENDIF

C...  Compute the barotropic pressure gradient x area for the element

         DBTPDXA=((BTP1N1*FDX1+BTP1N2*FDX2+BTP1N3*FDX3)
     &           +(BTP2N1*FDX1+BTP2N2*FDX2+BTP2N3*FDX3))/2.d0
         DBTPDYA=((BTP1N1*FDY1+BTP1N2*FDY2+BTP1N3*FDY3)
     &           +(BTP2N1*FDY1+BTP2N2*FDY2+BTP2N3*FDY3))/2.d0

C...  Compute the advective term gradients x area for the element

         U0AvgDU0DXA=U0Avg*DU0DXA
         V0AvgDU0DYA=V0Avg*DU0DYA
         U0AvgDV0DXA=U0Avg*DV0DXA
         V0AvgDV0DYA=V0Avg*DV0DYA
         U1AvgDU1DXA=U1Avg*DU1DXA
         V1AvgDU1DYA=V1Avg*DU1DYA
         U1AvgDV1DXA=U1Avg*DV1DXA
         V1AvgDV1DYA=V1Avg*DV1DYA
         U2AvgDU2DXA=U2Avg*DU2DXA
         V2AvgDU2DYA=V2Avg*DU2DYA
         U2AvgDV2DXA=U2Avg*DV2DXA
         V2AvgDV2DYA=V2Avg*DV2DYA

C...  Compute the lateral viscous terms for the element (flux formulation)

         IF (CME_LS_IBPQ) THEN
            DQX1DX=(QX1N1*FDX1+QX1N2*FDX2+QX1N3*FDX3)/AreaIE2
            DQX1DY=(QX1N1*FDY1+QX1N2*FDY2+QX1N3*FDY3)/AreaIE2
            DQY1DX=(QY1N1*FDX1+QY1N2*FDX2+QY1N3*FDX3)/AreaIE2
            DQY1DY=(QY1N1*FDY1+QY1N2*FDY2+QY1N3*FDY3)/AreaIE2
            LSXXN1=EVMEle*DQX1DX
            LSXXN2=LSXXN1
            LSXXN3=LSXXN1
            LSXYN1=EVMEle*DQX1DY
            LSXYN2=LSXYN1
            LSXYN3=LSXYN1
            LSYXN1=EVMEle*DQY1DX
            LSYXN2=LSYXN1
            LSYXN3=LSYXN1
            LSYYN1=EVMEle*DQY1DY
            LSYYN2=LSYYN1
            LSYYN3=LSYYN1
         ENDIF

C...  Compute the lateral viscous terms for the element (symmetric flux formulation)

         IF (CME_LS_IBPSQ) THEN
            DQX1DX=(QX1N1*FDX1+QX1N2*FDX2+QX1N3*FDX3)/AreaIE2
            DQX1DY=(QX1N1*FDY1+QX1N2*FDY2+QX1N3*FDY3)/AreaIE2
            DQY1DX=(QY1N1*FDX1+QY1N2*FDX2+QY1N3*FDX3)/AreaIE2
            DQY1DY=(QY1N1*FDY1+QY1N2*FDY2+QY1N3*FDY3)/AreaIE2
            LSXXN1=EVMEle*DQX1DX
            LSXXN2=LSXXN1
            LSXXN3=LSXXN1
            LSXYN1=0.5d0*EVMEle*(DQX1DY+DQY1DX)
            LSXYN2=LSXYN1
            LSXYN3=LSXYN1
            LSYXN1=LSXYN1
            LSYXN2=LSXYN2
            LSYXN3=LSXYN3
            LSYYN1=EVMEle*DQY1DY
            LSYYN2=LSYYN1
            LSYYN3=LSYYN1
         ENDIF

C...  Compute the lateral viscous terms for the element (velocity formulation)

         IF (CME_LS_IBPV) THEN
            DU1DX=DU1DXA/AreaIE
            DU1DY=DU1DYA/AreaIE
            DV1DX=DV1DXA/AreaIE
            DV1DY=DV1DYA/AreaIE
            EVMH1N1=EVMEle*H1N1
            EVMH1N2=EVMEle*H1N2
            EVMH1N3=EVMEle*H1N3
            LSXXN1=EVMH1N1*DU1DX
            LSXXN2=EVMH1N2*DU1DX
            LSXXN3=EVMH1N3*DU1DX
            LSXYN1=EVMH1N1*DU1DY
            LSXYN2=EVMH1N2*DU1DY
            LSXYN3=EVMH1N3*DU1DY
            LSYXN1=EVMH1N1*DV1DX
            LSYXN2=EVMH1N2*DV1DX
            LSYXN3=EVMH1N3*DV1DX
            LSYYN1=EVMH1N1*DV1DY
            LSYYN2=EVMH1N2*DV1DY
            LSYYN3=EVMH1N3*DV1DY
         ENDIF

C...  Compute the lateral viscous terms for the element (symmetric velocity formulation)

         IF (CME_LS_IBPSV) THEN
            DU1DX=DU1DXA/AreaIE
            DU1DY=DU1DYA/AreaIE
            DV1DX=DV1DXA/AreaIE
            DV1DY=DV1DYA/AreaIE
            EVMH1N1=EVMEle*H1N1
            EVMH1N2=EVMEle*H1N2
            EVMH1N3=EVMEle*H1N3
            LSXXN1=EVMH1N1*DU1DX
            LSXXN2=EVMH1N2*DU1DX
            LSXXN3=EVMH1N3*DU1DX
            LSXYN1=0.5d0*EVMH1N1*(DU1DY+DV1DX)
            LSXYN2=0.5d0*EVMH1N2*(DU1DY+DV1DX)
            LSXYN3=0.5d0*EVMH1N3*(DU1DY+DV1DX)
            LSYXN1=LSXYN1
            LSYXN2=LSXYN2
            LSYXN3=LSXYN3
            LSYYN1=EVMH1N1*DV1DY
            LSYYN2=EVMH1N2*DV1DY
            LSYYN3=EVMH1N3*DV1DY
         ENDIF

C
C...  LOAD NON-LUMPED ELEMENTAL COMPONENTS FOR X-MOMENTUM EQUATION INTO
C...  TEMP_LV_A VECTOR FOR NODE NM1

         TEMP_LV_A1=NCEle*DT*(
C...  ADVECTIVE TERMS
     &             -IFNLCT*timewtmom0*(U0AvgDU0DXA+V0AvgDU0DYA)
     &             -IFNLCT*timewtmom1*(U1AvgDU1DXA+V1AvgDU1DYA)
     &             -IFNLCT*timewtmom2*(U2AvgDU2DXA+V2AvgDU2DYA)
C...  BAROTROPIC PRESSURE GRADIENT
     &             -GO2*DBTPDXA
C...  LATERAL VISCOUS TERMS
     &             -1.5d0*(LSXXN1*FDX1+LSXYN1*FDY1)/H1N1
C...  STILL NEED TO DIVIDE BY TOTAL AREA AROUND A NODE
     &             )

C...
C...  LOAD NON-LUMPED ELEMENTAL COMPONENTS FOR X-MOMENTUM EQUATION INTO
C...  TEMP_LV_A VECTOR FOR NODE NM2
C...
         TEMP_LV_A2=NCEle*DT*(
C...  ADVECTIVE TERMS
     &             -IFNLCT*timewtmom0*(U0AvgDU0DXA+V0AvgDU0DYA)
     &             -IFNLCT*timewtmom1*(U1AvgDU1DXA+V1AvgDU1DYA)
     &             -IFNLCT*timewtmom2*(U2AvgDU2DXA+V2AvgDU2DYA)
C...  BAROTROPIC PRESSURE GRADIENT
     &             -GO2*DBTPDXA
C...  LATERAL VISCOUS TERMS
     &             -1.5d0*(LSXXN2*FDX2+LSXYN2*FDY2)/H1N2
C...  STILL NEED TO DIVIDE BY TOTAL AREA AROUND A NODE
     &             )

C...
C...  LOAD NON-LUMPED ELEMENTAL COMPONENTS FOR X-MOMENTUM EQUATION INTO
C...  TEMP_LV_A VECTOR FOR NODE NM3
C...
         TEMP_LV_A3=NCEle*DT*(
C...  ADVECTIVE TERMS
     &             -IFNLCT*timewtmom0*(U0AvgDU0DXA+V0AvgDU0DYA)
     &             -IFNLCT*timewtmom1*(U1AvgDU1DXA+V1AvgDU1DYA)
     &             -IFNLCT*timewtmom2*(U2AvgDU2DXA+V2AvgDU2DYA)
C...  BAROTROPIC PRESSURE GRADIENT
     &             -GO2*DBTPDXA
C...  LATERAL VISCOUS TERMS
     &             -1.5d0*(LSXXN3*FDX3+LSXYN3*FDY3)/H1N3
C...  STILL NEED TO DIVIDE BY TOTAL AREA AROUND A NODE
     &             )

C...  LOAD NON-LUMPED ELEMENTAL COMPONENTS FOR Y-MOMENTUM EQUATION INTO
C...  TEMP_LV_B VECTOR FOR NODE NM1

         TEMP_LV_B1=NCEle*DT*(
C...  ADVECTIVE TERMS
     &             -IFNLCT*timewtmom0*(U0AvgDV0DXA+V0AvgDV0DYA)
     &             -IFNLCT*timewtmom1*(U1AvgDV1DXA+V1AvgDV1DYA)
     &             -IFNLCT*timewtmom2*(U2AvgDV2DXA+V2AvgDV2DYA)
C...  BAROTROPIC PRESSURE GRADIENT
     &             -GO2*DBTPDYA
C...  LATERAL VISCOUS TERMS
     &             -1.5d0*(LSYXN1*FDX1+LSYYN1*FDY1)/H1N1
C...  STILL NEED TO DIVIDE BY TOTAL AREA AROUND A NODE
     &             )

C...  LOAD NON-LUMPED ELEMENTAL COMPONENTS FOR Y-MOMENTUM EQUATION INTO
C...  TEMP_LV_B VECTOR FOR NODE NM2

         TEMP_LV_B2=NCEle*DT*(
C...  ADVECTIVE TERMS
     &             -IFNLCT*timewtmom0*(U0AvgDV0DXA+V0AvgDV0DYA)
     &             -IFNLCT*timewtmom1*(U1AvgDV1DXA+V1AvgDV1DYA)
     &             -IFNLCT*timewtmom2*(U2AvgDV2DXA+V2AvgDV2DYA)
C...  BAROTROPIC PRESSURE GRADIENT
     &             -GO2*DBTPDYA
C...  LATERAL VISCOUS TERMS
     &             -1.5d0*(LSYXN2*FDX2+LSYYN2*FDY2)/H1N2
C...  STILL NEED TO DIVIDE BY TOTAL AREA AROUND A NODE
     &             )

C...  LOAD NON-LUMPED ELEMENTAL COMPONENTS FOR Y-MOMENTUM EQUATION INTO
C...  TEMP_LV_B VECTOR FOR NODE NM3

         TEMP_LV_B3=NCEle*DT*(
C...  ADVECTIVE TERMS
     &             -IFNLCT*timewtmom0*(U0AvgDV0DXA+V0AvgDV0DYA)
     &             -IFNLCT*timewtmom1*(U1AvgDV1DXA+V1AvgDV1DYA)
     &             -IFNLCT*timewtmom2*(U2AvgDV2DXA+V2AvgDV2DYA)
C...  BAROTROPIC PRESSURE GRADIENT
     &             -GO2*DBTPDYA
C...  LATERAL VISCOUS TERMS
     &             -1.5d0*(LSYXN3*FDX3+LSYYN3*FDY3)/H1N3
C...  STILL NEED TO DIVIDE BY TOTAL AREA AROUND A NODE
     &             )

C     Original (incorrect) area integration - for historical comparison

         IF (CME_AreaInt_Orig) THEN
            TEMP_LV_A1=TEMP_LV_A1/AreaIE
            TEMP_LV_A2=TEMP_LV_A2/AreaIE
            TEMP_LV_A3=TEMP_LV_A3/AreaIE
            TEMP_LV_B1=TEMP_LV_B1/AreaIE
            TEMP_LV_B2=TEMP_LV_B2/AreaIE
            TEMP_LV_B3=TEMP_LV_B3/AreaIE
         ENDIF

         MOM_LV_X(NM1)=MOM_LV_X(NM1)+TEMP_LV_A1
         MOM_LV_X(NM2)=MOM_LV_X(NM2)+TEMP_LV_A2
         MOM_LV_X(NM3)=MOM_LV_X(NM3)+TEMP_LV_A3
         MOM_LV_Y(NM1)=MOM_LV_Y(NM1)+TEMP_LV_B1
         MOM_LV_Y(NM2)=MOM_LV_Y(NM2)+TEMP_LV_B2
         MOM_LV_Y(NM3)=MOM_LV_Y(NM3)+TEMP_LV_B3

         ENDDO


C...  Update the momentum equation LHS coefficients and load vectors at each
C...  node by dividing by the area of all active elements attached to the node
C...  and adding in the lumped terms, bottom friction and boundary conditions

      WSX=0.D0
      WSY=0.D0
      VIDBCPDX=0.D0
      VIDBCPDY=0.D0
      DO I=1,NP
         NCI=NODECODE(I)
         IF(TotalArea(I).ne.0.d0) THEN
            IF (CME_AreaInt_Corr) THEN     !Correct area integration
               MOM_LV_X(I)=MOM_LV_X(I)/TotalArea(I)
               MOM_LV_Y(I)=MOM_LV_Y(I)/TotalArea(I)
            ENDIF
            IF (CME_AreaInt_Orig) THEN     !Original (incorrect) area integration
               MOM_LV_X(I)=MOM_LV_X(I)/MJU(I)
               MOM_LV_Y(I)=MOM_LV_Y(I)/MJU(I)
            ENDIF
         ENDIF
         IF((NWS.NE.0).OR.(NRS.NE.0)) THEN
            WSX=DTO2*IFWIND*(WSX1(I)/H1(I)+WSX2(I)/H2(I))
            WSY=DTO2*IFWIND*(WSY1(I)/H1(I)+WSY2(I)/H2(I))
            
!...........DMW 202207 tail off wind forcing in very shallow water
            IF (WINDLIM.eqv..true.) THEN
               CALL windLimiter(H2(I),fwind)
               WSX = fwind*WSX
               WSY = fwind*WSY
            ENDIF
   
         ENDIF
ckmd
ckmd  Added time weights to tau terms in the momentum equation here.
ckmd  Note the weighting should follow the weighting in the GWCE.
ckmd
         VCoef1=DTO2*TK(I)                     !TK = Kslip/H
         VCoef12=DTO2*(TK2(I)*timebfflag+TK(I)*(1.D0-timebfflag))
         VCoef2=DTO2*CORIF(I)
         IF(CBaroclinic) THEN
            VIDBCPDX=DT*VIDBCPDXOH(I)
            VIDBCPDY=DT*VIDBCPDYOH(I)
            ENDIF

         MOM_LV_X(I)=NCI*(MOM_LV_X(I)+WSX+(1.D0-VCoef1)*UU1(I)
     &                                     +VCoef2*VV1(I)-VIDBCPDX)
         MOM_LV_Y(I)=NCI*(MOM_LV_Y(I)+WSY+(1.D0-VCoef1)*VV1(I)
     &                                     -VCoef2*UU1(I)-VIDBCPDY)

ckmd    Change for the corrector formulation
         AUV11(I)=1.D0+VCoef12*NCI
         AUV12(I)=-VCoef2*NCI
         END DO

C...  Modify the momentum equations to impose velocity boundary
C...  conditions In each case the equations are manipulated to
C...  maintain the LHS matrix structure of AUV11=AUV22;
C...  AUV12=-AUV21)

      DO J=1,NVELME
         I=ME2GW(J)
         NBDI=NBV(I)
         NCI=NODECODE(NBDI)

C      Specified essential normal flow and free tangential slip

         IF((LBCODEI(I).GE.0).AND.(LBCODEI(I).LE.9)) THEN
            VelNorm=-QN2(I)/H2(NBDI)
            MOM_LV_X(NBDI)=(SIII(I)*MOM_LV_X(NBDI)
     &                     -CSII(I)*MOM_LV_Y(NBDI)
     &                     -VelNorm*AUV12(NBDI))*NCI !Tangential Eqn RHS
            MOM_LV_Y(NBDI)=VelNorm*AUV11(NBDI)*NCI   !Normal Eqn RHS
            AUV12(NBDI)=-CSII(I)*AUV11(NBDI)
            AUV11(NBDI)=SIII(I)*AUV11(NBDI)
            ENDIF

C     Specified essential normal flow and no tangential slip

         IF((LBCODEI(I).GE.10).AND.(LBCODEI(I).LE.19)) THEN
            VelNorm=-QN2(I)/H2(NBDI)
            VelTan=0.D0
            MOM_LV_X(NBDI)=VelTan*NCI !Tangential Eqn RHS
            MOM_LV_Y(NBDI)=VelNorm*NCI !Normal Eqn RHS
            AUV11(NBDI)=SIII(I)
            AUV12(NBDI)=-CSII(I)
            ENDIF

C     Zero normal velocity gradient using a Galerkin approximation to
C     the normal derivatives. Note: this is fully explicit and therefore
C     the velocity at the boundary is computed entirely from surrounding
C     velocities at the previous time step.

         IF(LBCODEI(I).EQ.41) THEN
            NM1=NBDI
            ZNGRHS1=0.d0     !Zero Norm Grad of U Eqn
            ZNGRHS2=0.d0     !Zero Norm Grad of V Eqn
            ZNGLHS=0.d0
            NM2=NeiTab(NBDI,2) !operate on 1st neighbor
            NNFirst=NM2      !save these values until end
            DO N=3,NNeigh(NBDI) !operate on rest of neighbors
               NM3=NM2       !shift previously computed values
               NM2=NEITAB(NBDI,N) !select new neighbor to work on
               SFacAvg=(SFAC(NM1)+SFAC(NM2)+SFAC(NM3))/3.d0
               NEle=NeiTabEle(NBDI,N-2) !element # defined by nodes NM1,NM2,NM3
               NCEle=NCI*NodeCode(NM2)*NodeCode(NM3)*NOFF(NEle)
               IF((NEle.NE.0).AND.(NCEle.NE.0)) THEN !if element is active, compute contribution
                  FDX1 = (Y(NM2)-Y(NM3))*SFacAvg !b1
                  FDX2 = (Y(NM3)-Y(NM1))*SFacAvg !b2
                  FDX3 = (Y(NM1)-Y(NM2))*SFacAvg !b3
                  FDY1 = X(NM3)-X(NM2) !a1
                  FDY2 = X(NM1)-X(NM3) !a2
                  FDY3 = X(NM2)-X(NM1) !a3
                  ZNGRHS1=ZNGRHS1-(CSII(I)*FDX2+SIII(I)*FDY2)*UU1(NM2)
     &                           -(CSII(I)*FDX3+SIII(I)*FDY3)*UU1(NM3)
                  ZNGRHS2=ZNGRHS2-(CSII(I)*FDX2+SIII(I)*FDY2)*VV1(NM2)
     &                           -(CSII(I)*FDX3+SIII(I)*FDY3)*VV1(NM3)
                  ZNGLHS =ZNGLHS  +  CSII(I)*FDX1+SIII(I)*FDY1
                  ENDIF
               END DO
            NM3=NM2          !wrap back to beginning to get final contribution
            NM2=NNFirst
            SFacAvg=(SFAC(NM1)+SFAC(NM2)+SFAC(NM3))/3.d0
            NEle=NeiTabEle(NBDI,NNeigh(NBDI)-1)
            NCEle=NCI*NodeCode(NM2)*NodeCode(NM3)*NOFF(NELE)
            IF((NEle.NE.0).AND.(NCEle.NE.0)) THEN
               FDX1 = (Y(NM2)-Y(NM3))*SFacAvg !b1
               FDX2 = (Y(NM3)-Y(NM1))*SFacAvg !b2
               FDX3 = (Y(NM1)-Y(NM2))*SFacAvg !b3
               FDY1 = X(NM3)-X(NM2) !a1
               FDY2 = X(NM1)-X(NM3) !a2
               FDY3 = X(NM2)-X(NM1) !a3
               ZNGRHS1=ZNGRHS1-(CSII(I)*FDX2+SIII(I)*FDY2)*UU1(NM2)
     &                        -(CSII(I)*FDX3+SIII(I)*FDY3)*UU1(NM3)
               ZNGRHS2=ZNGRHS2-(CSII(I)*FDX2+SIII(I)*FDY2)*VV1(NM2)
     &                        -(CSII(I)*FDX3+SIII(I)*FDY3)*VV1(NM3)
               ZNGLHS =ZNGLHS + CSII(I)*FDX1+SIII(I)*FDY1
               ENDIF
            IF(NCI.EQ.0) THEN
               AUV11(NBDI)=1.d0
               AUV12(NBDI)=0.d0
               MOM_LV_X(NBDI)=0.d0
               MOM_LV_Y(NBDI)=0.d0
               ELSE
               AUV11(NBDI)=1.d0
               AUV12(NBDI)=0.d0
               MOM_LV_X(NBDI)=ZNGRHS1/ZNGLHS
               MOM_LV_Y(NBDI)=ZNGRHS2/ZNGLHS
               ENDIF
            ENDIF

         ENDDO

C...
C...  SOLVE FOR VELOCITY AT NEW LEVEL  (s+1)
C...

C.....Note: This includes the comparison between MJU and NODELE to
C.....determine if the node is an interface node.  If MJU < NODELE the
C.....velocity can be zeroed out to obtain an essential zero velocity at
C.....interface nodes.

      DO I=1,NP
         AUV22=AUV11(I)
         AUV21=-AUV12(I)
         DDU=AUV11(I)*AUV22-AUV12(I)*AUV21

         UU2(I)=(MOM_LV_X(I)*AUV22-MOM_LV_Y(I)*AUV12(I))/DDU
         VV2(I)=(MOM_LV_Y(I)*AUV11(I)-MOM_LV_X(I)*AUV21)/DDU

c        IF(MJU(I).NE.NODELE(I)) THEN !uncomment for essential
c           UBAR2(I)=0.D0    !no slip and normal flux
c           VBAR2(I)=0.D0    !on wet/dry interface nodes
c           ENDIF
         END DO

C...
C...  Impose a zero normal velocity gradient based on interpolating the
C...  velocity at a fictitious point in the interior of the domain,
C...  normal to a specified boundary node and setting the boundary
C...  velocity equal to the interpolated value at the fictitious point.
C...  Provided the fictitious point does not lie in an element that
C...  contains a boundary point, this is an entirely implicit
C...  calculation.
C...
      IF(NFLUXGBC.EQ.1) THEN
         DO J=1,NVELME
            I=ME2GW(J)
            NBDI=NBV(I)
            IF(LBCODEI(I).EQ.40) THEN
               NM1=NM(NEleZNG(I),1)
               NM2=NM(NEleZNG(I),2)
               NM3=NM(NEleZNG(I),3)
               NC1=NODECODE(NM1)
               NC2=NODECODE(NM2)
               NC3=NODECODE(NM3)
               NCEle=NC1*NC2*NC3*NOFF(NEleZNG(I))
               UU2(NBDI)=NCEle*(UU2(NM1)*ZNGIF1(I)+UU2(NM2)*ZNGIF2(I)
     &                                            +UU2(NM3)*ZNGIF3(I))
               VV2(NBDI)=NCEle*(VV2(NM1)*ZNGIF1(I)+VV2(NM2)*ZNGIF2(I)
     &                                            +VV2(NM3)*ZNGIF3(I))
               ENDIF
            ENDDO
         ENDIF

C...  Compute fluxes

      DO I=1,NP
         QX2(I)=UU2(I)*H2(I)
         QY2(I)=VV2(I)*H2(I)
         ENDDO

      RETURN
C**********************************************************************
      END SUBROUTINE MOM_EQS_NON_CONSERV_PC
C**********************************************************************

C----------------------------------------------------------------------
C----------------------------------------------------------------------
      end module momentum2d
C----------------------------------------------------------------------
C----------------------------------------------------------------------
