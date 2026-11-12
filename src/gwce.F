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
C - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - *
C
C                       M O D U L E   G W C E
C
C - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - *
C
C Generalized Wave Continuity Equation (GWCE) sets up and solves the 
C continuity (conservation of mass) equation. 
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
C     CGWCE_New        - New ADCIRC GWCE formulation (old algorithm, new code)*
C - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - *
C     CGWCE_Lump       - Lump the GWCE matrix                                 *
C - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - *
C     GWCE_New() and GWCE_New_pc() only:                                      *
C     CGWCE_LS_KGQ     - Kolar-Gray, flux-based, lateral stress formulation   *
C                        in the GWCE (same as original formulation)           *
C     CGWCE_LS_2PartQ  - 2 Part, flux-based, lateral stress formulation       *
C                        in the GWCE                                          *
C     CGWCE_LS_2PartV  - 2 Part, velocity-based, lateral stress formulation   *
C                        in the GWCE                                          *
C     CGWCE_LS_2PartSQ - 2 Part, flux-based, symmetric lateral stress         *
C                        formulation in the GWCE                              *
C     CGWCE_LS_2PartSV - 2 Part, velocity-based, symmetric lateral stress     *
C                        formulation in the GWCE                              *
C - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - *
C     GWCE_New() and GWCE_New_pc() only:                                      *
C     CGWCE_Advec_NC   - Non-conservative advection formulation in the GWCE   *
C                        (same as original formulation)                       *
C     CGWCE_Advec_C1   - Use conservative advection formulation 1 in the GWCE *
C     CGWCE_Advec_C2   - Use conservative advection formulation 2 in the GWCE *
C - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - *
C     CME_Orig         - Original Momentum Eq. formulation                    *
C - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - *
C     CPRECOR          - Use the predictor-corrector algorithm for GWCE       *
C                        and momentum equations (package deal)                *
C - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - *
C     CSmag_Eh         - Use Smagorinski, spatially varying, vertically       *
C                        integrated lateral viscosity coefficient             *
C - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - *
C******************************************************************************

      module gwce
      use mod_logging, only : DEBUG, INFO, WARNING, ERROR, logMessage,
     &   t_log_scope, allMessage
      implicit none

      private

      real(8),allocatable :: lsxx(:),lsxy(:),lsyx(:),lsyy(:)
      real(8),allocatable :: etas0(:)      
      real(8),allocatable :: eta0(:)
      real(8) :: convcr
      integer :: isldia
      integer :: itmax
      real(8) :: a00,b00,c00
      real(8) :: dt2
      real(8) :: ga00 

C     Arrays used by JCG iterative solver
      integer :: nw
      integer, allocatable :: iwksp(:)
      real(8), allocatable :: wksp(:)
      integer, allocatable :: iparm(:)
      real(8), allocatable :: rparm(:)
      integer :: numitr ! number of iterations per timestep

C     GWCE coefficient arrays
      real(8), allocatable :: obccoef(:,:)
      real(8), allocatable, target :: coefd(:)
      real(8), allocatable, target :: coefDTempMem(:)
      real(8), pointer :: coefDTemp(:) => null()
      real(8), allocatable :: coef(:,:)
      real(8), allocatable :: gwce_lv(:) 
      ! gwceHistoryPrevWet: each element's NCEle in the previous solve
      ! (-1: not set yet, e.g. the first step after a cold or hot start)
      integer, allocatable :: nceleold(:)

cjjw...added 2 lines
C.....for matrix conditioning,global to allow for reading in from hotstart file
      REAL(8) :: EP !jgf45.08 EP global for predictor-corrector
      !
      ! for managing datasets for aperiodic elevation specified boundaries (fort.19)
      real(8) :: etime1, etime2, etiminc 

      ! jgf52.30.04: Allow the inverted barometer condition to be 
      ! activated on elevation-specified boundaries so that low pressure
      ! systems crossing the boundary won't trigger numerical instabilities.
      ! This is normally .false. but can be set to .true. in the fort.15
      ! in the metControl namelist.
      logical :: invertedBarometerOnElevationBoundary = .false.

      character(len=256) :: scratchMessage

      public :: initGWCE, solveGWCE, a00, b00, c00, convcr, isldia,
     &          itmax, invertedBarometerOnElevationBoundary, etiminc,
     &          etime1, etime2, numitr, gwce_lv_reset

      contains

!----------------------------------------------------------------------
!           S U B R O U T I N E   I N I T  G  W  C  E
!----------------------------------------------------------------------
!     Allocates arrays and initializes constants.
!----------------------------------------------------------------------
      subroutine initGWCE()
      use mod_sizes, only : mnp, mneta, mnei
      use global, only : dt, ilump
      USE ADC_CONSTANTS, only: g
      use mesh, only : np, NeiTab, NNeigh
      use boundaries, only : NFLUXIB
      use weir_pairs, only : WEIR_PAIRS_SETUP, WEIR_PAIRS_GRAPH, MNEIW,
     &   IMPLICIT_WEIR
      use itpackv, only : dfault
      use mod_logging, only: log_unit
      implicit none

      allocate(lsxx(mnp),lsxy(mnp),lsyx(mnp),lsyy(mnp))
      allocate(etas0(mnp))
      allocate(eta0(mnp))
      allocate( iparm(12),rparm(12) )
      allocate( iwksp(3*mnp),wksp(4*mnp+400) )
      dt2=dt*2.d0
      ga00=g*a00

C     Allocate GWCE load vector (always needed)
      allocate(gwce_lv(mnp))
      gwce_lv = -99999.d0

C     jgf48.4619: Accommodate Seizos changes for explicit solve
      IF (ILump.eq.0) THEN ! default, fully consistent LHS
C        allocate arrays needed by GWCE matrix and iterative solver;
C        internal weir pairs at the new time level add a column for each
C        weir node's partner (WEIR_PAIRS_GRAPH)
         MNEIW = MNEI
         IF (IMPLICIT_WEIR) THEN
            CALL WEIR_PAIRS_SETUP()   ! on every subdomain (a collective)
            IF (NFLUXIB.EQ.1) CALL WEIR_PAIRS_GRAPH(NeiTab, NNeigh, MNEI)
         ENDIF
         allocate(coef(mnp,MNEIW))
         coef = -99999.d0
         allocate(obccoef(mneta,MNEIW-1))
         obccoef = -99999.d0
C        initialize parameter arrays needed by iterative solver
         CALL DFAULT(IPARM,RPARM)
         IPARM(1)=ITMAX
         IPARM(2)=ISLDIA
         !cms51.06: moved opening of fort.33 to openLogFile sub in global.F
         IPARM(4)=log_unit
         RPARM(1)=CONVCR
         NW = 4*NP + 4*ITMAX
      ELSE ! lumped LHS
C        jgf48.4619: Array used in lumped GWCE (from Seizo)
         allocate(coefd(mnp), coefDTempMem(mnp))
         coefd = -99999.d0
         coefDTempMem = -99999.d0
      ENDIF

!----------------------------------------------------------------------
      end subroutine initGWCE
!----------------------------------------------------------------------

      subroutine gwce_lv_reset(val)
          implicit none
          real(8), intent(in) :: val
          gwce_lv(:) = 0d0
      end subroutine gwce_lv_reset

!----------------------------------------------------------------------
!     S U B R O U T I N E   S O L V E   G   W   C   E
!----------------------------------------------------------------------
C     Two mutually exclusive possibilities are (1)
C     the conventional GWCE or (2) the predictor-corrector GWCE.
!----------------------------------------------------------------------
      subroutine solveGWCE(it, ITIME_BGN, timeloc, timeh)
      use mod_sizes, only : mnp
      use global, only : CGWCE_New, CPRECOR, ETA2, QX2, QY2, UU2, VV2
#ifdef CMPI
      use global, only: dumy1, dumy2
      use messenger
#endif
      use momentum2d, only : mom_eqs_new_nc
      use nodalattributes, only : loadEleSlopeLim
      implicit none
      integer, intent(in) :: it, ITIME_BGN ! time step 
      real(8), intent(in) :: timeloc ! simulation time in seconds
      real(8), intent(in) :: timeh

C       -------------PREDICTOR-CORRECTOR-GWCE---------------------------
ckmd    Changed to include the predictor-corrector algorithm
      IF(CPRECOR) THEN
         CALL GWCE_New(IT,ITIME_BGN,TimeLoc,TimeH)
c...tcm added call for slope limiting         
         IF (LoadEleSlopeLim) THEN
            call check_slopes(it,TimeLoc)
            call apply_slope_limits(ETA2,MNP)
#ifdef CMPI
            CALL UPDATER(ETA2,DUMY1,DUMY2,1)
#endif
         ENDIF         
         CALL Mom_Eqs_New_NC()
C...  If running in parallel, update velocities & fluxes on all processors
#ifdef CMPI
         CALL UPDATER(UU2,VV2,DUMY1,2)
         CALL UPDATER(QX2,QY2,DUMY1,2)
#endif
         CALL GWCE_New_pc(IT,TimeLoc,TimeH)
c...tcm added call to slope limiter         
         IF (LoadEleSlopeLim) THEN
            call check_slopes(it,TimeLoc)
            call apply_slope_limits(ETA2,MNP)
#ifdef CMPI
            CALL UPDATER(ETA2,DUMY1,DUMY2,1)
#endif
         ENDIF         
      ENDIF
C       -------------PREDICTOR-CORRECTOR-GWCE---------------------------

C                         -OR-

C      -------------------GWCE------------------------------------------
      IF(CGWCE_New) THEN
         CALL GWCE_New(IT,ITIME_BGN,TimeLoc,TimeH)
c.... tcm added call to slope limiter         
         IF (LoadEleSlopeLim) THEN
            call check_slopes(it,TimeLoc)
            call apply_slope_limits(ETA2,MNP)
#ifdef CMPI
            CALL UPDATER(ETA2,DUMY1,DUMY2,1)
#endif
         ENDIF         
      ENDIF
C     -------------------GWCE------------------------------------------
!----------------------------------------------------------------------
      end subroutine solveGWCE
!----------------------------------------------------------------------


C******************************************************************************
C                                                                             *
C    Subroutine to compute the elevation using the GWCE formluation           *
C    Re-written to conform to the ADCIRC Theory Report                        *
C                                                                             *
C                            r.l.  06/22/2005                                 *
C******************************************************************************
      SUBROUTINE GWCE_New(IT,ITIME_BGN,TimeLoc,TimeH)
C
#ifdef IEEE_DEBUG
      USE, INTRINSIC :: IEEE_ARITHMETIC
#endif
      USE MOD_SIZES, ONLY : myproc
      USE GLOBAL, ONLY : ETAS, ETA1, ETA2,
     &   ESBIN1, ESBIN2, C2DDI, C3D, CBaroclinic, CGWCE_Advec_C1, H1, H2,
     &   CGWCE_Advec_C2, CGWCE_Advec_NC, CGWCE_LS_2PartQ, CGWCE_LS_2PartSQ,
     &   CGWCE_LS_2PartV, CGWCE_LS_2PartSV, CGWCE_LS_KGQ, CPRECOR,
     &   CSmag_Eh, Smag_Comp_Flag, CTIP, DT, FluxSettlingIT, IFNLCAT,
     &   IFNLCT, IFNLFA, NBFR, NODECODE, NRS, NCCHANGE, IDEN,
     &   NWS, RAMPELEV, RAMPMETE, RES_BC_FLAG,
     &   SMAG_LOWER_LIM, SMAG_UPPER_LIM, TK, NOFF, UU1, VV1, QX1, QY1,
     &   PR1, TiP1, BSX1, BSY1, DUU1, DUV1, DVV1, WSX1, WSY1, VIDBCPDXOH,
     &   VIDBCPDYOH, CORIF, PER, FACE, FF, EFA, EMO, AMIG, PR2,
     &   QN1, EN1, QN0, ElevDisc, QN2, EN0, iLump, BCFLAG_LNM, EN2,
     &   TKM, NPERSEG, NTIP, NNPERBC, IPERCONN, VIDispDXOH,
     &   VIDispDYOH, IFSFM, IFNL_HDP, CGWCE_HDP, CAliDisp, H0, ALPHAL, windlim,
     &   usingDynamicWaterLevelCorrection, dynamicWaterLevelCorrection1,
     &   dynamicWaterLevelCorrectionDelta, RampIntFlux,
     &   gwceHistoryPrevWet
#ifdef CMPI
     &    , dumy1, dumy2, rnp_global
#endif
      USE ADC_CONSTANTS, ONLY: G, RHOWAT0, Bd, Ad, Cs2
      USE MOD_SIZES, ONLY: MNP, MNEI
      USE mod_baroclinic, ONLY: LNM_BC
      use mod_terminate, only: terminate, ADCIRC_EXIT_FAILURE
      USE MESH, ONLY : NE, NP, NM, DP, NNeigh, NeiTab, TotalArea, FDXE,
     &   Areas, NEIMAX, SFAC, nneighele, neitabele, FDYE,
     &   SWITCH_ELTAB_PERBC, SFacEle, SFMYEle, SFMXEle, SFCXEle,
     &   SFCYEle, YCSFacEle, TANPHI, SFCT, TANPHIEle, LBArray_Pointer,
     &   X, Y, CSR_POSITION
      USE BOUNDARIES, ONLY : NETA, NFLUXF, NFLUXB, NFLUXGBC, NFLUXIB, 
     &   NFLUXRBC, NOPE, NVEL, NBD, NBV, LBCODEI, BndLen2O3, NPEBC,
     &   NBOU, NVELL, IBCONN, ISSUBMERGED64, NFLUXIB64_GBL  ! Added for VEW1D  08-11-2022 SB
      USE ITPACKV
      USE NodalAttributes, ONLY :
     &     LoadGeoidOffset, GeoidOffset, EVM, NOLIBF,
     &     TAU0VAR, HighResTimeVaryingTau0, FullDomainTimeVaryingTau0,
     &     CalculateTimeVaryingTau0, LoadAdvectionState, advectlocal,
     &     LoadCondensedNodes, ListCondensedNodes, NListCondensedNodes, ! Added for VEW1D  08-11-2022 SB
     &     CondensedNodes, NNodesListCondensedNodes, NCondensedNodes,                    !
C... DW
     &     LoadAbsLayerSigma, absorblayer_sigma_eta,
     &     absorblayer_sigma_mnx, absorblayer_sigma_mny
      USE SPONGELAYER
C... DW
C... SB
      USE VEW1D, ONLY : ROTATE_AT_CONDENSEDNODES_ALL
      USE WEIR_PAIRS, ONLY : IMPLICIT_WEIR, WEIR_PAIRS_SETUP,
     &   WEIR_PAIRS_SOLVE_LUMPED, WEIR_PAIR_ENTRY, WEIR_PAIRS_LINEARIZE,
     &   WEIR_PAIRS_FINISH, WEIR_PAIRS_SYNC_MARKS, MNEIW, NEITABW,
     &   WEIR_PAIR_BLOCK_JACOBI, WEIR_BLOCKS_ON, ANY_PAIRS
C... SB
#ifdef CMPI
      USE MESSENGER
#endif
      USE MOD_SUBDOMAIN, ONLY : subdomainOn, enforceBN, enforceECB,
     &  checkChange, enforceEOB, enforceEIB, nobn, obn
      USE WIND, ONLY: PRBCKGRND_MH2O, windLimiter
      use mod_logging, only: screenUnit, nscreen, t_log_scope, init_log_scope

!JLW: add subgrid additions
      USE subgrid, ONLY: subgrid_level0, subgrid_level1
     &   , subgridVertList
     &   , gridDepthVertETA1, gridDepthVertETA2
     &   , wetFracVertETA1, wetFracVertETA2
     &   , cadvVertETA2
     &   , dphidt

      IMPLICIT NONE

      INTEGER IE, JN, IJ, I, J, K, L                     !local loop counters
      INTEGER IT, ITIME_BGN
      INTEGER NM1, NM2, NM3, NMI1, NMI2, NMI3
      INTEGER NC1, NC2, NC3, NCEle, NCI, NCJ
      INTEGER NCyc
      INTEGER NBDI
      INTEGER OnDiag, OffDiag

      LOGICAL  DIE
      REAL(8) A00pB00
      REAL(8) BCXAvg, BCYAvg
      REAL(8) BndLenO6NC    !BNDLEN2O3NC, NCBND need to be removed from global.f and put in original GWCE subroutine
      REAL(8) BSXN1, BSXN2, BSXN3, BSYN1, BSYN2, BSYN3, BSXAvg, BSYAvg
      REAL(8) CorifAvg
      REAL(8) DPAvg, GDPAvgOAreaIE4
      REAL(8) DPAvgS0, GDPAvgOAreaIE4_S0
      REAL(8) DispX, DispY, DispXAvg, DispYAvg
      REAL(8) E0N1, E0N2, E0N3, E0XGrad2A, E0YGrad2A
      REAL(8) E1N1, E1N2, E1N3, E1XGrad2A, E1YGrad2A
      REAL(8) E1N1SQ, E1N2SQ, E1N3SQ
      REAL(8) ESN1, ESN2, ESN3, ESAvg
      REAL(8) EVMN1, EVMN2, EVMN3, EVMXGrad, EVMYGrad, EVMAvgODT
      REAL(8) EVMEle, EVMSmag
      REAL(8) GA00DPAvgOAreaIE4
      REAL(8) GHAvg, GHAvgOAreaIE2, GOAreaIE4
      REAL(8) H1N1, H1N2, H1N3, HAvg, H2N
      REAL(8) H2OTotalArea
      REAL(8) LSXXGradA, LSXYGradA, LSYXGradA, LSYYGradA
      REAL(8) LSXXEle, LSXYEle, LSYXEle, LSYYEle
      REAL(8) MsFacR, MsFacLOnDiag, MsFacLOffDiag
      REAL(8) MX, MY, MXAvg, MYAvg
      REAL(8) JXAvg, JYAvg
      REAL(8) Pr1N1, Pr1N2, Pr1N3
      REAL(8) Off1N1, Off1N2, Off1N3 ! water level offsets
      REAL(8) QX1N1, QX1N2, QX1N3, QY1N1, QY1N2, QY1N3, QX1Avg, QY1Avg
      INTEGER NWETCN                    ! wet members of a condensed group
      REAL(8) CDSUMCN, LVSUMCN, E1SUMCN ! sums over its wet members
      REAL(8) SFacAvg, SFmxAvg, SFmyAvg, sfdxfac, sfdyfac 
      REAL(8) SFCXAvg, SFCYAvg, YCFACAvg, SFCXADJ, SFCYADJ, TANPHIAvg
      REAL(8) T0N1,T0N2, T0N3
      REAL(8) Tau0Avg, Tau0QXAvg, Tau0QYAvg
      REAL(8) Tau0XGrad2A, Tau0YGrad2A, Tau0SpaVar
      REAL(8) Hist1, Hist2, Hist3 ! gwceHistoryPrevWet
      REAL(8) TEMP_LV_A1, TEMP_LV_A2, TEMP_LV_A3
      REAL(8) TiPN1, TiPN2, TiPN3
      REAL(8) U1N1,U1N2,U1N3, U1Avg
      REAL(8) V1N1,V1N2,V1N3, V1Avg
      REAL(8) WSXAvg, WSYAvg
      REAL(8) AreaIE, AreaIE2, AreaIE4
      REAL(8) FDX1, FDX2, FDX3, FDY1, FDY2, FDY3
      REAL(8) FDXX1, FDXX2, FDXX3, FDYY1, FDYY2, FDYY3
      REAL(8) TimeLoc, TimeH
      REAL(8) HH1 !jgf46.02 Added for Katrina.
      REAL(8) RDIAG ! jgf48.4619 Seizo parameter for fully explicit mode
      INTEGER :: j12, j13, j21, j23, j31, j32
      REAL(8) :: arg, argj
      REAL(8) :: celerity
      REAL(8) :: etratio
      INTEGER :: ier
      INTEGER :: nbdj
      REAL(8) :: rff
      REAL(8) :: qforcei, qforcej
C...... SB
      REAL(8) :: SX, SY
      INTEGER :: ROT_STATUS
C...... SB
C...... DW
      REAL(8):: SigmaAvg, Tau0Avg_S
      REAL(8):: SgN1_eta, SgN2_eta, SgN3_eta
      REAL(8):: SgN1_mnx, SgN2_mnx, SgN3_mnx
      REAL(8):: SgN1_mny, SgN2_mny, SgN3_mny
      REAL(8):: Tau0SigmaAvg, SigmaQxAvg, SigmaQyAvg
      REAL(8):: AvgSigmaHAbsU, AvgSigmaHAbsV
      REAL(8):: MsFacR_S, MsFacRS_T, MsFacRS_ABC00
      REAL(8):: E0AN1, E0AN2, E0AN3
      REAL(8):: E1AN1, E1AN2, E1AN3
      REAL(8):: E2AN1, E2AN2, E2AN3
      REAL(8):: ESAN1, ESAN2, ESAN3 
      REAL(8):: U1AN1, U1AN2, U1AN3
      REAL(8):: V1AN1, V1AN2, V1AN3
      REAL(8):: ABC00_EAN1, ABC00_EAN2, ABC00_EAN3
      REAL(8):: fwsx1, fwsx2, fwsx3
      REAL(8):: fwsy1, fwsy2, fwsy3
      REAL(8) :: SPM1, SPM2, SPM3 
      LOGICAL :: ETA_SPONGE = .false., GWCE_SPONGE = .false.
      REAL(8) :: Ma2, Cfac = 1.0D0, CfacS0 = 1.0D0
      INTEGER :: NNBB1, NNBB2  ! Added for VEW1D  08-11-2022 SB
      REAL(8):: fBuf          !
!JLW: adding total water depth variable for previous TS
      REAL(8) :: H0N1, H0N2, H0N3
      REAL(8) :: CADV1, CADV2, CADV3
      REAL(8) :: PHIAVG1, PHIAVG2
      REAL(8) :: PHI1N1, PHI1N2, PHI1N3
      REAL(8) :: PHI2N1, PHI2N2, PHI2N3
      REAL(8) :: CUN1, CUN2, CUN3, CVN1, CVN2, CVN3, CUAvg, CVAvg, DHGDT
      INTEGER :: IFNLFAX

      LOG_SCOPE_TRACED("gwce_new", GWCE_TRACING)

      IF ( LoadAbsLayerSigma ) THEN
         IF (NumNodesAbsLayer(1) > 0 ) ETA_SPONGE = .true.
         IF (SUM(NumNodesAbsLayer) > 0 ) GWCE_SPONGE = .true.
      ENDIF
C..... DW

C
C....... DW
C     Switch to the element table to the primary node
      CALL SWITCH_ELTAB_PERBC( IDIREC = 1 ) ;
C.....

      if (subdomainOn.and.enforceBN.eq.2) call checkChange()    ! NCSU Subdomain

C     jgf45.11 Bug fix: calculate the integers OnDiag and OffDiag here
C     instead of inside the GWCE lhs (system matrix) setup, since they
C     are also used in the calculation of the GWCE load vector gwce_lv.

C...  Consistent mass matrix: ILump=0, lumped mass matrix: ILump=1
      OnDiag=(1+ILump)*2        !diagonal coefficient
      OffDiag=(1-ILump)         !off diagonal coefficient
C...
C...  Recompute the GWCE system matrix at the first time step or if any
C...  wetting or drying occurred in the previous time step.
C...
C..... DW, Dev 2019
C.....  if CGWCE_HDP = .true. use H instead of DP in the surface gradient term
      NCIFBLCK: IF(NCChange.GT.0 .or. CGWCE_HDP .or. subgrid_level0) THEN !if any subdomain grid has changed
         NCChange=0
C.....Set up the LHS matrix (for the iterative matrix solver)
         IF ( ILump.eq.0 ) THEN ! default, fully consistent case
            Coef(:,:)=0.0d0
         ELSE ! jgf48.4619: ILump.eq.1, only need the diagonals (Seizo)
            Coefd(:)=0.0d0    ! Only Diagnal
         ENDIF
C
C        jgf47.08 Moved time-varying tau0 subroutine to nodalattr.F
         IF(C2DDI.AND.
     &       ((FullDomainTimeVaryingTau0.or.HighResTimeVaryingTau0)))
     &   THEN
            DO I=1,NP
C              WJP 02.24.2018 Get the infinity norm of the matrix
               TK(I) = max(abs(TKM(1,I))+abs(TKM(3,I)),
     &                     abs(TKM(2,I))+abs(TKM(3,I)))
            ENDDO
            CALL CalculateTimeVaryingTau0(TK, NNeigh, NeiTab, NP)
         ENDIF

         IF(C3D.AND.
     &       ((FullDomainTimeVaryingTau0.or.HighResTimeVaryingTau0)))
     &   THEN
            CALL CalculateTimeVaryingTau0(TK, NNeigh, NeiTab, NP)
         ENDIF

         !jgf48.4619: Added Seizo's handling of Lumping vs non-Lumping
         COEFASSYM : IF ( ILump.eq.0 ) THEN ! default case: fully consistent LHS
            FULLMASS: DO IE=1,NE
               NMI1=NM(IE,1)
               NMI2=NM(IE,2)
               NMI3=NM(IE,3)
               !JLW: add subgrid additions
               IF(subgrid_level0)THEN
                  H1N1 = gridDepthVertETA2(NMI1)
                  H1N2 = gridDepthVertETA2(NMI2)
                  H1N3 = gridDepthVertETA2(NMI3)
                  PHI1N1 = wetFracVertETA1(NMI1)
                  PHI1N2 = wetFracVertETA1(NMI2)
                  PHI1N3 = wetFracVertETA1(NMI3)
                  PHI2N1 = wetFracVertETA2(NMI1)
                  PHI2N2 = wetFracVertETA2(NMI2)
                  PHI2N3 = wetFracVertETA2(NMI3)
                  PHIAVG1 = (PHI1N1+PHI1N2+PHI1N3)/3.d0
                  PHIAVG2 = (PHI2N1+PHI2N2+PHI2N3)/3.d0
               ENDIF
               NC1=NodeCode(NMI1)
               NC2=NodeCode(NMI2)
               NC3=NodeCode(NMI3)
               NCEle=NC1*NC2*NC3*NOFF(IE)

               SFacAvg = SFacEle(IE)
C.... Beg DW/WJP:
               SFmxAvg = SFMXEle(IE) ;
               SFmyAvg = SFMYEle(IE) ;
               sfdxfac = (1 - IFSFM)*SFacAvg + IFSFM*SFmxAvg ; 
               sfdyfac = (1 - IFSFM)*1.0D0  + IFSFM*SFmyAvg ; 
               SFCXAvg = SFCXEle(IE) ;
               SFCYAvg = SFCYEle(IE) ;
               YCFACAvg = YCSFACEle(IE) ;
               SFCXADJ = SFCXAvg/sfdxfac ; 
               SFCYADJ = YCFACAvg*SFCYAvg/sfdyfac ; 
               FDX1 = FDXE(1,IE)*sfdxfac ; !c FDX1=(Y(NM2)-Y(NM3))*SFacAvg !b1
               FDX2 = FDXE(2,IE)*sfdxfac ; !c FDX2=(Y(NM3)-Y(NM1))*SFacAvg !b2
               FDX3 = FDXE(3,IE)*sfdxfac ; !c FDX3=(Y(NM1)-Y(NM2))*SFacAvg !b3
               FDY1 = FDYE(1,IE)*sfdyfac ; !c  FDY1=X(NM3)-X(NM2) !a1
               FDY2 = FDYE(2,IE)*sfdyfac ; !c  FDY2=X(NM1)-X(NM3) !a2
               FDY3 = FDYE(3,IE)*sfdyfac ; !c  FDY3=X(NM2)-X(NM1) !a3
C.... End WJP/DW
               AreaIE2=Areas(IE)
               AreaIE =AreaIE2*0.5d0
               AreaIE4=AreaIE2*2.0d0
!JLW: adding subgrid to water surface elevation gradiant term
               IF(subgrid_level0)THEN
                  DPAvg = (H1N1+H1N2+H1N3)/3.d0
               ELSE
C.... DW, Nov 2019 if IFNL_HDP = 1 use DP + ETA = H in the GWCE
                  DPAvg = (DP(NMI1)+DP(NMI2)+DP(NMI3))/3.d0 +   ! BAVG if GWCE_NL_HDP = .FALSE.
     &              IFNLFA*IFNL_HDP*(ETA2(NMI1) + ! HAVG otherwise
     &              ETA2(NMI2)+ETA2(NMI3))/3.d0 ; 
               ENDIF   
C.....         WJP adjust the dispersion equation through
C              Ali et al. formula
               if (CAliDisp) then
                  Ma2   = G*DPavg/Cs2
                  Cfac = (1.0D0 - 0.25D0*Ma2 - Ad*DPavg**Bd)**2
               endif
               ! DMW 2022/06 Apply slope limiting to gravity
               GA00DPAvgOAreaIE4 = ALPHAL(IE)*A00*G*DPAvg*Cfac/AreaIE4
               Tau0Avg = (Tau0Var(NMI1)+Tau0Var(NMI2)+Tau0Var(NMI3))/3.d0

C........... DW, Absorbing layer
C    
               SigmaAvg = 0.D0 ; Tau0SigmaAvg = 0.D0
               Tau0Avg_S = Tau0Avg
               IF ( ETA_SPONGE ) THEN
                  ! \overline( \sigma ) 
                  SigmaAvg = (absorblayer_sigma_eta(NMI1,1) 
     &                     +  absorblayer_sigma_eta(NMI2,1) 
     &                     +  absorblayer_sigma_eta(NMI3,1))/3.D0

                  ! \overline(\tau_{0} \sigma)
                  Tau0SigmaAvg = (absorblayer_sigma_eta(NMI1,1)*Tau0Var(NMI1)
     &              +  absorblayer_sigma_eta(NMI2,1)*Tau0Var(NMI2)
     &              +  absorblayer_sigma_eta(NMI3,1)*Tau0Var(NMI3))/3.D0

                  Tau0Avg_S = Tau0Avg + 
     &             (A00*2.D0*Tau0SigmaAvg*DT + SigmaAvg)*sponge_dis_mthd
               END IF              
!
               MsFacLOnDiag =OnDiag*AreaIE*(1.d0/DT+Tau0Avg_S/2.d0)/DT/12.d0
               MsFacLOffDiag=OffDiag*AreaIE*(1.d0/DT+Tau0Avg_S/2.d0)/DT/12.d0
!JLW: adding subgrid to the on and off diagonal terms
               IF(subgrid_level0)THEN
!JLW: adding option to turn off dphidt term
                  MSFacLOnDiag = MSFacLOnDiag*PHIAVG2 + OnDiag
     &               *dphidt*AreaIE*((PHIAVG2-PHIAVG1)/2.d0)/DT/DT/12.d0
                  MSFacLOffDiag = MSFacLOffDiag*PHIAVG2 + OffDiag
     &               *dphidt*AreaIE*((PHIAVG2-PHIAVG1)/2.d0)/DT/DT/12.d0
               ENDIF

               ! Use the pre-computed CSR positions
               J12 = CSR_POSITION(IE, 1, 1)
               J13 = CSR_POSITION(IE, 1, 2)
               J21 = CSR_POSITION(IE, 2, 1)
               J23 = CSR_POSITION(IE, 2, 2)
               J31 = CSR_POSITION(IE, 3, 1)
               J32 = CSR_POSITION(IE, 3, 2)

C.........     WJP multiplying by cosine(lat) if doing the 
C              spherical correction 
C              Node-by-Node
               SPM1 = SFCT(NMI1) 
               SPM2 = SFCT(NMI2)
               SPM3 = SFCT(NMI3)
C              Assemble the LHS matrix
               Coef(NMI1,1)  = Coef(NMI1,1)   + (MsFacLOnDiag*SPM1
     &                  + GA00DPAvgOAreaIE4*( SFCXADJ*FDX1*FDX1 +
     &                                        SFCYADJ*FDY1*FDY1) )*NCELE
               Coef(NMI1,J12)= Coef(NMI1,J12) + (MsFacLOffDiag*SPM2
     &                  + GA00DPAvgOAreaIE4*( SFCXADJ*FDX1*FDX2 + 
     &                                        SFCYADJ*FDY1*FDY2) )*NCELE
               Coef(NMI1,J13)= Coef(NMI1,J13) + (MsFacLOffDiag*SPM3
     &                  + GA00DPAvgOAreaIE4*( SFCXADJ*FDX1*FDX3 +
     &                                        SFCYADJ*FDY1*FDY3) )*NCELE

               Coef(NMI2,J21)= Coef(NMI2,J21) + (MsFacLOffDiag*SPM1
     &                  + GA00DPAvgOAreaIE4*( SFCXADJ*FDX2*FDX1 + 
     &                                        SFCYADJ*FDY2*FDY1) )*NCELE
               Coef(NMI2,1)  = Coef(NMI2,1)   + (MsFacLOnDiag*SPM2
     &                  + GA00DPAvgOAreaIE4*( SFCXADJ*FDX2*FDX2 + 
     &                                        SFCYADJ*FDY2*FDY2) )*NCELE
               Coef(NMI2,J23)= Coef(NMI2,J23) + (MsFacLOffDiag*SPM3
     &                  + GA00DPAvgOAreaIE4*( SFCXADJ*FDX2*FDX3 +
     &                                        SFCYADJ*FDY2*FDY3) )*NCELE

               Coef(NMI3,J31)= Coef(NMI3,J31) + (MsFacLOffDiag*SPM1
     &                  + GA00DPAvgOAreaIE4*( SFCXADJ*FDX3*FDX1 + 
     &                                        SFCYADJ*FDY3*FDY1) )*NCELE
               Coef(NMI3,J32)= Coef(NMI3,J32) + (MsFacLOffDiag*SPM2
     &                   + GA00DPAvgOAreaIE4*( SFCXADJ*FDX3*FDX2 +
     &                                        SFCYADJ*FDY3*FDY2) )*NCELE
               Coef(NMI3,1)  = Coef(NMI3,1)   + (MsFacLOnDiag*SPM3
     &                  + GA00DPAvgOAreaIE4*( SFCXADJ*FDX3*FDX3 + 
     &                                        SFCYADJ*FDY3*FDY3) )*NCELE
            ENDDO FULLMASS
         ELSE
            !jgf48.4619: Add Seizo's construction of Lumped LHS matrix
            LUMPEDMASS: DO IE=1,NE ! Make LHS Lumped Matrix
               NMI1=NM(IE,1)
               NMI2=NM(IE,2)
               NMI3=NM(IE,3)
               IF(subgrid_level0)THEN
                  PHI1N1 = wetFracVertETA1(NMI1)
                  PHI1N2 = wetFracVertETA1(NMI2)
                  PHI1N3 = wetFracVertETA1(NMI3)
                  PHI2N1 = wetFracVertETA2(NMI1)
                  PHI2N2 = wetFracVertETA2(NMI2)
                  PHI2N3 = wetFracVertETA2(NMI3)
                  PHIAVG1 = (PHI1N1+PHI1N2+PHI1N3)/3.d0
                  PHIAVG2 = (PHI2N1+PHI2N2+PHI2N3)/3.d0
               ENDIF
               AreaIE2=Areas(IE)
               AreaIE =AreaIE2*0.5d0
               NC1=NodeCode(NMI1)
               NC2=NodeCode(NMI2)
               NC3=NodeCode(NMI3)
               NCEle=NC1*NC2*NC3*NOFF(IE)

               Tau0Avg=(Tau0Var(NMI1)+Tau0Var(NMI2)+Tau0Var(NMI3))/3.d0
C
C.... DW, absorbing layer
               SigmaAvg = 0.D0 ; Tau0sigmaAvg = 0.D0
               Tau0Avg_S = Tau0Avg
               IF ( ETA_SPONGE ) THEN 
                 SigmaAvg = (absorblayer_sigma_eta(NMI1,1) 
     &             +  absorblayer_sigma_eta(NMI2,1) 
     &             +  absorblayer_sigma_eta(NMI3,1))/3.D0
                 Tau0SigmaAvg = (absorblayer_sigma_eta(NMI1,1)*Tau0Var(NMI1)
     &             +  absorblayer_sigma_eta(NMI2,1)*Tau0Var(NMI2)
     &             +  absorblayer_sigma_eta(NMI3,1)*Tau0Var(NMI3))/3.D0

                 Tau0Avg_S = Tau0Avg + 
     &             (A00*2.D0*Tau0SigmaAvg*DT + SigmaAvg)*sponge_dis_mthd
               END IF
               MsFacLOnDiag =OnDiag*AreaIE*(1.d0/DT+Tau0Avg_S/2.d0)/DT/12.d0
               IF(subgrid_level0)THEN
                  MsFacLOnDiag = MsFacLOnDiag*PHIAVG2 + OnDiag
     &               *dphidt*AreaIE*((PHIAVG2-PHIAVG1)/2.d0)/DT/DT/12.d0
               ENDIF
C.............DW
C.........     WJP multiplying by cosine(lat) if doing the 
C              spherical correction 
C              Node-by-Node
               SPM1 = SFCT(NMI1) 
               SPM2 = SFCT(NMI2)
               SPM3 = SFCT(NMI3)

               Coefd(NMI1) = Coefd(NMI1) + MsFacLOnDiag*SPM1*NCELE
               Coefd(NMI2) = Coefd(NMI2) + MsFacLOnDiag*SPM2*NCELE
               Coefd(NMI3) = Coefd(NMI3) + MsFacLOnDiag*SPM3*NCELE
            ENDDO LUMPEDMASS
         ENDIF COEFASSYM 

C...  Modify the matrix "COEF" by imposing the elevation specified
C...  boundary conditions while maintaining the symmetry of the system

         IF (ILump.eq.0) THEN
#ifdef CMPI
            EP = PSDOT(NP,Coef(:,1),Coef(:,1))
            EP = SQRT(RNP_GLOBAL*EP)
#else
            EP=0.0D0
            DO I=1,NP
               EP=EP+Coef(I,1)*Coef(I,1)
            ENDDO
            EP=SQRT(EP/NP)
#endif
c...        for each elevation specified boundary node, zero all off diagonal
c...        terms on the row and set diagnoal term to EP
            DO I=1,NETA
               Coef(NBD(I),1)=EP
               DO J=2,NNEIGH(NBD(I))
                  Coef(NBD(I),J)=0.0d0
               ENDDO
            ENDDO
c...        for each elevation specified boundary node, zero all off diagonal
c...        terms on the column but save these to be multiplied by the
c...        boundary value and subtracted from the RHS
            OBCCoef = 0.d0 !jgf53.dev: later code assumes this is initialized to zero
            DO I=1,NETA
               DO J=2,NNeigh(NBD(I))
                  DO IJ=2,NNeigh(NeiTab(NBD(I),J))
                     IF(NBD(I).EQ.NeiTab(NeiTab(NBD(I),J),IJ)) THEN
                        OBCCoef(I,J-1)=Coef(NeiTab(NBD(I),J),IJ)
                        Coef(NeiTab(NBD(I),J),IJ)=0.0d0
                     ENDIF
                  ENDDO
               ENDDO
            ENDDO
C.....   DW
            CALL UPDATE_COEF_PERBCSL_CONSISTENT() ;
C.....   DW
C.....      Check that all the diagonal elements in "COEF" are > 0.
            DIE = .FALSE.
            DO I=1,NP
               IF(COEF(I,1).EQ.0.d0) COEF(I,1)=EP
               IF(COEF(I,1).LT.0.d0) THEN                  
                  IF(NSCREEN.NE.0.AND.MYPROC.EQ.0)
     &              WRITE(ScreenUnit,1019) I,COEF(I,1)
                  WRITE(16,1019) I,COEF(I,1)
                  DIE = .TRUE.
               ENDIF
            ENDDO
            IF (DIE) THEN
               ! jgfdebug
               open(899,file='debug.txt',status='replace',action='write')
                  do i=1,np
                     if (coef(i,1).lt.0.d0) then
                        do j=2,nneighele(i)
                           if (neitabele(i,j).ne.0) then
                              write(6,
     & '("Node ",i0," element ",i0," area=",f15.7)') i, j,
     &  areas(neitabele(i,j))
                           endif
                        enddo
                     endif
                  enddo
               close(899)
               ! end jgfdebug
               CALL terminate(exit_code=ADCIRC_EXIT_FAILURE,
     &            message='Diagonal term in GWCE equation is '
     &                   //'<= 0 for at least one node')
            ENDIF

         ELSE  ! jgf48.4619: include Seizo's changes for lumped LHS

            ! Seizo: Explicit scheme can solve localy. (the efect is small?)
            EP=0.0D0
            DO I=1,NP
               EP=EP+Coefd(I)*Coefd(I)
            ENDDO
            EP=SQRT(EP/NP)

            ! set diagonal term to EP
            DO I=1,NETA
               Coefd(NBD(I))=EP
            ENDDO
C......  DW
            CALL UPDATE_COEF_PERBCSL_LUMPED() ;
C......  DW
C.....      Check that all the diagonal elements in "COEFD" are > 0.
            DIE = .FALSE.
            DO I=1,NP
               IF(COEFD(I).EQ.0.d0) COEFD(I)=EP
               IF(COEFD(I).LT.0.d0) THEN
                  IF(NSCREEN.NE.0.AND.MYPROC.EQ.0)
     &              WRITE(ScreenUnit,1019) I,COEFD(I)
                  WRITE(16,1019) I,COEFD(I)
 1019             FORMAT(/,1X,'!!!!!!!!  ERROR  !!!!!!!',
     &              /,1X,'THE DIAGONAL TERM IN THE EQUATION FOR NODE ',I10,
     &                '= ',E15.6,' AND IS <= 0',/)
                  DIE = .TRUE.
               ENDIF
            ENDDO
            IF (DIE) CALL terminate(exit_code=ADCIRC_EXIT_FAILURE,
     &         message='Diagonal term in GWCE equation is '
     &                //'<= 0 for at least one node')
         ENDIF
      ENDIF NCIFBLCK                    !End of GWCE matrix setup
C...
C...  Compute the GWCE load vector GWCE_LV
C...  This is done primarily element by element by forming
C...  temporary vectors and then assembling at the end.
C...  This has been set up to unroll loops to optimize performance
C...  on vector processors.
C...
C...  Elevation and flux boundary conditions are imposed after the
C...  element by element assembly section.
C...

C...  Initialize variables to zero if these forcings are not used
      IF((NWS.NE.0).OR.(NRS.NE.0)) THEN
      ELSE
        WSXAvg=0.d0
        WSYAvg=0.d0
        Pr1N1=0.d0
        Pr1N2=0.d0
        Pr1N3=0.d0
      ENDIF

      ! jgf: Adding support for water level offset as a pseudo
      ! barometric pressure
      if (usingDynamicWaterLevelCorrection.eqv..false.) then
         Off1N1 = 0.d0
         Off1N2 = 0.d0
         Off1N3 = 0.d0
      endif

      IF (CTIP) THEN
      ELSE
        TiPN1=0.d0
        TiPN2=0.d0
        TiPN3=0.d0
      ENDIF

      IF(C3D) THEN
      ELSE
        DispXAvg=0.d0
        DispYAvg=0.d0
      ENDIF

      IF(CBaroclinic) THEN
      ELSE
        BCXAvg=0.d0
        BCYAvg=0.d0
      ENDIF

C...  Compute the Lateral Stress Field using the 2 Part velocity approach (nonsymmetric or symmetric)

      IF ((CGWCE_LS_2PartV).OR.(CGWCE_LS_2PartSV)) THEN

         DO I=1,NP
            LSXX(I)=0.d0
            LSXY(I)=0.d0
            LSYX(I)=0.d0
            LSYY(I)=0.d0
         ENDDO

         DO IE=1,NE
            NM1=NM(IE,1)
            NM2=NM(IE,2)
            NM3=NM(IE,3)
            NC1=NODECODE(NM1)
            NC2=NODECODE(NM2)
            NC3=NODECODE(NM3)
            NCEle=NC1*NC2*NC3*NOFF(IE)
            SFacAvg = SFacEle(IE)
            SFmxAvg=SFMXEle(IE) ;
            SFmyAvg=SFMYEle(IE) ;
            sfdxfac=(1 - IFSFM)*SFacAvg + IFSFM*SFmxAvg ; 
            sfdyfac=(1 - IFSFM)*1.0D0  + IFSFM*SFmyAvg ;            
C........ BEG DW:
            FDX1 = FDXE(1,IE)*sfdxfac ; 
            FDX2 = FDXE(2,IE)*sfdxfac ; 
            FDX3 = FDXE(3,IE)*sfdxfac ; 
            FDY1 = FDYE(1,IE)*sfdyfac ; 
            FDY2 = FDYE(2,IE)*sfdyfac ; 
            FDY3 = FDYE(3,IE)*sfdyfac ; 
C........ END DW:
            LSXXGradA=(UU1(NM1)*FDX1+UU1(NM2)*FDX2+UU1(NM3)*FDX3)/2.d0   !A*DUDX
            LSXYGradA=(UU1(NM1)*FDY1+UU1(NM2)*FDY2+UU1(NM3)*FDY3)/2.d0   !A*DUDY
            LSYXGradA=(VV1(NM1)*FDX1+VV1(NM2)*FDX2+VV1(NM3)*FDX3)/2.d0   !A*DVDX
            LSYYGradA=(VV1(NM1)*FDY1+VV1(NM2)*FDY2+VV1(NM3)*FDY3)/2.d0   !A*DVDY
            EVMEle=NCEle*(EVM(NM1)+EVM(NM2)+EVM(NM3))/3.d0
            !
            ! If using Smagorinski vertically-integrated lateral stress coefficient
            IF ((CSmag_Eh).or.(Smag_Comp_Flag)) THEN  
               EVMSmag=EVMEle*
     &             sqrt((LSXXGradA-LSYYGradA)*(LSXXGradA-LSYYGradA)
     &                 +(LSYXGradA+LSXYGradA)*(LSYXGradA+LSXYGradA))
               !tcm v52.30.01 added test for limits
               IF(Smag_Comp_Flag) then
                  IF (EVMSmag .gt. SMAG_UPPER_LIM) EVMSmag = SMAG_UPPER_LIM
                  IF (EVMSmag .lt. SMAG_LOWER_LIM) EVMSmag = SMAG_LOWER_LIM
               ENDIF
               EVMEle=EVMSmag
            ENDIF
            LSXXEle = LSXXGradA*EVMEle
            LSXX(NM1)=LSXX(NM1)+LSXXEle
            LSXX(NM2)=LSXX(NM2)+LSXXEle
            LSXX(NM3)=LSXX(NM3)+LSXXEle
            LSXYEle = LSXYGradA*EVMEle
            LSXY(NM1)=LSXY(NM1)+LSXYEle
            LSXY(NM2)=LSXY(NM2)+LSXYEle
            LSXY(NM3)=LSXY(NM3)+LSXYEle
            LSYXEle = LSYXGradA*EVMEle
            LSYX(NM1)=LSYX(NM1)+LSYXEle
            LSYX(NM2)=LSYX(NM2)+LSYXEle
            LSYX(NM3)=LSYX(NM3)+LSYXEle
            LSYYEle = LSYYGradA*EVMEle
            LSYY(NM1)=LSYY(NM1)+LSYYEle
            LSYY(NM2)=LSYY(NM2)+LSYYEle
            LSYY(NM3)=LSYY(NM3)+LSYYEle
         ENDDO

         DO I=1,NP
            IF(TotalArea(I).NE.0.) THEN


!JLW: adding subgrid to velocity based lateral stress
               IF(subgrid_level0)THEN
                  H2N = gridDepthVertETA2(I)
               ELSE
C..............DMW202401 Use saved H2
                  H2N= H2(I)
               ENDIF
               H2OTotalArea=H2N/TotalArea(I)

               IF (CGWCE_LS_2PartV) THEN          !nonsymmetric
                  LSXX(I)=H2OTotalArea*LSXX(I)
                  LSXY(I)=H2OTotalArea*LSXY(I)
                  LSYX(I)=H2OTotalArea*LSYX(I)
                  LSYY(I)=H2OTotalArea*LSYY(I)
               ENDIF
               IF (CGWCE_LS_2PartSV) THEN         !symmetric
                  LSXX(I)=H2OTotalArea*LSXX(I)
                  LSXY(I)=0.5d0*H2OTotalArea*(LSXY(I)+LSYX(I))
                  LSYX(I)=LSXY(I)
                  LSYY(I)=H2OTotalArea*LSYY(I)
               ENDIF
            ELSE
               LSXX(I)=0.d0
               LSXY(I)=0.d0
               LSYX(I)=0.d0
               LSYY(I)=0.d0
            ENDIF
         ENDDO

      ENDIF

C...  Compute the Lateral Stress Field using the 2 Part flux approach (nonsymmetric or symmetric)

      IF ((CGWCE_LS_2PartQ).OR.(CGWCE_LS_2PartSQ)) THEN

         DO I=1,NP
            LSXX(I)=0.d0
            LSXY(I)=0.d0
            LSYX(I)=0.d0
            LSYY(I)=0.d0
         ENDDO

         DO IE=1,NE
            NM1=NM(IE,1)
            NM2=NM(IE,2)
            NM3=NM(IE,3)
!JLW: add subgrid wet/dry to lateral stress term so we can use Smag
            NC1=NODECODE(NM1)
            NC2=NODECODE(NM2)
            NC3=NODECODE(NM3)
            NCEle=NC1*NC2*NC3*NOFF(IE)
            SFacAvg = SFacEle(IE)
C..... Beg DW:
            SFmxAvg=SFMXEle(IE) ;
            SFmyAvg=SFMYEle(IE) ;
            sfdxfac=(1 - IFSFM)*SFacAvg + IFSFM*SFmxAvg ; 
            sfdyfac=(1 - IFSFM)*1.0D0  + IFSFM*SFmyAvg ;            

            FDX1 = FDXE(1,IE)*sfdxfac ; 
            FDX2 = FDXE(2,IE)*sfdxfac ; 
            FDX3 = FDXE(3,IE)*sfdxfac ; 
            FDY1 = FDYE(1,IE)*sfdyfac ; 
            FDY2 = FDYE(2,IE)*sfdyfac ; 
            FDY3 = FDYE(3,IE)*sfdyfac ; 
C..... End DW
            EVMEle = NCEle*(EVM(NM1)+EVM(NM2)+EVM(NM3))/3.d0
            IF ((CSmag_Eh).or.(Smag_Comp_Flag)) THEN  !If using Smagorinski vertically-integrated lateral stress coefficient
               LSXXGradA=(UU1(NM1)*FDX1+UU1(NM2)*FDX2+UU1(NM3)*FDX3)/2.d0
               LSXYGradA=(UU1(NM1)*FDY1+UU1(NM2)*FDY2+UU1(NM3)*FDY3)/2.d0
               LSYXGradA=(VV1(NM1)*FDX1+VV1(NM2)*FDX2+VV1(NM3)*FDX3)/2.d0
               LSYYGradA=(VV1(NM1)*FDY1+VV1(NM2)*FDY2+VV1(NM3)*FDY3)/2.d0
               EVMSmag=EVMEle*
     &            sqrt((LSXXGradA-LSYYGradA)*(LSXXGradA-LSYYGradA)
     &                +(LSYXGradA+LSXYGradA)*(LSYXGradA+LSXYGradA))
               ! tcm v52.30.01 added test for limits
               IF(Smag_Comp_Flag) then
                  IF (EVMSmag .gt. SMAG_UPPER_LIM) EVMSmag = SMAG_UPPER_LIM
                  IF (EVMSmag .lt. SMAG_LOWER_LIM) EVMSmag = SMAG_LOWER_LIM
               ENDIF
               EVMEle=EVMSmag
            ENDIF
            LSXXGradA=(QX1(NM1)*FDX1+QX1(NM2)*FDX2+QX1(NM3)*FDX3)/2.d0
            LSXYGradA=(QX1(NM1)*FDY1+QX1(NM2)*FDY2+QX1(NM3)*FDY3)/2.d0
            LSYXGradA=(QY1(NM1)*FDX1+QY1(NM2)*FDX2+QY1(NM3)*FDX3)/2.d0
            LSYYGradA=(QY1(NM1)*FDY1+QY1(NM2)*FDY2+QY1(NM3)*FDY3)/2.d0
            LSXXEle = LSXXGradA*EVMEle
            LSXX(NM1)=LSXX(NM1)+LSXXEle
            LSXX(NM2)=LSXX(NM2)+LSXXEle
            LSXX(NM3)=LSXX(NM3)+LSXXEle
            LSXYEle = LSXYGradA*EVMEle
            LSXY(NM1)=LSXY(NM1)+LSXYEle
            LSXY(NM2)=LSXY(NM2)+LSXYEle
            LSXY(NM3)=LSXY(NM3)+LSXYEle
            LSYXEle = LSYXGradA*EVMEle
            LSYX(NM1)=LSYX(NM1)+LSYXEle
            LSYX(NM2)=LSYX(NM2)+LSYXEle
            LSYX(NM3)=LSYX(NM3)+LSYXEle
            LSYYEle = LSYYGradA*EVMEle
            LSYY(NM1)=LSYY(NM1)+LSYYEle
            LSYY(NM2)=LSYY(NM2)+LSYYEle
            LSYY(NM3)=LSYY(NM3)+LSYYEle
         ENDDO

         DO I=1,NP
            IF(TotalArea(I).NE.0.) THEN
               IF (CGWCE_LS_2PartQ) THEN          !nonsymmetric
                  LSXX(I)=LSXX(I)/TotalArea(I)
                  LSXY(I)=LSXY(I)/TotalArea(I)
                  LSYX(I)=LSYX(I)/TotalArea(I)
                  LSYY(I)=LSYY(I)/TotalArea(I)
               ENDIF
               IF (CGWCE_LS_2PartSQ) THEN         !symmetric
                  LSXX(I)=LSXX(I)/TotalArea(I)
                  LSXY(I)=0.5d0*(LSXY(I)+LSYX(I))/TotalArea(I)
                  LSYX(I)=LSXY(I)
                  LSYY(I)=LSYY(I)/TotalArea(I)
               ENDIF
            ELSE
               LSXX(I)=0.d0
               LSXY(I)=0.d0
               LSYX(I)=0.d0
               LSYY(I)=0.d0
            ENDIF
         ENDDO

      ENDIF
      
#ifdef CMPI
      IF ((CGWCE_LS_2PartQ).OR.(CGWCE_LS_2PartSQ).OR.(CGWCE_LS_2PartV).OR.(CGWCE_LS_2PartSV)) THEN
         CALL UPDATER(LSXX,LSXY,DUMY1,2)
         CALL UPDATER(LSYX,LSYY,DUMY1,2)
      ENDIF
#endif

C...  Assemble the GWCE RHS except for the boundary integral terms

      IF (gwceHistoryPrevWet.AND..NOT.ALLOCATED(NCEleOld)) THEN
         ALLOCATE(NCEleOld(NE))
         NCEleOld(:) = -1
      ENDIF

      DO IE=1,NE

C...     Set nodal values for each element

Corbitt 120322: Localized Advection
        IF (LoadAdvectionState) CALL ADVECTLOCAL(IE)

         NM1=NM(IE,1)
         NM2=NM(IE,2)
         NM3=NM(IE,3)
         NC1=NODECODE(NM1)
         NC2=NODECODE(NM2)
         NC3=NODECODE(NM3)
!JLW: moving NCEle calulation further down. 
!DW: uncomment line NCELE =  below to make the subgrid code run  
         NCELE=NC1*NC2*NC3*NOFF(IE)
         E0N1=ETA1(NM1)
         E0N2=ETA1(NM2)
         E0N3=ETA1(NM3)
         E1N1=ETA2(NM1)
         E1N2=ETA2(NM2)
         E1N3=ETA2(NM3)
         E1N1SQ=E1N1*E1N1
         E1N2SQ=E1N2*E1N2
         E1N3SQ=E1N3*E1N3
         ESN1=ETAS(NM1)
         ESN2=ETAS(NM2)
         ESN3=ETAS(NM3)
         U1N1=UU1(NM1)
         U1N2=UU1(NM2)
         U1N3=UU1(NM3)
         V1N1=VV1(NM1)
         V1N2=VV1(NM2)
         V1N3=VV1(NM3)
         QX1N1=QX1(NM1)
         QX1N2=QX1(NM2)
         QX1N3=QX1(NM3)
         QY1N1=QY1(NM1)
         QY1N2=QY1(NM2)
         QY1N3=QY1(NM3)

!JLW: similar to the LHS, look up wet area fraction, grid averaged water
!depth, and advection
        IF(subgrid_level0)THEN
            H0N1 = gridDepthVertETA1(NM1)
            H0N2 = gridDepthVertETA1(NM2)
            H0N3 = gridDepthVertETA1(NM3)
            H1N1 = gridDepthVertETA2(NM1)
            H1N2 = gridDepthVertETA2(NM2)
            H1N3 = gridDepthVertETA2(NM3)
            IF(subgrid_level1)THEN
               CADV1 = cadvVertETA2(NM1)
               CADV2 = cadvVertETA2(NM2)
               CADV3 = cadvVertETA2(NM3)
            ENDIF
            PHI1N1 = wetFracVertETA1(NM1)
            PHI1N2 = wetFracVertETA1(NM2)
            PHI1N3 = wetFracVertETA1(NM3)
            PHI2N1 = wetFracVertETA2(NM1)
            PHI2N2 = wetFracVertETA2(NM2)
            PHI2N3 = wetFracVertETA2(NM3)
            PHIAVG1 = (PHI1N1+PHI1N2+PHI1N3)/3.d0
            PHIAVG2 = (PHI2N1+PHI2N2+PHI2N3)/3.d0
         ELSE

C...........DMW202401 Use saved H2, H1
            H0N1=H1(NM1)
            H0N2=H1(NM2)
            H0N3=H1(NM3) 

C...........DMW202401 Use saved H2
            H1N1=H2(NM1)
            H1N2=H2(NM2)
            H1N3=H2(NM3)
            NCELE=NC1*NC2*NC3*NOFF(IE)
         ENDIF
         EVMN1=EVM(NM1)
         EVMN2=EVM(NM2)
         EVMN3=EVM(NM3)
         T0N1=Tau0Var(NM1)
         T0N2=Tau0Var(NM2)
         T0N3=Tau0Var(NM3)
C..... SB 2022-09-14
C        Rorate the velocity and flux vectors at the condensed nodes
C        so that they align with the stream direction
         IF (LoadCondensedNodes) THEN
            CALL ROTATE_AT_CONDENSEDNODES_ALL
     &        (NM1,NM2,NM3,
     &         U1N1,V1N1,U1N2,V1N2,U1N3,V1N3,
     &         QX1N1,QY1N1,QX1N2,QY1N2,QX1N3,QY1N3,
     &         ROT_STATUS)
         ENDIF
C..... SB
C
C.... DW: begin ! absorbing layer
C 
         E0AN1 = 0.D0 ; E0AN2 = 0.D0 ; E0AN3 = 0.D0 ;
         E1AN1 = 0.D0 ; E1AN2 = 0.D0 ; E1AN3 = 0.D0 ;
         E2AN1 = 0.D0 ; E2AN2 = 0.D0 ; E2AN3 = 0.D0 ;
         ESAN1 = 0.D0 ; ESAN2 = 0.D0 ; ESAN3 = 0.D0 ;
 
         ABC00_EAN1 = 0.D0 ; 
         ABC00_EAN2 = 0.D0 ;
         ABC00_EAN3 = 0.D0 ;

         U1AN1 = 0.D0 ; U1AN2 = 0.D0 ; U1AN3 = 0.D0 ;
         V1AN1 = 0.D0 ; V1AN2 = 0.D0 ; V1AN3 = 0.D0 ;

         SgN1_eta = 0.D0 ; SgN2_eta = 0.D0 ; SgN3_eta = 0.D0 ;
         SgN1_mnx = 0.D0 ; SgN2_mnx = 0.D0 ; SgN3_mnx = 0.D0 ;
         SgN1_mny = 0.D0 ; SgN2_mny = 0.D0 ; SgN3_mny = 0.D0 ;
  
         IF ( GWCE_SPONGE ) THEN 
            SgN1_eta = absorblayer_sigma_eta(NM1,1) ; 
            SgN2_eta = absorblayer_sigma_eta(NM2,1) ; 
            SgN3_eta = absorblayer_sigma_eta(NM3,1) ;

            SgN1_mnx = absorblayer_sigma_mnx(NM1,1) ; 
            SgN2_mnx = absorblayer_sigma_mnx(NM2,1) ; 
            SgN3_mnx = absorblayer_sigma_mnx(NM3,1) ;

            SgN1_mny = absorblayer_sigma_mny(NM1,1) ; 
            SgN2_mny = absorblayer_sigma_mny(NM2,1) ; 
            SgN3_mny = absorblayer_sigma_mny(NM3,1) ;

            E0AN1 = eta0_abslayer(NM1) ;
            E0AN2 = eta0_abslayer(NM2) ; 
            E0AN3 = eta0_abslayer(NM3) ; 

            E1AN1 = eta1_abslayer(NM1) ; 
            E1AN2 = eta1_abslayer(NM2) ; 
            E1AN3 = eta1_abslayer(NM3) ; 

            E2AN1 = eta2_abslayer(NM1) ;
            E2AN2 = eta2_abslayer(NM2) ; 
            E2AN3 = eta2_abslayer(NM3) ;

            ESAN1 = E2AN1 - E0AN1 ;
            ESAN2 = E2AN2 - E0AN2 ;
            ESAN3 = E2AN3 - E0AN3 ;

            ABC00_EAN1 = A00*E2AN1 + B00*E1AN1 + C00*E0AN1 ; 
            ABC00_EAN2 = A00*E2AN2 + B00*E1AN2 + C00*E0AN2 ; 
            ABC00_EAN3 = A00*E2AN3 + B00*E1AN3 + C00*E0AN3 ; 

            U1AN1 = uu1_abslayer(NM1) ; 
            U1AN2 = uu1_abslayer(NM2) ; 
            U1AN3 = uu1_abslayer(NM3) ; 
 
            V1AN1 = vv1_abslayer(NM1) ;
            V1AN2 = vv1_abslayer(NM2) ;
            V1AN3 = vv1_abslayer(NM3) ;          
         END IF
C
         IF ((NWS.NE.0).OR.(NRS.NE.0)) THEN     !wind or radiation stress
            Pr1N1=PR1(NM1)
            Pr1N2=PR1(NM2)
            Pr1N3=PR1(NM3)

            !c Pressure c!
            IF ( NO_MET_IN_SPONGE ) THEN
               IF ( absorblayer_sigma_eta(NM1,1) > 1.0e-9 ) THEN
                  Pr1N1 = PRBCKGRND_MH2O
               END IF
               IF ( absorblayer_sigma_eta(NM2,1) > 1.0e-9 ) THEN
                  Pr1N2 = PRBCKGRND_MH2O
               END IF
               IF ( absorblayer_sigma_eta(NM3,1) > 1.0e-9 ) THEN
                  Pr1N3 = PRBCKGRND_MH2O
               END IF
            END IF
         ENDIF
C ....,... END DW
C
         ! jgf: Adding support for water level offset as a pseudo barometric
         ! pressure
         if (usingDynamicWaterLevelCorrection.eqv..true.) then
            Off1N1 = dynamicWaterLevelCorrection1(NM1)
            Off1N2 = dynamicWaterLevelCorrection1(NM2)
            Off1N3 = dynamicWaterLevelCorrection1(NM3)
         endif
         IF (CTIP) THEN                        !tidal potential
            TiPN1=TiP1(NM1)
            TiPN2=TiP1(NM2)
            TiPN3=TiP1(NM3)
         ENDIF
         IF (C2DDI) THEN                       !2D bottom friction
            !WJP taking into account the symmetrical friction matrix
            ! CPB: added resynthesized tidal velocity option
            BSXN1 = TKM(1,NM1)*QX1N1 + TKM(3,NM1)*QY1N1
            BSYN1 = TKM(3,NM1)*QX1N1 + TKM(2,NM1)*QY1N1
            BSXN2 = TKM(1,NM2)*QX1N2 + TKM(3,NM2)*QY1N2
            BSYN2 = TKM(3,NM2)*QX1N2 + TKM(2,NM2)*QY1N2
            BSXN3 = TKM(1,NM3)*QX1N3 + TKM(3,NM3)*QY1N3
            BSYN3 = TKM(3,NM3)*QX1N3 + TKM(2,NM3)*QY1N3
         ENDIF         
         IF (C3D) THEN                         !3D bottom friction
            BSXN1=BSX1(NM1)
            BSXN2=BSX1(NM2)
            BSXN3=BSX1(NM3)
            BSYN1=BSY1(NM1)
            BSYN2=BSY1(NM2)
            BSYN3=BSY1(NM3)
         ENDIF

         AreaIE2=Areas(IE)               !2A
         AreaIE=AreaIE2/2.d0             ! A
         AreaIE4=2.d0*AreaIE2            !4A
         SFacAvg= SFacEle(IE)
C..... DW
         ! derivative: accomodate corrected spherical coordinate
         SFmxAvg=SFMXEle(IE)  ;
         SFmyAvg=SFMYEle(IE) ;
         sfdxfac=(1 - IFSFM)*SFacAvg + IFSFM*SFmxAvg ; 
         sfdyfac=(1 - IFSFM)*1.0D0  + IFSFM*SFmyAvg ; 
         ! continuity
         SFCXAvg=SFCXEle(IE) ;
         SFCYAvg=SFCYEle(IE) ;
         YCFACAvg=YCSFACEle(IE) ;
         TANPHIAvg=TANPHIEle(IE) ; 
         SFCXADJ = SFCXAvg/sfdxfac ; 
         SFCYADJ = YCFACAvg*SFCYAvg/sfdyfac ; 

         FDX1 = FDXE(1,IE)*sfdxfac ; !c dx/dlambda*b1*2A
         FDX2 = FDXE(2,IE)*sfdxfac ; !c dx/dlambda*b2*2A
         FDX3 = FDXE(3,IE)*sfdxfac ; !c dx/dlambda*b3*2A
         FDY1 = FDYE(1,IE)*sfdyfac ; !c dy/dphi*a1*2A
         FDY2 = FDYE(2,IE)*sfdyfac ; !c dy/dphi*a1*2A
         FDY3 = FDYE(3,IE)*sfdyfac ; !c dy/dphi*a1*2A
C..... DW

C...     Compute part of several spatial gradients for use below

         E0XGrad2A = 0.0d0
         E0YGrad2A = 0.0d0
         IF (ILump.eq.0) THEN
            E0XGrad2A=E0N1*FDX1+E0N2*FDX2+E0N3*FDX3        !2*Area*deta0/dx
            E0YGrad2A=E0N1*FDY1+E0N2*FDY2+E0N3*FDY3        !2*Area*deta0/dy
         ENDIF
         E1XGrad2A=E1N1*FDX1+E1N2*FDX2+E1N3*FDX3        !2*Area*deta1/dx
         E1YGrad2A=E1N1*FDY1+E1N2*FDY2+E1N3*FDY3        !2*Area*deta1/dy
         Tau0XGrad2A=T0N1*FDX1+T0N2*FDX2+T0N3*FDX3      !2*Area*dTau0/dx
         Tau0YGrad2A=T0N1*FDY1+T0N2*FDY2+T0N3*FDY3      !2*Area*dTau0/dy

C...... BEG: DW, Nov 2019
         Tau0XGrad2A=SFCXADJ*Tau0XGrad2A      !2*Area*dTau0/dx
         Tau0YGrad2A=SFCYADJ*Tau0YGrad2A      !2*Area*dTau0/dy
C...... END DW

C...     Compute the Kolar & Gray lateral stress term extended for spatially varying EVM
C...     ********     Need to think about this more: DW ********
C...     ********     Kolar & Gray does not seem to be suitable for  
C...     ********     the spherical coordinates        
         IF(CGWCE_LS_KGQ) THEN
            EVMXGrad=(EVMN1*FDX1+EVMN2*FDX2+EVMN3*FDX3)/AreaIE2
            EVMYGrad=(EVMN1*FDY1+EVMN2*FDY2+EVMN3*FDY3)/AreaIE2
            EVMAvgODT=((EVMN1+EVMN2+EVMN3)/3.d0)/DT
!           Subgrid continuity: div(Q) = -phi*dzeta/dt
            IF(subgrid_level0)THEN
            MX=(EVMXGrad*(QX1N1*FDX1+QX1N2*FDX2+QX1N3*FDX3)
     &         +EVMYGrad*(QY1N1*FDX1+QY1N2*FDX2+QY1N3*FDX3)
     &         -EVMAvgODT*(PHI2N1*ESN1*FDX1+PHI2N2*ESN2*FDX2
     &                    +PHI2N3*ESN3*FDX3))/AreaIE2
            MY=(EVMXGrad*(QX1N1*FDY1+QX1N2*FDY2+QX1N3*FDY3)
     &         +EVMYGrad*(QY1N1*FDY1+QY1N2*FDY2+QY1N3*FDY3)
     &         -EVMAvgODT*(PHI2N1*ESN1*FDY1+PHI2N2*ESN2*FDY2
     &                    +PHI2N3*ESN3*FDY3))/AreaIE2
            ELSE
            MX=(EVMXGrad*(QX1N1*FDX1+QX1N2*FDX2+QX1N3*FDX3)
     &         +EVMYGrad*(QY1N1*FDX1+QY1N2*FDX2+QY1N3*FDX3)
     &         -EVMAvgODT*(ESN1*FDX1+ESN2*FDX2+ESN3*FDX3))/AreaIE2
            MY=(EVMXGrad*(QX1N1*FDY1+QX1N2*FDY2+QX1N3*FDY3)
     &         +EVMYGrad*(QY1N1*FDY1+QY1N2*FDY2+QY1N3*FDY3)
     &         -EVMAvgODT*(ESN1*FDY1+ESN2*FDY2+ESN3*FDY3))/AreaIE2
            ENDIF
         ENDIF

C...     Compute the remainder of the 2 Part lateral stress terms

         IF((CGWCE_LS_2PartQ).OR.(CGWCE_LS_2PartV) .OR.
     &        (CGWCE_LS_2PartSQ).OR.(CGWCE_LS_2PartSV)) THEN
C           X-direction
            LSXYEle = (LSXY(NM1)+LSXY(NM2)+LSXY(NM3))/3.d0
            LSYXEle = (LSYX(NM1)+LSYX(NM2)+LSYX(NM3))/3.d0
            MX=(LSXX(NM1)*FDX1+LSXX(NM2)*FDX2+LSXX(NM3)*FDX3
     &         +LSXY(NM1)*FDY1+LSXY(NM2)*FDY2+LSXY(NM3)*FDY3)/AreaIE2
     &         -TANPHIAvg*(LSXYEle + LSYXEle)
C           Y-direction 
            LSXXEle = (LSXX(NM1)+LSXX(NM2)+LSXX(NM3))/3.d0
            LSYYEle = (LSYY(NM1)+LSYY(NM2)+LSYY(NM3))/3.d0
            MY=(LSYX(NM1)*FDX1+LSYX(NM2)*FDX2+LSYX(NM3)*FDX3
     &         +LSYY(NM1)*FDY1+LSYY(NM2)*FDY2+LSYY(NM3)*FDY3)/AreaIE2
     &         +TANPHIAvg*(LSXXEle - LSYYEle)
         ENDIF

C...     Compute the spatial gradients of the velocity dispersion terms if 3D

         IF (C3D) THEN                         !3D bottom friction
            DispX = (DUU1(NM1)*FDX1+DUU1(NM2)*FDX2+DUU1(NM3)*FDX3
     &          +  DUV1(NM1)*FDY1+DUV1(NM2)*FDY2+DUV1(NM3)*FDY3)/AreaIE2
            DispY = (DUV1(NM1)*FDX1+DUV1(NM2)*FDX2+DUV1(NM3)*FDX3
     &          +  DVV1(NM1)*FDY1+DVV1(NM2)*FDY2+DVV1(NM3)*FDY3)/AreaIE2
            DispXAvg = IFNLCT*DispX
            DispYAvg = IFNLCT*DispY
!         ELSEIF (CBaroclinic.and.abs(IDEN).eq.6) THEN
!            ! If 2D and baroclinic and getting information from a 3D BC
!            ! model (the gradient has already been calculated)
!            DispXAvg=(H1N1*VIDISPDXOH(NM1)+H1N2*VIDISPDXOH(NM2)
!     &                                       +H1N3*VIDISPDXOH(NM3))/3.d0
!            DispYAvg=(H1N1*VIDISPDYOH(NM1)+H1N2*VIDISPDYOH(NM2)
!     &                                       +H1N3*VIDISPDYOH(NM3))/3.d0
         ENDIF

C...     Compute elemental averages
         CorifAvg=(Corif(NM1)+Corif(NM2)+Corif(NM3))/3.d0
         Tau0Avg=(T0N1+T0N2+T0N3)/3.d0
         Tau0QXAvg=(T0N1*QX1N1+T0N2*QX1N2+T0N3*QX1N3)/3.d0
         Tau0QYAvg=(T0N1*QY1N1+T0N2*QY1N2+T0N3*QY1N3)/3.d0
         U1Avg=(U1N1+U1N2+U1N3)/3.d0
         V1Avg=(V1N1+V1N2+V1N3)/3.d0
         QX1Avg=(QX1N1+QX1N2+QX1N3)/3.d0
         QY1Avg=(QY1N1+QY1N2+QY1N3)/3.d0
         ESAvg=(ESN1+ESN2+ESN3)/3.d0
!JLW: add subgrid
         IF(subgrid_level0)THEN
            DPAvg = (H1N1+H1N2+H1N3)/3.d0
            DPAvgS0 = (H0N1+H0N2+H0N3)/3.d0
         ELSE
C.....   DW, Nov 2019 
            DPAvg = (DP(NM1)+DP(NM2)+DP(NM3))/3.d0 + ! BAVG if GWCE_HDP = .FALSE. 
     &           IFNLFA*IFNL_HDP*(E1N1 + E1N2 + E1N3)/3.d0 ; ! H^{s}_{avg} otherwise
            
            DPAvgS0 = (DP(NM1)+DP(NM2)+DP(NM3))/3.d0 + ! BAVG if GWCE_HDP = .FALSE. 
     &           IFNLFA*IFNL_HDP*(E0N1 + E0N2 + E0N3)/3.d0 ; ! H^{s-1}_{avg} otherwise
         ENDIF
C.....   WJP adjust the dispersion equation through
C        Ali et al. formula
         if (CAliDisp) then
            Ma2    = G*DPavg/Cs2
            Cfac   = (1.0D0 - 0.25D0*Ma2 - Ad*DPavg**Bd)**2D0
            Ma2    = G*DPavg/Cs2
            CfacS0 = (1.0D0 - 0.25D0*Ma2 - Ad*DPavgS0**Bd)**2D0
         endif
         ! DMW 202206 Apply slope limiting to gravity
         GDPAvgOAreaIE4 = ALPHAL(IE)*G*DPAvg*Cfac/AreaIE4
         ! DMW 202206 Apply slope limiting to gravity
         GDPAvgOAreaIE4_S0 = ALPHAL(IE)*G*DPAvgS0*CfacS0/AreaIE4
C....  END DW & WJP
         HAvg=(H1N1+H1N2+H1N3)/3.d0
         ! DMW 202206 Apply slope limiting to gravity
         GHAvg=ALPHAL(IE)*G*HAvg
         GHAvgOAreaIE2=GHAvg/AreaIE2
         BSXAvg=(BSXN1+BSXN2+BSXN3)/3.d0
         BSYAvg=(BSYN1+BSYN2+BSYN3)/3.d0
         MXAvg=MX           !lateral stresses are constant over an element
         MYAvg=MY           !lateral stresses are constant over an element
C        WJP: Add on the contribution from spherical correction term
C        from the momentum equation
         ! (tan \phi V_{lambda})/R + f
         CorifAvg = CorifAvg + IFNLCT*TANPHIAvg*U1Avg
C
C...... Eliminate Coriols at condensed nodes  10/17/2022 sb
         IF (LoadCondensedNodes.AND.ROT_STATUS.EQ.0) CorifAvg = 0.D0
C
C...... DW absorbing layer
C
         SigmaAvg = (SgN1_eta + SgN2_eta + SgN3_eta)/3.D0
         Tau0SigmaAvg = (SgN1_eta*T0N1 + SgN2_eta*T0N2 + 
     &                   SgN3_eta*T0N3)/3.d0

         ! Use in the momentum equation parts
         SigmaQxAvg = (SgN1_mnx*QX1N1 +
     &         SgN2_mnx*QX1N2 + SgN3_mnx*QX1N3)/3.d0 ;
         SigmaQyAvg = (SgN1_mny*QY1N1 +
     &         SgN2_mny*QY1N2 + SgN3_mny*QY1N3)/3.d0 ;

         AvgSigmaHAbsU = (SgN1_mnx*H1N1*U1AN1 +
     &        SgN2_mnx*H1N2*U1AN2 + SgN3_mnx*H1N3*U1AN3)/3.D0 ; 

         AvgSigmaHAbsV = (SgN1_mny*H1N1*V1AN1 +
     &        SgN2_mny*H1N2*V1AN2 + SgN3_mny*H1N3*V1AN3)/3.D0 ; 

         IF ((NWS.NE.0).OR.(NRS.NE.0)) THEN     !wind or radiation stress
            fwsx1 = 1.D0 ; fwsx2 = 1.D0 ; fwsx3 = 1.D0 ;
            fwsy1 = 1.D0 ; fwsy2 = 1.D0 ; fwsy3 = 1.D0 ;
            
C.....      DMW 202207 tail off wind forcing in very shallow water
            IF (WINDLIM.eqv..true.) THEN
               CALL windLimiter(H1N1,fwsx1)
               fwsy1 = fwsx1
               CALL windLimiter(H1N2,fwsx2)
               fwsy2 = fwsx2
               CALL windLimiter(H1N3,fwsx3)
               fwsy3 = fwsx3
            ENDIF
C.....      DMW            
            
            IF ( NO_MET_IN_SPONGE ) THEN
               IF ( absorblayer_sigma_mnx(NM1,1) > 1e-9 ) fwsx1 = 0.D0
               IF ( absorblayer_sigma_mnx(NM2,1) > 1e-9 ) fwsx2 = 0.D0
               IF ( absorblayer_sigma_mnx(NM3,1) > 1e-9 ) fwsx3 = 0.D0
           
               IF ( absorblayer_sigma_mny(NM1,1) > 1e-9 ) fwsy1 = 0.D0
               IF ( absorblayer_sigma_mny(NM2,1) > 1e-9 ) fwsy2 = 0.D0
               IF ( absorblayer_sigma_mny(NM3,1) > 1e-9 ) fwsy3 = 0.D0
            END IF
         
            WSXAvg=(fwsx1*WSX1(NM1)+fwsx2*WSX1(NM2)+fwsx3*WSX1(NM3))/3.d0
            WSYAvg=(fwsy1*WSY1(NM1)+fwsy2*WSY1(NM2)+fwsy3*WSY1(NM3))/3.d0
!JLW: adding subgrid
            IF(subgrid_level0)THEN
               WSXAvg = PHIAVG2*WSXAvg
               WSYAvg = PHIAVG2*WSYAvg
            ENDIF
         ENDIF
C------- END DW
C 
         IF (CBaroclinic) THEN
#ifndef NOFSBPG
            BCXAvg = (H1N1*VIDBCPDXOH(NM1)+H1N2*VIDBCPDXOH(NM2)
     &                                    +H1N3*VIDBCPDXOH(NM3))/3.d0
            BCYAvg = (H1N1*VIDBCPDYOH(NM1)+H1N2*VIDBCPDYOH(NM2)
     &                                    +H1N3*VIDBCPDYOH(NM3))/3.d0
#else
            BCXAvg = (DP(NM1)*VIDBCPDXOH(NM1) + DP(NM2)*VIDBCPDXOH(NM2)
     &                + DP(NM3)*VIDBCPDXOH(NM3))/3.d0
            BCYAvg = (DP(NM1)*VIDBCPDYOH(NM1) + DP(NM2)*VIDBCPDYOH(NM2)
     &                + DP(NM3)*VIDBCPDYOH(NM3))/3.d0
#endif
         ENDIF

C...     Compute additional partial factors
C........DW: begin add absorbing layer term
         Tau0Avg_S = Tau0Avg + 
     &     ((A00 + B00)*2.D0*Tau0SigmaAvg*DT + SigmaAvg)*sponge_dis_mthd
   
         MsFacR=AreaIE*(1.d0/DT-Tau0Avg_S/2.d0)/DT/12.d0
         MsFacR_S = (-(A00 + B00 + C00)*AreaIE*
     &          Tau0SigmaAvg/12.D0)*sponge_dis_mthd 

         MsFacRS_ABC00 = (Tau0SigmaAvg*AreaIE/12.D0)*sponge_dis_mthd
         MsFacRS_T = ((SigmaAvg/(2.D0*DT))*AreaIE/12.D0)*sponge_dis_mthd
C......... end DW
C
         ! DMW 2022/06 Apply slope limiting to gravity
         GOAreaIE4=ALPHAL(IE)*G/AreaIE4
!JLW: adding the wet area fraction to the time derivative terms and the
!water surface gradient term
         IF(subgrid_level0)THEN
!JLW: adding dphidt option
            MSFacR = PHIAVG2*MSFacR - 
     &         dphidt*AreaIE*((PHIAVG2-PHIAVG1)/2.d0)/DT/DT/12.d0
!JLW: removing the following subgrid addition because incorrect
!            GOAreaIE4 = GOAreaIE4*PHIAVG2
         ENDIF
         Tau0SpaVar=(QX1Avg*Tau0XGrad2A+QY1Avg*Tau0YGrad2A)/6.d0
         A00pB00=A00+B00
!        Under level0 DPAvg is already H_G: no separate finite-amplitude term
         IF(subgrid_level0)THEN
            IFNLFAX = 0
         ELSE
            IFNLFAX = IFNLFA
         ENDIF

C...     Compute the JX, JY terms less the advection terms
         JXAvg = CorifAvg*QY1Avg
     &          -IFNLFAX*GOAreaIE4*(1 - IFNL_HDP)*(
     &               E1N1SQ*FDX1 +E1N2SQ*FDX2 + E1N3SQ*FDX3)
     &          -GHAvgOAreaIE2*((PR1N1-TiPN1-Off1N1)*FDX1
     &          +(PR1N2-TiPN2-Off1N2)*FDX2+(PR1N3-TiPN3-Off1N3)*FDX3)
     &          +WSXAvg-BSXAvg+MXAvg-DispXAvg-BCXAvg+Tau0QXAvg 
C--- begin: DW, absorbing layer
     &          - SigmaQxAvg*sponge_dis_mthd
     &          + AvgSigmaHAbsU*sponge_dis_mthd 
C--- end DW


         JYAvg =-CorifAvg*QX1Avg
     &          -IFNLFAX*GOAreaIE4*(1 - IFNL_HDP)*(
     &                E1N1SQ*FDY1+E1N2SQ*FDY2+E1N3SQ*FDY3)
     &          -GHAvgOAreaIE2*((PR1N1-TiPN1-Off1N1)*FDY1
     &          +(PR1N2-TiPN2-Off1N2)*FDY2+(PR1N3-TiPN3-Off1N3)*FDY3)
     &          +WSYAvg-BSYAvg+MYAvg-DispYAvg-BCYAvg+Tau0QYAvg
C--- begin: DW, absorbing layer
     &          -SigmaQYAvg*sponge_dis_mthd 
     &          +AvgSigmaHAbsV*sponge_dis_mthd
C--- end DW

C...     Complete the JX, JY terms depending on the advection formulation
         IF(CGWCE_Advec_NC) THEN        !nonconservative advection
           IF(subgrid_level0)THEN
              IF(subgrid_level1)THEN
                 CUN1 = CADV1*U1N1
                 CUN2 = CADV2*U1N2
                 CUN3 = CADV3*U1N3
                 CVN1 = CADV1*V1N1
                 CVN2 = CADV2*V1N2
                 CVN3 = CADV3*V1N3
              ELSE
                 CUN1 = U1N1
                 CUN2 = U1N2
                 CUN3 = U1N3
                 CVN1 = V1N1
                 CVN2 = V1N2
                 CVN3 = V1N3
              ENDIF
              CUAvg = (CUN1+CUN2+CUN3)/3.d0
              CVAvg = (CVN1+CVN2+CVN3)/3.d0
              DHGDT = (DPAvg-DPAvgS0)/DT
              JXAvg = JXAvg - IFNLCT*(
     &              QX1Avg*(CUN1*FDX1+CUN2*FDX2+CUN3*FDX3)
     &             +QY1Avg*(CUN1*FDY1+CUN2*FDY2+CUN3*FDY3))/AreaIE2
     &             +IFNLCAT*CUAvg*DHGDT
              JYAvg = JYAvg - IFNLCT*(
     &              QX1Avg*(CVN1*FDX1+CVN2*FDX2+CVN3*FDX3)
     &             +QY1Avg*(CVN1*FDY1+CVN2*FDY2+CVN3*FDY3))/AreaIE2
     &             +IFNLCAT*CVAvg*DHGDT
           ELSE
           JXAvg = JXAvg - IFNLCT*(
     &              QX1Avg*(U1N1*FDX1+U1N2*FDX2+U1N3*FDX3)
     &             +QY1Avg*(U1N1*FDY1+U1N2*FDY2+U1N3*FDY3))/AreaIE2
     &             +IFNLCAT*U1Avg*ESAvg/DT
           JYAvg = JYAvg - IFNLCT*(
     &              QX1Avg*(V1N1*FDX1+V1N2*FDX2+V1N3*FDX3)
     &             +QY1Avg*(V1N1*FDY1+V1N2*FDY2+V1N3*FDY3))/AreaIE2
     &             +IFNLCAT*V1Avg*ESAvg/DT
           ENDIF
         ENDIF
         IF(CGWCE_Advec_C1) THEN        !conservative v1 advection
!JLW: adding advection corrections
           IF(subgrid_level1)THEN
              JXAvg = JXAvg - IFNLCT*(
     &                (CADV1*U1N1*QX1N1*FDX1+CADV2*U1N2*QX1N2
     &                *FDX2+CADV3*U1N3*QX1N3*FDX3)
     &                +(CADV1*U1N1*QY1N1*FDY1+CADV2*U1N2*QY1N2
     &                *FDY2+CADV3*U1N3*QY1N3*FDY3))
     &                /AreaIE2
              JYAvg = JYAvg - IFNLCT*(
     &                (CADV1*V1N1*QX1N1*FDX1+CADV2*V1N2*QX1N2
     &                *FDX2+CADV3*V1N3*QX1N3*FDX3)
     &                +(CADV1*V1N1*QY1N1*FDY1+CADV2*V1N2*QY1N2
     &                *FDY2+CADV3*V1N3*QY1N3*FDY3))
     &                /AreaIE2
           ELSE
              JXAvg = JXAvg - IFNLCT*(
     &                (U1N1*QX1N1*FDX1+U1N2*QX1N2*FDX2
     &                +U1N3*QX1N3*FDX3)
     &                +(U1N1*QY1N1*FDY1+U1N2*QY1N2*FDY2
     &                +U1N3*QY1N3*FDY3))
     &                /AreaIE2
              JYAvg = JYAvg - IFNLCT*(
     &                (V1N1*QX1N1*FDX1+V1N2*QX1N2*FDX2
     &                +V1N3*QX1N3*FDX3)
     &                +(V1N1*QY1N1*FDY1+V1N2*QY1N2*FDY2
     &                +V1N3*QY1N3*FDY3))
     &                /AreaIE2
            ENDIF
         ENDIF
         IF(CGWCE_Advec_C2) THEN        !conservative v2 advection
           IF(subgrid_level1)THEN
              CUN1 = CADV1*U1N1
              CUN2 = CADV2*U1N2
              CUN3 = CADV3*U1N3
              CVN1 = CADV1*V1N1
              CVN2 = CADV2*V1N2
              CVN3 = CADV3*V1N3
              CUAvg = (CUN1+CUN2+CUN3)/3.d0
              CVAvg = (CVN1+CVN2+CVN3)/3.d0
              JXAvg = JXAvg - IFNLCT*(
     &              QX1Avg*(CUN1*FDX1+CUN2*FDX2+CUN3*FDX3)
     &             +QY1Avg*(CUN1*FDY1+CUN2*FDY2+CUN3*FDY3)
     &             +CUAvg*(QX1N1*FDX1+QX1N2*FDX2+QX1N3*FDX3)
     &             +CUAvg*(QY1N1*FDY1+QY1N2*FDY2+QY1N3*FDY3))/AreaIE2
              JYAvg = JYAvg - IFNLCT*(
     &              QX1Avg*(CVN1*FDX1+CVN2*FDX2+CVN3*FDX3)
     &             +QY1Avg*(CVN1*FDY1+CVN2*FDY2+CVN3*FDY3)
     &             +CVAvg*(QX1N1*FDX1+QX1N2*FDX2+QX1N3*FDX3)
     &             +CVAvg*(QY1N1*FDY1+QY1N2*FDY2+QY1N3*FDY3))/AreaIE2
           ELSE
           JXAvg = JXAvg - IFNLCT*(
     &              QX1Avg*(U1N1*FDX1+U1N2*FDX2+U1N3*FDX3)
     &             +QY1Avg*(U1N1*FDY1+U1N2*FDY2+U1N3*FDY3)
     &             +U1Avg*(QX1N1*FDX1+QX1N2*FDX2+QX1N3*FDX3)
     &             +U1Avg*(QY1N1*FDY1+QY1N2*FDY2+QY1N3*FDY3))/AreaIE2
           JYAvg = JYAvg - IFNLCT*(
     &              QX1Avg*(V1N1*FDX1+V1N2*FDX2+V1N3*FDX3)
     &             +QY1Avg*(V1N1*FDY1+V1N2*FDY2+V1N3*FDY3)
     &             +V1Avg*(QX1N1*FDX1+QX1N2*FDX2+QX1N3*FDX3)
     &             +V1Avg*(QY1N1*FDY1+QY1N2*FDY2+QY1N3*FDY3))/AreaIE2
           ENDIF
         ENDIF

C...... BEG: DW, DEC 2019         
C...     Needs multiplying by cos(lat) in case of the correction 
C        Node by node
         SPM1 = SFCT(NM1) ; 
         SPM2 = SFCT(NM2) ; 
         SPM3 = SFCT(NM3) ;
C...... END DW         

C...     Assemble forcing for node NM1 (local index j=1)

         Temp_LV_A1=

C...     Transient and Tau0 terms from LHS
     &         (OnDiag*ESN1*SPM1 + OffDiag*(ESN2*SPM2+ESN3*SPM3))*MsFacR

C...     Free surface terms from LHS (time levels s-1 & s)
     &        - GDPAvgOAreaIE4_S0*( C00*( SFCXADJ*FDX1*E0XGrad2A+ 
     &                                    SFCYADJ*FDY1*E0YGrad2A ) ) 
     &        - GDPAvgOAreaIE4*(A00pB00*( SFCXADJ*FDX1*E1XGrad2A+
     &                                    SFCYADJ*FDY1*E1YGrad2A ) )

C...     Terms from momentum eqs.
     &        +(SFCXADJ*JXAvg*FDX1 + SFCYADJ*JYAvg*FDY1)*0.5d0

C...     Spatially varying Tau0 terms
     &        +Tau0SpaVar
C
C..... DW: begin
     &        +(OnDiag*E0N1*SPM1 + OffDiag*(E0N2*SPM2+E0N3*SPM3))*MsFacR_S
     &        +(onDiag*ESAN1*SPM1 + OffDiag*(ESAN2*SPM2+ESAN3*SPM3))*MsFacRS_T
     &        +(onDiag*ABC00_EAN1*SPM1 + 
     &                OffDiag*(ABC00_EAN2*SPM2 + ABC00_EAN3*SPM3))*MsFacRS_ABC00
C..... END DW
C

C...     Assemble forcing for node NM2 (local index j=2)
         Temp_LV_A2=

C...     Transient and Tau0 terms from LHS
     &         (OnDiag*ESN2*SPM2 + OffDiag*(ESN1*SPM1+ESN3*SPM3))*MsFacR

C...     Free surface terms from LHS (time levels s-1 & s)
     &        - GDPAvgOAreaIE4_S0*( C00*( SFCXADJ*FDX2*E0XGrad2A +
     &                                    SFCYADJ*FDY2*E0YGrad2A ) ) 
     &        - GDPAvgOAreaIE4*(A00pB00*( SFCXADJ*FDX2*E1XGrad2A +
     &                                    SFCYADJ*FDY2*E1YGrad2A ) )

C...     Terms from momentum eqs.
     &        +(SFCXADJ*JXAvg*FDX2 + SFCYADJ*JYAvg*FDY2)*0.5d0

C...     Spatially varying Tau0 terms
     &        +Tau0SpaVar 
C
C..... DW: begin
     &        +(OnDiag*E0N2*SPM2 + OffDiag*(E0N1*SPM1+E0N3*SPM3))*MsFacR_S
     &        +(onDiag*ESAN2*SPM2 + OffDiag*(ESAN1*SPM1+ESAN3*SPM3))*MsFacRS_T
     &        +(onDiag*ABC00_EAN2*SPM2 + 
     &                 OffDiag*(ABC00_EAN1*SPM1 + ABC00_EAN3*SPM3))*MsFacRS_ABC00
C..... END DW
C


C...     Assemble forcing for node NM3 (local index j=3)

         Temp_LV_A3=

C...     Transient and Tau0 terms from LHS
     &         (OnDiag*ESN3*SPM3 + OffDiag*(ESN1*SPM1+ESN2*SPM2))*MsFacR

C...     Free surface terms from LHS (time levels s-1 & s)
     &        - GDPAvgOAreaIE4_S0*(  C00*( SFCXADJ*FDX3*E0XGrad2A +
     &                                     SFCYADJ*FDY3*E0YGrad2A ) )
     &        - GDPAvgOAreaIE4*( A00pB00*( SFCXADJ*FDX3*E1XGrad2A +
     &                                     SFCYADJ*FDY3*E1YGrad2A ) )

C...     Terms from momentum eqs.
     &        +(SFCXADJ*JXAvg*FDX3 + SFCYADJ*JYAvg*FDY3)*0.5d0

C...     Spatially varying Tau0 terms
     &        +Tau0SpaVar

C..... DW: begin, absorbing layer
     &        +(OnDiag*E0N3*SPM3 + OffDiag*(E0N1*SPM1+E0N2*SPM2))*MsFacR_S
     &        +(OnDiag*ESAN3*SPM3 + OffDiag*(ESAN1*SPM1+ESAN2*SPM2))*MsFacRS_T
     &        +(OnDiag*ABC00_EAN3*SPM3 + 
     &               OffDiag*(ABC00_EAN1*SPM1 + ABC00_EAN2*SPM2))*MsFacRS_ABC00
C..... END DW

C...     Put these partial products directly into nodal storage
         GWCE_LV(NM1)=GWCE_LV(NM1)+Temp_LV_A1*NCEle
         GWCE_LV(NM2)=GWCE_LV(NM2)+Temp_LV_A2*NCEle
         GWCE_LV(NM3)=GWCE_LV(NM3)+Temp_LV_A3*NCEle

         IF (gwceHistoryPrevWet) THEN
C...        The time-history terms (the previous increment ETAS with the
C...        mass matrix) take the element's wet state of the previous
C...        solve: summed over a region they then carry exactly the
C...        volume change of the previous step, also where elements wet
C...        or dry between the two solves. Elements whose wet state did
C...        not change are left as they are.
            IF (NCEleOld(IE).LT.0) NCEleOld(IE) = NCEle
            IF (NCEleOld(IE).NE.NCEle) THEN
               Hist1=(OnDiag*ESN1*SPM1 + OffDiag*(ESN2*SPM2+ESN3*SPM3))
     &               *MsFacR
               Hist2=(OnDiag*ESN2*SPM2 + OffDiag*(ESN1*SPM1+ESN3*SPM3))
     &               *MsFacR
               Hist3=(OnDiag*ESN3*SPM3 + OffDiag*(ESN1*SPM1+ESN2*SPM2))
     &               *MsFacR
               GWCE_LV(NM1)=GWCE_LV(NM1)+Hist1*(NCEleOld(IE)-NCEle)
               GWCE_LV(NM2)=GWCE_LV(NM2)+Hist2*(NCEleOld(IE)-NCEle)
               GWCE_LV(NM3)=GWCE_LV(NM3)+Hist3*(NCEleOld(IE)-NCEle)
            ENDIF
            NCEleOld(IE) = NCEle
         ENDIF

      END DO                  !End of elemental loop

C...  Save the elevation at the past time step into Eta1 and zero out Eta2
ckmd  Need to save z(s-1) and etas(s-1) for the corrector loop

      DO I=1,NP
         IF(CPRECOR) THEN
            ETAS0(I)=ETAS(I)
            Eta0(I)=Eta1(I)
         END IF
         Eta1(I)=Eta2(I)
C........DMW202401 Add update for flow depth at previous timestep, H1
         H1(I) = H2(I)
         Eta2(I)=0.0d0
      END DO

C...  At elevation boundary condition nodes, determine the elevation at
C...  the s+1 time step
C...
C...  For periodic elevation boundary conditions

      DO J=1,NBFR
         IF(PER(J).EQ.0.) THEN
            NCYC=0
         ELSE
            NCYC=INT(timeh/PER(J))
         ENDIF
         ARGJ=AMIG(J)*(timeh-NCYC*PER(J))+FACE(J)
         RFF=FF(J)*RampElev
         DO I=1,NETA
            ARG=ARGJ-EFA(J,I)
            NBDI=NBD(I)
            Eta2(NBDI)=Eta2(NBDI)+EMO(J,I)*RFF*COS(ARG)
         END DO
      END DO

C...  FOR APERIODIC ELEVATION BOUNDARY CONDITION

      if (subdomainOn) then                     ! NCSU Subdomain
          if(enforceBN.eq.1) call enforceEcb()  ! NCSU Subdomain
      else                                      ! NCSU Subdomain
! 03.27.2018 WJP allowing for periodic plus non-periodic Elevation BCS
          IF (NPEBC) THEN
            IF(TimeLoc.GT.ETIME2) THEN
               ETIME1=ETIME2
               ETIME2=ETIME1+ETIMINC
               DO J=1,NETA
                  ESBIN1(J)=ESBIN2(J)
                  READ(19,*) ESBIN2(J)
               END DO
            ENDIF
            ETRATIO=(TimeLoc-ETIME1)/ETIMINC
            DO I=1,NETA
               NBDI=NBD(I)
               Eta2(NBDI)=Eta2(NBDI) + RampElev
     &           *(ESBIN1(I)+ETRATIO*(ESBIN2(I)-ESBIN1(I)))
            END DO
         ENDIF
      endif                                   ! NCSU Subdomain
      ! 
      ! jgf46.02 Added the ability to include geoid offset on the boundary.
      !
      ! aaltuntas51.48: Deactivated geoidOffset for subdomain boundary 
      ! conditions.
      if (subdomainOn.and.enforceBN.eq.1) then  ! NCSU Subdomain
         continue                                ! NCSU Subdomain
      else 
         IF (LoadGeoidOffset) THEN
            DO I=1,NETA
               ETA2(NBD(I))=ETA2(NBD(I))+GeoidOffset(NBD(I))
            END DO
         ENDIF
      endif                                      ! NCSU Subdomain
C
C
C     jgf48.04 Added an inverted barometer boundary condition so that
C     low pressure systems can cross the boundary without creating an
C     elevation anomaly.
C     jgf52.30.04: Included a parameter from fort.15 to turn this 
C     on and off according to analyst preference. 
      IF (NO_MET_IN_SPONGE.eqv..false.) THEN
         if (invertedBarometerOnElevationBoundary.eqv..true.) then
            DO I=1,NETA
               ETA2(NBD(I)) = ETA2(NBD(I))
     &                  + RampMete*(101300.d0/(RHOWAT0*G) - PR2(NBD(I)))
            END DO
         endif
      ENDIF

      !jgf: Added water level offset to elevation specified boundary
      if (usingDynamicWaterLevelCorrection.eqv..true.) then
         DO I=1,NETA
            ETA2(NBD(I))=ETA2(NBD(I)) + dynamicWaterLevelCorrection1(nbd(i)) 
         END DO
      endif

C   kmd48.33bc add information for the levels of no motion boundary conditions
C              these are considered the steric adjustments.
      IF ((ABS(RES_BC_FLAG).GE.1).AND.(CBaroclinic).AND.(NOPE.GT.0))THEN
Casey 140701: Added the following IF statement.
         IF(BCFLAG_LNM.GT.0)THEN
            DO I=1,NETA
              NBDI=NBD(I)
              ETA2(NBDI) = ETA2(NBDI) + LNM_BC(I)
            END DO
         END IF
      ENDIF

C...  IMPOSE NORMAL FLOW, RADIATION OR GRADIENT BOUNDARY CONDITIONS
C...  ALONG FLOW BOUNDARY TO LOAD VECTOR GWCE_LV(I)

C...  Note 2, Boundary conditions using specified fluxes (LBCODEI < 29)
C...  assume that QN is positive into the domain.  QFORCEJ has a -1
C...  built in and the terms are not explicitly negated. Boundary
C...  conditions using computed fluxes (LBCODEI 30, 40) compute a normal
C...  flux that  is positive out of the domain.  Therefore, to match
C...  the formulation these terms must be explicitly multiplied by -1.

C...Note 3, Eta1 is the latest computed elevation (it was updated above).

C...  Internal weir pairs (IBTYPE 4/24) solved at the new time level
C...  (WEIR_PAIRS): their forcing is left out here and added with the
C...  solved flux after the GWCE division
C     every subdomain, for the collective in the setup
      CALL WEIR_PAIRS_SETUP()
      IF((NFLUXF.EQ.1).OR.(NFLUXB.EQ.1).OR.(NFLUXIB.EQ.1)
     &     .OR.(NFLUXGBC.EQ.1).OR.(NFLUXRBC.EQ.1)) THEN
         QFORCEJ=0.d0
         NBDJ=0
         DO J=1,NVEL
            NBDI=NBDJ
            QFORCEI=QFORCEJ
            NBDJ=NBV(J)

            IF((LBCODEI(J).LE.29).OR.(LBCODEI(J).EQ.64))     ! 64 is added for VEW  08-11-2022 SB
     &           QFORCEJ=(QN2(J)-QN0(J))/DT2 + Tau0VAR(NBDJ)*QN1(J)
            IF (ALLOCATED(WEIR_PAIR_ENTRY)) THEN
               IF (WEIR_PAIR_ENTRY(J)) QFORCEJ=0.d0
            ENDIF
            IF(LBCODEI(J).EQ.30) THEN
C..............DMW202401 Use saved H1
               CELERITY=SQRT(G*H1(NBDJ))
               QFORCEJ=-CELERITY*ETAS(NBDJ)/DT - Tau0VAR(NBDJ)*QN1(J)
            ENDIF

            IF(LBCODEI(J).EQ.32) THEN
C..............DMW202401 Use saved H1
               CELERITY=SQRT(G*H1(NBDJ))
!C DW, This is an original formula and is definitely correct (1st order in time)
!C                QFORCEJ=(QN1(J)-QN0(J))/DT
!C     &              -CELERITY*(ETAS(NBDJ)-(EN1(J)-EN0(J)))/DT
!C     &              +TAU0VAR(NBDJ)*(QN1(J)-CELERITY*(ETA1(NBDJ)-EN1(J)))
!C DW, below a 2nd-order extrapolation formula: \eta^{n+1} = 2*\eta^{n} - \eta^{n-1}
!C     and second order in time derivative is used
                QFORCEJ=(QN2(J)-QN0(J))/DT2
     &              -CELERITY*(2.0*ETAS(NBDJ)-(EN2(J)-EN0(J)))/DT2
     &              +TAU0VAR(NBDJ)*(QN1(J)-CELERITY*(ETA1(NBDJ)-EN1(J)))
            ENDIF

            IF((LBCODEI(J).EQ.40).OR.(LBCODEI(J).EQ.41)) QFORCEJ=
     &        -(QN1(J)-QN0(J))/DT - TAU0VAR(NBDJ)*(QN1(J)+QN0(J))/2.d0
C
C     jgf46.21 Added IBTYPE=52
            IF(LBCODEI(J).EQ.52) THEN
               QFORCEJ=(QN2(J)-QN0(J))/DT2 + Tau0VAR(NBDJ)*QN1(J)
               IF (IT.GT.FluxSettlingIT) THEN
C.................DMW202401 Use saved H1
                  Celerity=SQRT(G*H1(NBDJ))
                  QforceJ=QforceJ - Celerity*(EtaS(NBDJ)/DT
     &                 + Tau0Var(NBDJ)*(Eta1(NBDJ)-ElevDisc(J)))
               ENDIF
            ENDIF

            IF(J.EQ.1) CYCLE

            NCI=NodeCode(NBDI)
            NCJ=NodeCode(NBDJ)

            IF(LBCODEI(J).EQ.64) THEN
               ! Applying the flux at nodal basis to avoid imbalance between front and back side
               BndLenO6NC=BndLen2O3(J-1)/4.d0
               GWCE_LV(NBDI)=GWCE_LV(NBDI) + BndLenO6NC*3.d0*QForceI
               GWCE_LV(NBDJ)=GWCE_LV(NBDJ) + BndLenO6NC*3.d0*QForceJ
            ELSE
               BndLenO6NC=NCI*NCJ*BndLen2O3(J-1)/4.d0
               GWCE_LV(NBDI)=GWCE_LV(NBDI)
     &                              + BndLenO6NC*(2.d0*QForceI+QForceJ)
               GWCE_LV(NBDJ)=GWCE_LV(NBDJ)
     &                              + BndLenO6NC*(2.d0*QForceJ+QForceI)
            ENDIF
          ENDDO
        ENDIF

C..... DW
      CALL UPDATE_RHS_SLPERBC() ;
C..... DW
C...
C...  IMPOSE ELEVATION BOUNDARY CONDITIONS TO LOAD VECTOR GWCE_LV(I) NOTE; EP
C...  IS THE RMS OF ALL THE DIAGONAL MEMBERS IN THE GWCE.  IT IS USED TO
C...  SCALE THE DIAGONAL ELEMENT FOR THE ELEVATION SPECIFIED BOUNDARY
C...  NODES AND THEREFORE MUST ALSO BE USED TO SCALE THE RHS OF THE
C...  EQUATIONS
C...
      IF ( ILump.eq.0 ) THEN ! default, fully consistent GWCE LHS
         DO I=1,NETA
            NBDI = NBD(I)
            ETAS(NBDI) = ETA2(NBDI)-ETA1(NBDI)
            GWCE_LV(NBDI) = ETAS(NBDI)*NODECODE(NBDI)*EP
            DO J=2,NNEIGH(NBDI)
               GWCE_LV(NEITAB(NBDI,J))=GWCE_LV(NEITAB(NBDI,J))
     &              -ETAS(NBDI)*OBCCOEF(I,J-1)
            END DO
         END DO
      ELSE                   ! ILump.eq.1, lumped GWCE
         DO I=1,NETA
            NBDI=NBD(I)
            ETAS(NBDI)=ETA2(NBDI)-ETA1(NBDI)
            GWCE_LV(NBDI) = ETAS(NBDI)*NODECODE(NBDI)*COEFD(NBDI)
         END DO
      ENDIF
C...
C...  SOLVE GWCE FOR ELEVATION AT NEW TIME LEVEL
C...

C...  UPDATE LOAD VECTOR INITIAL GUESS and DIAGONAL FOR GWCE SOLVE

C     JCG with the pairs' blocks, on every subdomain or none (not
C     without pairs); their blocks go into the matrix before the
C     exchange, so that the ghost nodes take their owners' diagonals
      WEIR_BLOCKS_ON = (ILump.EQ.0).AND.IMPLICIT_WEIR.AND.
     &   WEIR_PAIR_BLOCK_JACOBI.AND.ANY_PAIRS
      IF (WEIR_BLOCKS_ON.AND.ALLOCATED(NEITABW)) THEN
         CALL WEIR_PAIRS_LINEARIZE(COEF, GWCE_LV, ETA1, ETAS,
     &      Tau0VAR, DT, QN0, QN1, NODECODE, RampIntFlux)
      ENDIF

#ifdef CMPI
C...UPDATE LOAD VECTOR INITIAL GUESS and DIAGONAL FOR GWCE SOLVE
      IF (ILump.eq.0) THEN ! default, fully consistent LHS
C... DW, periodic bcs
         IF(NPERSEG.GT.0)THEN
             CALL UPDATER_W_PERBC(GWCE_LV,COEF(:,1),DUMY1,2)
         ELSE
             CALL UPDATER(GWCE_LV,COEF(:,1),DUMY1,2)
         ENDIF
      ELSE  ! lumped LHS
         CALL UPDATER(GWCE_LV,COEFD,DUMY1,2)
      ENDIF
#endif

      if (subdomainOn.and.enforceBN.eq.2) call enforceEob() ! NCSU Subdomain
      if (subdomainOn.and.enforceBN.eq.2) call enforceEib() ! NCSU Subdomain
      if (subdomainOn.and.enforceBN.eq.2) call enforceGWCELVob() ! NCSU Subdomain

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
C.... Prep for the temporary LHS lumped array
      IF(((NFLUXIB64_GBL.GT.0).AND.(ILump.NE.0)).OR.
     &   (LoadCondensedNodes)) THEN
         COEFDTemp => COEFDTempMem
         COEFDTemp(:) = COEFD(:)
      ELSE
         COEFDTemp => COEFD
      ENDIF
C
C     VEW: Sum front side values to back side
      IF((NFLUXIB64_GBL.GT.0).AND.(ILump.NE.0)) THEN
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
                               COEFDTemp(NNBB2) =
     &                           COEFD(NNBB1) + COEFD(NNBB2)
                               GWCE_LV(NNBB2) =
     &                           GWCE_LV(NNBB1) + GWCE_LV(NNBB2)
                               ETA1(NNBB2) =
     &                           ( ETA1(NNBB1) + ETA1(NNBB2) ) * 0.5D0
                               GWCE_LV(NNBB1) = 0.D0  ! Set zero to avoid duplicated additions
                               ETA1(NNBB1) = ETA1(NNBB2) ! Substitute here to make duplicated averaging ineffective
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
C.... Only wet members (NODECODE.NE.0) take part: a dry node carries a
C.... placeholder diagonal (EP above) and no meaningful ETA1, which must
C.... not enter the equation of the wet members.
      IF((LoadCondensedNodes).AND.(ILump.NE.0)) THEN
         DO K=1,NListCondensedNodes
            IF(ListCondensedNodes(K,1)==0) CYCLE
            ! 1) Sum them up over the wet members
            NWETCN = 0
            CDSUMCN = 0.D0
            LVSUMCN = 0.D0
            E1SUMCN = 0.D0
            DO L=1,NNodesListCondensedNodes(K)
               J = ListCondensedNodes(K,L)
               IF(NODECODE(J).EQ.0) CYCLE
               NWETCN  = NWETCN + 1
               CDSUMCN = CDSUMCN + COEFDTemp(J)
               LVSUMCN = LVSUMCN + GWCE_LV(J)
               E1SUMCN = E1SUMCN + ETA1(J)
            ENDDO
            IF(NWETCN.EQ.0) CYCLE
            ! 2) Distribute them to the wet members
            DO L=1,NNodesListCondensedNodes(K)
               J = ListCondensedNodes(K,L)
               IF(NODECODE(J).EQ.0) CYCLE
               COEFDTemp(J) = CDSUMCN
               GWCE_LV(J)   = LVSUMCN
               ETA1(J)      = E1SUMCN / NWETCN
            ENDDO
         ENDDO
      ENDIF

#ifdef CMPI
      IF ((NFLUXIB64_GBL.GT.0.OR.LoadCondensedNodes)
     &    .AND.(ILump.NE.0)) THEN
C        ETA1 is included: the VEW and condensed-node loops above average
C        it over coupled nodes, but only on subdomains that hold the whole
C        group. Every copy must match its owner before the copy-back below.
         CALL UPDATER(COEFDTemp,GWCE_LV,ETA1,3)
      ENDIF
#endif      
      
C     VEW: Copy values from back side to front side
      IF((NFLUXIB64_GBL.GT.0).AND.(ILump.NE.0)) THEN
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
                              COEFDTemp(NNBB1) = COEFDTemp(NNBB2)
                              GWCE_LV(NNBB1) = GWCE_LV(NNBB2)
                              ETA1(NNBB1) = ETA1(NNBB2)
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
C..>>

      IF (ILump.eq.0) THEN ! default, fully consistent LHS
C...  JCG ITERATIVE MATRIX SOLVER
         IPARM(1)=ITMAX
C        JCG returns the stopping test it reached in RPARM(1) when it
C        fails to converge; without this, one such step would loosen the
C        tolerance of every later solve
         RPARM(1)=CONVCR
         IF (ALLOCATED(NEITABW)) THEN
C           internal weir pairs: their blocks in the matrix for this solve
            IF (.NOT.WEIR_BLOCKS_ON) THEN
               CALL WEIR_PAIRS_LINEARIZE(COEF, GWCE_LV, ETA1, ETAS,
     &            Tau0VAR, DT, QN0, QN1, NODECODE, RampIntFlux)
            ENDIF
            CALL JCG(NP,MNP,MNEIW,NEITABW,COEF,GWCE_LV,ETAS,
     &           IWKSP,NW,WKSP,IPARM,RPARM,IER)
            CALL WEIR_PAIRS_FINISH(COEF, ETAS, ETA1, QN2, NODECODE)
         ELSE
            CALL JCG(NP,MNP,MNEI,NEITAB,COEF,GWCE_LV,ETAS,
     &           IWKSP,NW,WKSP,IPARM,RPARM,IER)
         ENDIF
         WEIR_BLOCKS_ON = .FALSE.
         NUMITR=IPARM(1)
         DO I=1,NP
            ETA2(I)=NODECODE(I)*(ETAS(I)+dynamicWaterLevelCorrectionDelta(I))+ETA1(I) !COMPUTE NEW ELEVATIONS tgaContOffset
         END DO
      ELSE ! lumped LHS
         DO I = 1, NP
            IF (COEFDTemp(I).eq.0.0d0) THEN   ! COEFD --> COEFDTemp  08-11-2022 SB
               RDIAG = 0.0d0
            ELSE
               RDIAG = 1.0d0 / COEFDTemp(I)   ! COEFD --> COEFDTemp  08-11-2022 SB
            ENDIF
            ETAS(I) = GWCE_LV(I) * RDIAG
         ENDDO
C...     Internal weir pairs: flux with both levels at the new time level
         IF (ALLOCATED(WEIR_PAIR_ENTRY)) CALL WEIR_PAIRS_SOLVE_LUMPED(
     &      ETAS, COEFDTemp, ETA1, Tau0VAR, DT, QN0, QN1, QN2, NODECODE,
     &      RampIntFlux)
         NUMITR=0
         DO I=1,NP
            ETA2(I)=NODECODE(I)*(ETAS(I)+dynamicWaterLevelCorrectionDelta(I))+ETA1(I) !COMPUTE NEW ELEVATIONS tgaContOffset
C           A dry node keeps its water level, so its increment is zero. ETAS
C           would otherwise hold GWCE_LV/COEFD with the placeholder diagonal
C           (EP above, which depends on the subdomain) and enter the next
C           step's equations if the node wets.
            IF(NODECODE(I).EQ.0) ETAS(I)=0.D0
         END DO
      ENDIF
C...  Ghost nodes take their owner's weir pair wetting marks
      CALL WEIR_PAIRS_SYNC_MARKS()

C...... DW, periodic bcs
      CALL UPDATE_PERSLNODES() ;
C     Switch back to the original element table 
      CALL SWITCH_ELTAB_PERBC( IDIREC = 2 ) ;
C......

#ifdef CMPI
      CALL UPDATER(ETA2,DUMY1,DUMY2,1)
#endif

      RETURN

C**********************************************************************
      CONTAINS

C.... DW, perioidic boundary condition
        SUBROUTINE UPDATE_COEF_PERBCSL_CONSISTENT() 
        IMPLICIT NONE

        INTEGER I, I2

C...  Modify equations associated with the slave nodes. 
C...  For each slave node, zero all off diagonal
c......terms on the row and set diagnoal term to EP
        IF ( NPERSEG > 0 ) THEN
           DO I = 1, NNPERBC
              I2 = IPERCONN(I,2) ;
              Coef(I2,1)=EP ;
              DO J = 2, NNEIGH(I2)
                 Coef(I2,J) = 0.0D0 ;
              END DO
           END DO
        END IF

        RETURN ;
        END SUBROUTINE UPDATE_COEF_PERBCSL_CONSISTENT      

        SUBROUTINE UPDATE_COEF_PERBCSL_LUMPED() 
        IMPLICIT NONE 
      
        INTEGER:: I, I2 
        
        IF ( NPERSEG > 0 ) THEN
           DO I = 1, NNPERBC
              I2 = IPERCONN(I,2) ;
              Coefd(I2)=EP ;  
           END DO
        END IF

        RETURN ;
        END SUBROUTINE  UPDATE_COEF_PERBCSL_LUMPED
      
        SUBROUTINE UPDATE_RHS_SLPERBC() 
        IMPLICIT NONE
        
        INTEGER:: I, I2
        
        IF ( NPERSEG > 0 ) THEN
           DO I = 1, NNPERBC
              I2 = IPERCONN(I,2) ;
              ETAS(I2) = 0.0D0   ; !  ETA1 ==> ETA2  
              GWCE_LV(I2)=ETAS(I2)*NODECODE(I2)*EP
           END DO
        END IF
        
        RETURN ;
        END SUBROUTINE UPDATE_RHS_SLPERBC 
      
        SUBROUTINE UPDATE_PERSLNODES()
        IMPLICIT NONE
       
        INTEGER:: I, I1, I2
        IF ( NPERSEG > 0 ) THEN
C     Update values of slave node ! 
           DO I = 1, NNPERBC
              I1 = IPERCONN(I,1) ; 
              I2 = IPERCONN(I,2) ;
              
              ETAS(I2)=ETAS(I1) ; 
              ETA2(I2)=ETA2(I1) ;
           END DO
        END IF 
        
        RETURN ;
        END SUBROUTINE UPDATE_PERSLNODES
C..... DW
C.....
      END SUBROUTINE GWCE_NEW
C**********************************************************************


C*******************************************************************************
C                                                                              *
C    Subroutine to compute the elevation using the GWCE formluation            *
C    This subroutine is the corrector step for the predictor-corrector         *
C    algorithm and obtains the corrected elevations                            *
C    Re-written to conform to the ADCIRC Theory Report                         *
C                                                                              *
C                            k.d.  06/24/2004                                  *
C                            r.l.  06/22/2005                                  *
C*******************************************************************************

      SUBROUTINE GWCE_new_pc(IT,TimeLoc,TimeH)
C
      USE MOD_SIZES
      USE GLOBAL, ONLY : ETAS, ETA1, ETA2,
     &   ESBIN1, ESBIN2, C2DDI, C3D, CBaroclinic, CGWCE_Advec_C1, H1, H2,
     &   CGWCE_Advec_C2, CGWCE_Advec_NC, CGWCE_LS_2PartQ, CGWCE_LS_2PartSQ,
     &   CGWCE_LS_2PartV, CGWCE_LS_2PartSV, CGWCE_LS_KGQ, CPRECOR,
     &   CSmag_Eh, Smag_Comp_Flag, CTIP, DT, FluxSettlingIT, IFNLCAT,
     &   IFNLCT, IFNLFA, NBFR, NODECODE, NRS, NCCHANGE, IDEN,
     &   NWS, RAMPELEV, RAMPMETE, RES_BC_FLAG,
     &   SMAG_LOWER_LIM, SMAG_UPPER_LIM, TK, NOFF, UU1, VV1, QX1, QY1,
     &   PR1, TiP1, BSX1, BSY1, DUU1, DUV1, DVV1, WSX1, WSY1, VIDBCPDXOH,
     &   VIDBCPDYOH, CORIF, PER, FACE, FF, EFA, EMO, AMIG, PR2,
     &   QN1, EN1, QN0, ElevDisc, QN2, EN0, iLump, BCFLAG_LNM, EN2,
     &   TKM, NPERSEG, NNPERBC, IPERCONN, UU0, VV0, QX0, QY0, TK0, TK2,
     &   QX2, QY2, UU2, VV2, windlim
#ifdef CMPI
     &   , dumy1, dumy2
#endif
      USE ADC_CONSTANTS, ONLY: G, RHOWAT0
      USE MESH, ONLY : NE, NP, NM, DP, X, Y, TotalArea, Areas, NeiTab,
     &                  NNEIGH, SFAC
      USE BOUNDARIES, ONLY : NETA, NFLUXB, NFLUXF, NFLUXGBC, NFLUXRBC,
     &   NFLUXIB, NOPE, NVEL, NBD, NBV, LBCODEI, BndLen2O3, NPEBC
      USE ITPACKV
      USE NodalAttributes, ONLY : FRIC, Tau0Var, HBREAK, FTHETA, FGAMMA,
     &     IFLINBF, IFNLBF, IFHYBF, EVM, LoadAdvectionState, advectlocal
#ifdef CMPI
      USE MESSENGER
#endif
      USE WIND, ONLY: windLimiter
      use mod_logging, only: nscreen, t_log_scope, init_log_scope

      IMPLICIT NONE

      INTEGER IE, I, J                           !local loop counters
      INTEGER IT
      INTEGER  NM1, NM2, NM3
      INTEGER NC1, NC2, NC3, NCEle, NCI, NCJ
      INTEGER NCyc
      INTEGER NBDI
      INTEGER OnDiag, OffDiag

      REAL(8) A00pB00
      REAL(8) BCXAvg, BCYAvg
      REAL(8) BndLenO6NC    !BNDLEN2O3NC, NCBND need to be removed from global.f and put in original GWCE subroutine
      REAL(8) BSXN1, BSXN2, BSXN3, BSYN1, BSYN2, BSYN3, BSXAvg, BSYAvg
      REAL(8) CorifAvg
      REAL(8) DPAvg, GDPAvgOAreaIE4
      REAL(8) DispX, DispY, DispXAvg, DispYAvg
      REAL(8) E0N1, E0N2, E0N3, E0XGrad2A, E0YGrad2A
      REAL(8) E1N1, E1N2, E1N3, E1XGrad2A, E1YGrad2A
      REAL(8) E1N1SQ, E1N2SQ, E1N3SQ
      REAL(8) ESN1, ESN2, ESN3, ESAvg
      REAL(8) EVMN1, EVMN2, EVMN3, EVMXGrad, EVMYGrad, EVMAvgODT
      REAL(8) EVMEle, EVMSmag
      REAL(8) GHAvg, GHAvgOAreaIE2, GOAreaIE4
      REAL(8) H1N1, H1N2, H1N3, H2N1, H2N2, H2N3, HAvg
      REAL(8) H2OTotalArea
      REAL(8) LSXXGradA, LSXYGradA, LSYXGradA, LSYYGradA
      REAL(8) LSXXEle, LSXYEle, LSYXEle, LSYYEle
      REAL(8) MsFacR
      REAL(8) MX, MY, MXAvg, MYAvg
      REAL(8) JXAvg, JYAvg
      REAL(8) Pr1N1, Pr1N2, Pr1N3
      REAL(8) QX1N1, QX1N2, QX1N3, QY1N1, QY1N2, QY1N3, QX1Avg, QY1Avg
      REAL(8) SFacAvg
      REAL(8) T0N1,T0N2, T0N3
      REAL(8) Tau0Avg, Tau0QXAvg, Tau0QYAvg
      REAL(8) Tau0XGrad2A, Tau0YGrad2A, Tau0SpaVar
      REAL(8) TEMP_LV_A1, TEMP_LV_A2, TEMP_LV_A3
      REAL(8) TiPN1, TiPN2, TiPN3
      REAL(8) UV0, UV1, UV2
      REAL(8) U1N1,U1N2,U1N3, U1Avg
      REAL(8) V1N1,V1N2,V1N3, V1Avg
      REAL(8) WSXAvg, WSYAvg

      REAL(8) AreaIE, AreaIE2, AreaIE4
      REAL(8) FDX1, FDX2, FDX3, FDY1, FDY2, FDY3
      REAL(8) TimeLoc, TimeH

ckmd   Added in parameters for the pc algorithm
      REAL(8) BSX0N1, BSX0N2, BSX0N3, BSY0N1
      REAL(8) BSY0N2, BSY0N3, BSX0Avg, BSY0Avg
      REAL(8) BSX2N1, BSX2N2, BSX2N3, BSY2N1
      REAL(8) BSY2N2, BSY2N3, BSX2Avg, BSY2Avg
      REAL(8) E2N1,E2N2,E2N3
      REAL(8) E0N1SQ, E0N2SQ, E0N3SQ
      REAL(8) E2N1SQ, E2N2SQ, E2N3SQ
      REAL(8) H0N1, H0N2, H0N3, H00
      REAL(8) QX0N1, QX0N2, QX0N3, QY0N1, QY0N2, QY0N3, QX0Avg, QY0Avg
      REAL(8) QX2N1, QX2N2, QX2N3, QY2N1, QY2N2, QY2N3, QX2Avg, QY2Avg
      REAL(8) Tau0QX0Avg, Tau0QY0Avg, Tau0QX2Avg, Tau0QY2Avg
      REAL(8) Tau0SpaVar0, Tau0SpaVar2
      REAL(8) U0N1,U0N2,U0N3, U0Avg
      REAL(8) V0N1,V0N2,V0N3, V0Avg
      REAL(8) U2N1,U2N2,U2N3, U2Avg
      REAL(8) V2N1,V2N2,V2N3, V2Avg
      REAL(8) timewtgwce0,timewtgwce1,timewtgwce2,timeagflag
      REAL(8) :: arg, argj
      REAL(8) :: celerity
      REAL(8) :: etratio
      INTEGER :: ier
      INTEGER :: nbdj
      REAL(8) :: rff
      REAL(8) :: qforcei, qforcej
      REAL(8):: fwsx1, fwsx2, fwsx3
      REAL(8):: fwsy1, fwsy2, fwsy3

      LOG_SCOPE_TRACED("gwce_new_pc", GWCE_TRACING)

ckmd    Must reset the result vector to zero before recomputing
ckmd  the next time level.
      DO I=1,NP
         GWCE_LV(I) =0.D0
      END DO

C     Consistent mass matrix: ILump=0, lumped mass matrix: ILump=1
C     Re-compute these local values

      OnDiag=(1+ILump)*2                         !diagonal coefficient
      OffDiag=(1-ILump)                          !off diagonal coefficient

c...
C...  Compute the GWCE load vector GWCE_LV
C...  This is done primarily element by element by forming
C...  temporary vectors and then assembling at the end.
C...  This has been set up to unroll loops to optimize performance
C...  on vector processors.
C...
C...  Elevation and flux boundary conditions are imposed after the
C...  element by element assembly section.
C...

C...  Initialize variables to zero if these forcings are not used

      IF((NWS.NE.0).OR.(NRS.NE.0)) THEN
      ELSE
        WSXAvg=0.d0
        WSYAvg=0.d0
        Pr1N1=0.d0
        Pr1N2=0.d0
        Pr1N3=0.d0
      ENDIF

      IF (CTIP) THEN
      ELSE
        TiPN1=0.d0
        TiPN2=0.d0
        TiPN3=0.d0
      ENDIF

      IF(C3D) THEN
      ELSE
        DispXAvg=0.d0
        DispYAvg=0.d0
      ENDIF

      IF(CBaroclinic) THEN
      ELSE
        BCXAvg=0.d0
        BCYAvg=0.d0
      ENDIF

C...  Compute the Lateral Stress Field using the 2 Part velocity approach (nonsymmetric or symmetric)

      IF ((CGWCE_LS_2PartV).OR.(CGWCE_LS_2PartSV)) THEN

         DO I=1,NP
            LSXX(I)=0.d0
            LSXY(I)=0.d0
            LSYX(I)=0.d0
            LSYY(I)=0.d0
         ENDDO

         DO IE=1,NE
            NM1=NM(IE,1)
            NM2=NM(IE,2)
            NM3=NM(IE,3)
            NC1=NODECODE(NM1)
            NC2=NODECODE(NM2)
            NC3=NODECODE(NM3)
            NCEle=NC1*NC2*NC3*NOFF(IE)
            SFacAvg=(SFAC(NM1)+SFAC(NM2)+SFAC(NM3))/3.d0
            FDX1 = (Y(NM2)-Y(NM3))*SFacAvg               !b1
            FDX2 = (Y(NM3)-Y(NM1))*SFacAvg               !b2
            FDX3 = (Y(NM1)-Y(NM2))*SFacAvg               !b3
            FDY1 = X(NM3)-X(NM2)                         !a1
            FDY2 = X(NM1)-X(NM3)                         !a2
            FDY3 = X(NM2)-X(NM1)                         !a3
            LSXXGradA=(UU1(NM1)*FDX1+UU1(NM2)*FDX2+UU1(NM3)*FDX3)/2.d0   !A*DUDX
            LSXYGradA=(UU1(NM1)*FDY1+UU1(NM2)*FDY2+UU1(NM3)*FDY3)/2.d0   !A*DUDY
            LSYXGradA=(VV1(NM1)*FDX1+VV1(NM2)*FDX2+VV1(NM3)*FDX3)/2.d0   !A*DVDX
            LSYYGradA=(VV1(NM1)*FDY1+VV1(NM2)*FDY2+VV1(NM3)*FDY3)/2.d0   !A*DVDY
            EVMEle=NCEle*(EVM(NM1)+EVM(NM2)+EVM(NM3))/3.d0
            ! If using Smagorinski vertically-integrated lateral stress coefficient
            IF ((CSmag_Eh).or.(Smag_Comp_Flag)) THEN  
               EVMSmag=EVMEle*
     &             sqrt((LSXXGradA-LSYYGradA)*(LSXXGradA-LSYYGradA)
     &                 +(LSYXGradA+LSXYGradA)*(LSYXGradA+LSXYGradA))
               !tcm v52.30.01 added test for limits
               IF(Smag_Comp_Flag) then
                  IF (EVMSmag .gt. SMAG_UPPER_LIM) EVMSmag = SMAG_UPPER_LIM
                  IF (EVMSmag .lt. SMAG_LOWER_LIM) EVMSmag = SMAG_LOWER_LIM
               ENDIF
               EVMEle=EVMSmag
            ENDIF
            LSXXEle = LSXXGradA*EVMEle
            LSXX(NM1)=LSXX(NM1)+LSXXEle
            LSXX(NM2)=LSXX(NM2)+LSXXEle
            LSXX(NM3)=LSXX(NM3)+LSXXEle
            LSXYEle = LSXYGradA*EVMEle
            LSXY(NM1)=LSXY(NM1)+LSXYEle
            LSXY(NM2)=LSXY(NM2)+LSXYEle
            LSXY(NM3)=LSXY(NM3)+LSXYEle
            LSYXEle = LSYXGradA*EVMEle
            LSYX(NM1)=LSYX(NM1)+LSYXEle
            LSYX(NM2)=LSYX(NM2)+LSYXEle
            LSYX(NM3)=LSYX(NM3)+LSYXEle
            LSYYEle = LSYYGradA*EVMEle
            LSYY(NM1)=LSYY(NM1)+LSYYEle
            LSYY(NM2)=LSYY(NM2)+LSYYEle
            LSYY(NM3)=LSYY(NM3)+LSYYEle
         ENDDO

         DO I=1,NP
            IF(TotalArea(I).NE.0.) THEN
C..............DMW202401 Use saved H2
               H2OTotalArea=H2(I)/TotalArea(I)
               IF (CGWCE_LS_2PartV) THEN          !nonsymmetric
                  LSXX(I)=H2OTotalArea*LSXX(I)
                  LSXY(I)=H2OTotalArea*LSXY(I)
                  LSYX(I)=H2OTotalArea*LSYX(I)
                  LSYY(I)=H2OTotalArea*LSYY(I)
               ENDIF
               IF (CGWCE_LS_2PartSV) THEN         !symmetric
                  LSXX(I)=H2OTotalArea*LSXX(I)
                  LSXY(I)=0.5d0*H2OTotalArea*(LSXY(I)+LSYX(I))
                  LSYX(I)=LSXY(I)
                  LSYY(I)=H2OTotalArea*LSYY(I)
               ENDIF
            ELSE
               LSXX(I)=0.d0
               LSXY(I)=0.d0
               LSYX(I)=0.d0
               LSYY(I)=0.d0
            ENDIF
         ENDDO

      ENDIF

C...  Compute the Lateral Stress Field using the 2 Part flux approach (nonsymmetric or symmetric)

      IF ((CGWCE_LS_2PartQ).OR.(CGWCE_LS_2PartSQ)) THEN

         DO I=1,NP
            LSXX(I)=0.d0
            LSXY(I)=0.d0
            LSYX(I)=0.d0
            LSYY(I)=0.d0
         ENDDO

         DO IE=1,NE
            NM1=NM(IE,1)
            NM2=NM(IE,2)
            NM3=NM(IE,3)
            NC1=NODECODE(NM1)
            NC2=NODECODE(NM2)
            NC3=NODECODE(NM3)
            NCEle=NC1*NC2*NC3*NOFF(IE)
            SFacAvg=(SFAC(NM1)+SFAC(NM2)+SFAC(NM3))/3.d0
            FDX1 = (Y(NM2)-Y(NM3))*SFacAvg               !b1
            FDX2 = (Y(NM3)-Y(NM1))*SFacAvg               !b2
            FDX3 = (Y(NM1)-Y(NM2))*SFacAvg               !b3
            FDY1 = X(NM3)-X(NM2)                         !a1
            FDY2 = X(NM1)-X(NM3)                         !a2
            FDY3 = X(NM2)-X(NM1)                         !a3
            EVMEle=NCEle*(EVM(NM1)+EVM(NM2)+EVM(NM3))/3.d0
            ! If using Smagorinski vertically-integrated lateral stress coefficient
            IF ((CSmag_Eh).or.(Smag_Comp_Flag)) THEN
               LSXXGradA=(UU1(NM1)*FDX1+UU1(NM2)*FDX2+UU1(NM3)*FDX3)/2.d0
               LSXYGradA=(UU1(NM1)*FDY1+UU1(NM2)*FDY2+UU1(NM3)*FDY3)/2.d0
               LSYXGradA=(VV1(NM1)*FDX1+VV1(NM2)*FDX2+VV1(NM3)*FDX3)/2.d0
               LSYYGradA=(VV1(NM1)*FDY1+VV1(NM2)*FDY2+VV1(NM3)*FDY3)/2.d0
               EVMSmag=EVMEle*
     &            sqrt((LSXXGradA-LSYYGradA)*(LSXXGradA-LSYYGradA)
     &                +(LSYXGradA+LSXYGradA)*(LSYXGradA+LSXYGradA))
               !tcm v52.30.01 added test for limits
               IF(Smag_Comp_Flag) then
                  IF (EVMSmag .gt. SMAG_UPPER_LIM) EVMSmag = SMAG_UPPER_LIM
                  IF (EVMSmag .lt. SMAG_LOWER_LIM) EVMSmag = SMAG_LOWER_LIM
               ENDIF
               EVMEle=EVMSmag
            ENDIF
            LSXXGradA=(QX1(NM1)*FDX1+QX1(NM2)*FDX2+QX1(NM3)*FDX3)/2.d0
            LSXYGradA=(QX1(NM1)*FDY1+QX1(NM2)*FDY2+QX1(NM3)*FDY3)/2.d0
            LSYXGradA=(QY1(NM1)*FDX1+QY1(NM2)*FDX2+QY1(NM3)*FDX3)/2.d0
            LSYYGradA=(QY1(NM1)*FDY1+QY1(NM2)*FDY2+QY1(NM3)*FDY3)/2.d0
            LSXXEle = LSXXGradA*EVMEle
            LSXX(NM1)=LSXX(NM1)+LSXXEle
            LSXX(NM2)=LSXX(NM2)+LSXXEle
            LSXX(NM3)=LSXX(NM3)+LSXXEle
            LSXYEle = LSXYGradA*EVMEle
            LSXY(NM1)=LSXY(NM1)+LSXYEle
            LSXY(NM2)=LSXY(NM2)+LSXYEle
            LSXY(NM3)=LSXY(NM3)+LSXYEle
            LSYXEle = LSYXGradA*EVMEle
            LSYX(NM1)=LSYX(NM1)+LSYXEle
            LSYX(NM2)=LSYX(NM2)+LSYXEle
            LSYX(NM3)=LSYX(NM3)+LSYXEle
            LSYYEle = LSYYGradA*EVMEle
            LSYY(NM1)=LSYY(NM1)+LSYYEle
            LSYY(NM2)=LSYY(NM2)+LSYYEle
            LSYY(NM3)=LSYY(NM3)+LSYYEle
         ENDDO

         DO I=1,NP
            IF(TotalArea(I).NE.0.) THEN
               IF (CGWCE_LS_2PartQ) THEN          !nonsymmetric
                  LSXX(I)=LSXX(I)/TotalArea(I)
                  LSXY(I)=LSXY(I)/TotalArea(I)
                  LSYX(I)=LSYX(I)/TotalArea(I)
                  LSYY(I)=LSYY(I)/TotalArea(I)
               ENDIF
               IF (CGWCE_LS_2PartSQ) THEN         !symmetric
                  LSXX(I)=LSXX(I)/TotalArea(I)
                  LSXY(I)=0.5d0*(LSXY(I)+LSYX(I))/TotalArea(I)
                  LSYX(I)=LSXY(I)
                  LSYY(I)=LSYY(I)/TotalArea(I)
               ENDIF
            ELSE
               LSXX(I)=0.d0
               LSXY(I)=0.d0
               LSYX(I)=0.d0
               LSYY(I)=0.d0
            ENDIF
         ENDDO

      ENDIF

      DO I=1,NP
ckmd
ckmd  Added in the three time levels for the tau term.
ckmd  Every term is updated for the three time levels.
ckmd
            UV0=SQRT(UU0(I)*UU0(I)+VV0(I)*VV0(I))
            UV1=SQRT(UU1(I)*UU1(I)+VV1(I)*VV1(I))
            UV2=SQRT(UU2(I)*UU2(I)+VV2(I)*VV2(I))
            H00=DP(I)+IFNLFA*ETA0(I)

C...........DMW202401 Use saved H1 and H2  
            TK0(I)=FRIC(I)*(IFLINBF + (UV0/H00)*(IFNLBF + IFHYBF*
     &           (1+(HBREAK/H00)**FTHETA)**(FGAMMA/FTHETA)))
            TK(I)=FRIC(I)*(IFLINBF + (UV1/H1(I))*(IFNLBF + IFHYBF*
     &           (1+(HBREAK/H1(I))**FTHETA)**(FGAMMA/FTHETA)))
            TK2(I)=FRIC(I)*(IFLINBF + (UV2/H2(I))*(IFNLBF + IFHYBF*
     &           (1+(HBREAK/H2(I))**FTHETA)**(FGAMMA/FTHETA)))
       END DO

ckmd      Added in the time weights
C...     Time weights for the nonlinear terms in the GWCE for
C...       the corrector step
          timewtgwce0=0.33d0
          timewtgwce1=0.34d0
          timewtgwce2=0.33d0
          timeagflag=1.0d0

C...  Assemble the GWCE RHS except for the boundary integral terms
ckmd  Renumber the GWCE loop for the corrector step

      DO IE=1,NE

C...     Set nodal values for each element
ckmd
ckmd  Define the needed product terms at three time levels
ckmd


Corbitt 120322: Localized Advection
         IF(LoadAdvectionState)CALL ADVECTLOCAL(IE)

         NM1=NM(IE,1)
         NM2=NM(IE,2)
         NM3=NM(IE,3)
         NC1=NODECODE(NM1)
         NC2=NODECODE(NM2)
         NC3=NODECODE(NM3)
         NCELE=NC1*NC2*NC3*NOFF(IE)
         E0N1=ETA0(NM1)
         E0N2=ETA0(NM2)
         E0N3=ETA0(NM3)
         E1N1=ETA1(NM1)
         E1N2=ETA1(NM2)
         E1N3=ETA1(NM3)
         E2N1=ETA2(NM1)
         E2N2=ETA2(NM2)
         E2N3=ETA2(NM3)
         E0N1SQ=E0N1*E0N1
         E0N2SQ=E0N2*E0N2
         E0N3SQ=E0N3*E0N3
         E1N1SQ=E1N1*E1N1
         E1N2SQ=E1N2*E1N2
         E1N3SQ=E1N3*E1N3
         E2N1SQ=E2N1*E2N1
         E2N2SQ=E2N2*E2N2
         E2N3SQ=E2N3*E2N3
         ESN1=ETAS0(NM1)
         ESN2=ETAS0(NM2)
         ESN3=ETAS0(NM3)
         U0N1=UU0(NM1)
         U0N2=UU0(NM2)
         U0N3=UU0(NM3)
         U1N1=UU1(NM1)
         U1N2=UU1(NM2)
         U1N3=UU1(NM3)
         U2N1=UU2(NM1)
         U2N2=UU2(NM2)
         U2N3=UU2(NM3)
         V0N1=VV0(NM1)
         V0N2=VV0(NM2)
         V0N3=VV0(NM3)
         V1N1=VV1(NM1)
         V1N2=VV1(NM2)
         V1N3=VV1(NM3)
         V2N1=VV2(NM1)
         V2N2=VV2(NM2)
         V2N3=VV2(NM3)
         QX0N1=QX0(NM1)
         QX0N2=QX0(NM2)
         QX0N3=QX0(NM3)
         QX1N1=QX1(NM1)
         QX1N2=QX1(NM2)
         QX1N3=QX1(NM3)
         QX2N1=QX2(NM1)
         QX2N2=QX2(NM2)
         QX2N3=QX2(NM3)
         QY0N1=QY0(NM1)
         QY0N2=QY0(NM2)
         QY0N3=QY0(NM3)
         QY1N1=QY1(NM1)
         QY1N2=QY1(NM2)
         QY1N3=QY1(NM3)
         QY2N1=QY2(NM1)
         QY2N2=QY2(NM2)
         QY2N3=QY2(NM3)
         H0N1=DP(NM1)+IFNLFA*E0N1
         H0N2=DP(NM2)+IFNLFA*E0N2
         H0N3=DP(NM3)+IFNLFA*E0N3
C........DMW202401 Use saved H1 and H2
         H1N1=H1(NM1)
         H1N2=H1(NM2)
         H1N3=H1(NM3)
         H2N1=H2(NM1)
         H2N2=H2(NM2)
         H2N3=H2(NM3)
         EVMN1=EVM(NM1)
         EVMN2=EVM(NM2)
         EVMN3=EVM(NM3)
         T0N1=Tau0Var(NM1)
         T0N2=Tau0Var(NM2)
         T0N3=Tau0Var(NM3)
         IF((NWS.NE.0).OR.(NRS.NE.0)) THEN     !wind or radiation stress
            Pr1N1=PR1(NM1)
            Pr1N2=PR1(NM2)
            Pr1N3=PR1(NM3)
         ENDIF
         IF (CTIP) THEN                        !tidal potential
            TiPN1=TiP1(NM1)
            TiPN2=TiP1(NM2)
            TiPN3=TiP1(NM3)
         ENDIF
         IF (C2DDI) THEN                       !2D bottom friction
            BSX0N1=TK0(NM1)*QX0N1
            BSY0N1=TK0(NM1)*QY0N1
            BSX0N2=TK0(NM2)*QX0N2
            BSY0N2=TK0(NM2)*QY0N2
            BSX0N3=TK0(NM3)*QX0N3
            BSY0N3=TK0(NM3)*QY0N3
            BSXN1=TK(NM1)*QX1N1
            BSYN1=TK(NM1)*QY1N1
            BSXN2=TK(NM2)*QX1N2
            BSYN2=TK(NM2)*QY1N2
            BSXN3=TK(NM3)*QX1N3
            BSYN3=TK(NM3)*QY1N3
            BSX2N1=TK2(NM1)*QX2N1
            BSY2N1=TK2(NM1)*QY2N1
            BSX2N2=TK2(NM2)*QX2N2
            BSY2N2=TK2(NM2)*QY2N2
            BSX2N3=TK2(NM3)*QX2N3
            BSY2N3=TK2(NM3)*QY2N3

         ENDIF
         IF (C3D) THEN                         !3D bottom friction
            BSXN1=BSX1(NM1)
            BSXN2=BSX1(NM2)
            BSXN3=BSX1(NM3)
            BSYN1=BSY1(NM1)
            BSYN2=BSY1(NM2)
            BSYN3=BSY1(NM3)
         ENDIF

         AreaIE2=Areas(IE)               !2A
         AreaIE=AreaIE2/2.d0             ! A
         AreaIE4=2.d0*AreaIE2            !4A

         SFacAvg=(SFAC(NM1)+SFAC(NM2)+SFAC(NM3))/3.d0

         FDX1 = (Y(NM2)-Y(NM3))*SFacAvg !b1 = 2*Area*dphi1/dx
         FDX2 = (Y(NM3)-Y(NM1))*SFacAvg !b2 = 2*Area*dphi2/dx
         FDX3 = (Y(NM1)-Y(NM2))*SFacAvg !b3 = 2*Area*dphi3/dx
         FDY1 = X(NM3)-X(NM2)           !a1 = 2*Area*dphi1/dy
         FDY2 = X(NM1)-X(NM3)           !a2 = 2*Area*dphi2/dy
         FDY3 = X(NM2)-X(NM1)           !a3 = 2*Area*dphi3/dy

C...     Compute part of several spatial gradients for use below

         E0XGrad2A=E0N1*FDX1+E0N2*FDX2+E0N3*FDX3        !2*Area*deta0/dx
         E0YGrad2A=E0N1*FDY1+E0N2*FDY2+E0N3*FDY3        !2*Area*deta0/dy
         E1XGrad2A=E1N1*FDX1+E1N2*FDX2+E1N3*FDX3        !2*Area*deta1/dx
         E1YGrad2A=E1N1*FDY1+E1N2*FDY2+E1N3*FDY3        !2*Area*deta1/dy
         Tau0XGrad2A=T0N1*FDX1+T0N2*FDX2+T0N3*FDX3      !2*Area*dTau0/dx
         Tau0YGrad2A=T0N1*FDY1+T0N2*FDY2+T0N3*FDY3      !2*Area*dTau0/dy

C...     Compute the Kolar & Gray lateral stress term extended for spatially varying EVM

         IF(CGWCE_LS_KGQ) THEN
            EVMXGrad=(EVMN1*FDX1+EVMN2*FDX2+EVMN3*FDX3)/AreaIE2
            EVMYGrad=(EVMN1*FDY1+EVMN2*FDY2+EVMN3*FDY3)/AreaIE2
            EVMAvgODT=((EVMN1+EVMN2+EVMN3)/3.d0)/DT
            MX=(EVMXGrad*(QX1N1*FDX1+QX1N2*FDX2+QX1N3*FDX3)
     &         +EVMYGrad*(QY1N1*FDX1+QY1N2*FDX2+QY1N3*FDX3)
     &         -EVMAvgODT*(ESN1*FDX1+ESN2*FDX2+ESN3*FDX3))/AreaIE2
            MY=(EVMXGrad*(QX1N1*FDY1+QX1N2*FDY2+QX1N3*FDY3)
     &         +EVMYGrad*(QY1N1*FDY1+QY1N2*FDY2+QY1N3*FDY3)
     &         -EVMAvgODT*(ESN1*FDY1+ESN2*FDY2+ESN3*FDY3))/AreaIE2
         ENDIF

C...     Compute the remainder of the 2 Part lateral stress terms

         IF((CGWCE_LS_2PartQ).OR.(CGWCE_LS_2PartV)) THEN
            MX=(LSXX(NM1)*FDX1+LSXX(NM2)*FDX2+LSXX(NM3)*FDX3
     &         +LSXY(NM1)*FDY1+LSXY(NM2)*FDY2+LSXY(NM3)*FDY3)/AreaIE2
            MY=(LSYX(NM1)*FDX1+LSYX(NM2)*FDX2+LSYX(NM3)*FDX3
     &         +LSYY(NM1)*FDY1+LSYY(NM2)*FDY2+LSYY(NM3)*FDY3)/AreaIE2
         ENDIF

C...     Compute the spatial gradients of the velocity dispersion terms if 3D
         IF (C3D) THEN !3D velocity dispersion
            DispX=(DUU1(NM1)*FDX1+DUU1(NM2)*FDX2+DUU1(NM3)*FDX3
     &            +DUV1(NM1)*FDY1+DUV1(NM2)*FDY2+DUV1(NM3)*FDY3)/AreaIE2
            DispY=(DUV1(NM1)*FDX1+DUV1(NM2)*FDX2+DUV1(NM3)*FDX3
     &            +DVV1(NM1)*FDY1+DVV1(NM2)*FDY2+DVV1(NM3)*FDY3)/AreaIE2
         ENDIF

C...     Compute elemental averages

         CorifAvg=(Corif(NM1)+Corif(NM2)+Corif(NM3))/3.d0
         Tau0Avg=(T0N1+T0N2+T0N3)/3.d0
         Tau0QX0Avg=(T0N1*QX0N1+T0N2*QX0N2+T0N3*QX0N3)/3.d0
         Tau0QY0Avg=(T0N1*QY0N1+T0N2*QY0N2+T0N3*QY0N3)/3.d0
         Tau0QXAvg=(T0N1*QX1N1+T0N2*QX1N2+T0N3*QX1N3)/3.d0
         Tau0QYAvg=(T0N1*QY1N1+T0N2*QY1N2+T0N3*QY1N3)/3.d0
         Tau0QX2Avg=(T0N1*QX2N1+T0N2*QX2N2+T0N3*QX2N3)/3.d0
         Tau0QY2Avg=(T0N1*QY2N1+T0N2*QY2N2+T0N3*QY2N3)/3.d0
         U0Avg=(U0N1+U0N2+U0N3)/3.d0
         V0Avg=(V0N1+V0N2+V0N3)/3.d0
         U1Avg=(U1N1+U1N2+U1N3)/3.d0
         V1Avg=(V1N1+V1N2+V1N3)/3.d0
         U2Avg=(U2N1+U2N2+U2N3)/3.d0
         V2Avg=(V2N1+V2N2+V2N3)/3.d0
         QX0Avg=(QX0N1+QX0N2+QX0N3)/3.d0
         QY0Avg=(QY0N1+QY0N2+QY0N3)/3.d0
         QX1Avg=(QX1N1+QX1N2+QX1N3)/3.d0
         QY1Avg=(QY1N1+QY1N2+QY1N3)/3.d0
         QX2Avg=(QX2N1+QX2N2+QX2N3)/3.d0
         QY2Avg=(QY2N1+QY2N2+QY2N3)/3.d0
         ESAvg=(ESN1+ESN2+ESN3)/3.d0
         DPAvg=(DP(NM1)+DP(NM2)+DP(NM3))/3.d0
         GDPAvgOAreaIE4=G*DPAvg/AreaIE4
         HAvg=(H1N1+H1N2+H1N3)/3.d0
         GHAvg=G*HAvg
         GHAvgOAreaIE2=GHAvg/AreaIE2
         BSX0Avg=(BSX0N1+BSX0N2+BSX0N3)/3.d0
         BSY0Avg=(BSY0N1+BSY0N2+BSY0N3)/3.d0
         BSXAvg=(BSXN1+BSXN2+BSXN3)/3.d0
         BSYAvg=(BSYN1+BSYN2+BSYN3)/3.d0
         BSX2Avg=(BSX2N1+BSX2N2+BSX2N3)/3.d0
         BSY2Avg=(BSY2N1+BSY2N2+BSY2N3)/3.d0
         MXAvg=MX           !lateral stresses are constant over an element
         MYAvg=MY           !lateral stresses are constant over an element
         IF((NWS.NE.0).OR.(NRS.NE.0)) THEN     !wind or radiation stress
            fwsx1 = 1.D0 ; fwsx2 = 1.D0 ; fwsx3 = 1.D0 ;
            fwsy1 = 1.D0 ; fwsy2 = 1.D0 ; fwsy3 = 1.D0 ;
            
C.....      DMW 202207 tail off wind forcing in very shallow water
            IF (WINDLIM.eqv..true.) THEN
               CALL windLimiter(H1N1,fwsx1)
               fwsy1 = fwsx1
               CALL windLimiter(H1N2,fwsx2)
               fwsy2 = fwsx2
               CALL windLimiter(H1N3,fwsx3)
               fwsy3 = fwsx3
            ENDIF
C.....      DMW            
         
            WSXAvg=(fwsx1*WSX1(NM1)+fwsx2*WSX1(NM2)+fwsx3*WSX1(NM3))/3.d0
            WSYAvg=(fwsy1*WSY1(NM1)+fwsy2*WSY1(NM2)+fwsy3*WSY1(NM3))/3.d0
         ENDIF
         IF (C3D.or.(CBaroclinic.and.abs(IDEN).eq.5)) THEN !3D velocity dispersion
            DispXAvg=IFNLCT*DispX
            DispYAvg=IFNLCT*DispY
         ENDIF
         IF(CBaroclinic) THEN
            BCXAvg=(H1N1*VIDBCPDXOH(NM1)+H1N2*VIDBCPDXOH(NM2)
     &                                       +H1N3*VIDBCPDXOH(NM3))/3.d0
            BCYAvg=(H1N1*VIDBCPDYOH(NM1)+H1N2*VIDBCPDYOH(NM2)
     &                                       +H1N3*VIDBCPDYOH(NM3))/3.d0
         ENDIF

C...     Compute additional partial factors

         MsFacR=AreaIE*(1.d0/DT-Tau0Avg/2.d0)/DT/12.d0
         GOAreaIE4=G/AreaIE4
         Tau0SpaVar0=(QX0Avg*Tau0XGrad2A+QY0Avg*Tau0YGrad2A)/6.d0
         Tau0SpaVar=(QX1Avg*Tau0XGrad2A+QY1Avg*Tau0YGrad2A)/6.d0
         Tau0SpaVar2=(QX2Avg*Tau0XGrad2A+QY2Avg*Tau0YGrad2A)/6.d0
         A00pB00=A00+B00

C...     Compute the JX, JY terms less the advection terms
         JXAvg = timewtgwce0*CorifAvg*QY0Avg+timewtgwce1*CorifAvg
     &                          *QY1Avg+timewtgwce2*CorifAvg*QY2Avg
     &          -IFNLFA*GOAreaIE4*timewtgwce0*(E0N1SQ*FDX1+E0N2SQ*FDX2
     &                                        +E0N3SQ*FDX3)
     &          -IFNLFA*GOAreaIE4*timewtgwce1*(E1N1SQ*FDX1+E1N2SQ*FDX2
     &                                        +E1N3SQ*FDX3)
     &          -IFNLFA*GOAreaIE4*timewtgwce2*(E2N1SQ*FDX1+E2N2SQ*FDX2
     &                                        +E2N3SQ*FDX3)
     &          -GHAvgOAreaIE2*((PR1N1-TiPN1)*FDX1
     &                     +(PR1N2-TiPN2)*FDX2+(PR1N3-TiPN3)*FDX3)
     &          +WSXAvg-timewtgwce0*BSX0Avg-timewtgwce1*BSXAvg
     &                                        -timewtgwce2*BSX2Avg
     &          +MXAvg-DispXAvg-BCXAvg
     &          +timewtgwce0*Tau0QX0Avg+timewtgwce1*Tau0QXAvg
     &                                 +timewtgwce2*Tau0QX2Avg
         JYAvg =-timewtgwce0*CorifAvg*QX0Avg-timewtgwce1*CorifAvg
     &                          *QX1Avg-timewtgwce2*CorifAvg*QX2Avg
     &          -IFNLFA*GOAreaIE4*timewtgwce0*(E0N1SQ*FDY1+E0N2SQ*FDY2
     &                                        +E0N3SQ*FDY3)
     &          -IFNLFA*GOAreaIE4*timewtgwce1*(E1N1SQ*FDY1+E1N2SQ*FDY2
     &                                        +E1N3SQ*FDY3)
     &          -IFNLFA*GOAreaIE4*timewtgwce2*(E2N1SQ*FDY1+E2N2SQ*FDY2
     &                                        +E2N3SQ*FDY3)
     &          -GHAvgOAreaIE2*((PR1N1-TiPN1)*FDY1
     &                    +(PR1N2-TiPN2)*FDY2+(PR1N3-TiPN3)*FDY3)
     &          +WSYAvg-timewtgwce0*BSY0Avg-timewtgwce1*BSYAvg
     &                                      -timewtgwce2*BSY2Avg
     &          +MYAvg-DispYAvg-BCYAvg
     &          +timewtgwce0*Tau0QY0Avg+timewtgwce1*Tau0QYAvg
     &                                    +timewtgwce2*Tau0QY2Avg

C...     Complete the JX, JY terms depending on the advection formulation
         IF(CGWCE_Advec_NC) THEN        !nonconservative advection
           JXAvg = JXAvg - IFNLCT*timewtgwce0*(
     &              QX0Avg*(U0N1*FDX1+U0N2*FDX2+U0N3*FDX3)
     &             +QY0Avg*(U0N1*FDY1+U0N2*FDY2+U0N3*FDY3))/AreaIE2
     &             - IFNLCT*timewtgwce1
     &             *(QX1Avg*(U1N1*FDX1+U1N2*FDX2+U1N3*FDX3)
     &             +QY1Avg*(U1N1*FDY1+U1N2*FDY2+U1N3*FDY3))/AreaIE2
     &             - IFNLCT*timewtgwce2
     &             *(QX2Avg*(U2N1*FDX1+U2N2*FDX2+U2N3*FDX3)
     &             +QY2Avg*(U2N1*FDY1+U2N2*FDY2+U2N3*FDY3))/AreaIE2
     &             +IFNLCAT*(timewtgwce0*U0Avg+timewtgwce1*U1Avg
     &             +timewtgwce2*U2Avg)
     &             *(timeagflag*0.5d0*((E2N1-E0N1+E2N2-E0N2
     &             +E2N3-E0N3)/DT)
     &             +(1.D0-timeagflag)*ESAvg/DT)
           JYAvg = JYAvg - IFNLCT*timewtgwce0*(
     &              QX0Avg*(V0N1*FDX1+V0N2*FDX2+V0N3*FDX3)
     &             +QY0Avg*(V0N1*FDY1+V0N2*FDY2+V0N3*FDY3))/AreaIE2
     &             - IFNLCT*timewtgwce1
     &             *(QX1Avg*(V1N1*FDX1+V1N2*FDX2+V1N3*FDX3)
     &             +QY1Avg*(V1N1*FDY1+V1N2*FDY2+V1N3*FDY3))/AreaIE2
     &             - IFNLCT*timewtgwce2
     &             *(QX2Avg*(V2N1*FDX1+V2N2*FDX2+V2N3*FDX3)
     &             +QY2Avg*(V2N1*FDY1+V2N2*FDY2+V2N3*FDY3))/AreaIE2
     &             +IFNLCAT*(timewtgwce0*V0Avg+timewtgwce1*V1Avg
     &             +timewtgwce2*V2Avg)
     &             *(timeagflag*0.5d0*((E2N1-E0N1+E2N2-E0N2
     &             +E2N3-E0N3)/DT)
     &             +(1.D0-timeagflag)*ESAvg/DT)
         ENDIF
         IF(CGWCE_Advec_C1) THEN        !conservative v1 advection
           JXAvg = JXAvg - IFNLCT*(
     &              (U1N1*QX1N1*FDX1+U1N2*QX1N2*FDX2
     &                              +U1N3*QX1N3*FDX3)
     &             +(U1N1*QY1N1*FDY1+U1N2*QY1N2*FDY2
     &                              +U1N3*QY1N3*FDY3))/AreaIE2
           JYAvg = JYAvg - IFNLCT*(
     &              (V1N1*QX1N1*FDX1+V1N2*QX1N2*FDX2
     &                              +V1N3*QX1N3*FDX3)
     &             +(V1N1*QY1N1*FDY1+V1N2*QY1N2*FDY2
     &                              +V1N3*QY1N3*FDY3))/AreaIE2
         ENDIF
         IF(CGWCE_Advec_C2) THEN        !conservative v2 advection
           JXAvg = JXAvg - IFNLCT*(
     &              QX1Avg*(U1N1*FDX1+U1N2*FDX2+U1N3*FDX3)
     &             +QY1Avg*(U1N1*FDY1+U1N2*FDY2+U1N3*FDY3)
     &             +U1Avg*(QX1N1*FDX1+QX1N2*FDX2+QX1N3*FDX3)
     &             +U1Avg*(QY1N1*FDY1+QY1N2*FDY2+QY1N3*FDY3))/AreaIE2
           JYAvg = JYAvg - IFNLCT*(
     &              QX1Avg*(V1N1*FDX1+V1N2*FDX2+V1N3*FDX3)
     &             +QY1Avg*(V1N1*FDY1+V1N2*FDY2+V1N3*FDY3)
     &             +V1Avg*(QX1N1*FDX1+QX1N2*FDX2+QX1N3*FDX3)
     &             +V1Avg*(QY1N1*FDY1+QY1N2*FDY2+QY1N3*FDY3))/AreaIE2
         ENDIF


C...     Assemble forcing for node NM1 (local index j=1)

         Temp_LV_A1=

C...     Transient and Tau0 terms from LHS
     &         (OnDiag*ESN1 + OffDiag*(ESN2+ESN3))*MsFacR

C...     Free surface terms from LHS (time levels s-1 & s)
     &        -GDPAvgOAreaIE4*(  C00  *(FDX1*E0XGrad2A+FDY1*E0YGrad2A)
     &                        +A00pB00*(FDX1*E1XGrad2A+FDY1*E1YGrad2A))

C...     Terms from momentum eqs.
     &        +(JXAvg*FDX1 + JYAvg*FDY1)/2.d0

C...     Spatially varying Tau0 terms
     &        +timewtgwce0*Tau0SpaVar0+timewtgwce1*Tau0SpaVar
     &                    +timewtgwce2*Tau0SpaVar2


C...     Assemble forcing for node NM2 (local index j=2)

         Temp_LV_A2=

C...     Transient and Tau0 terms from LHS
     &         (OnDiag*ESN2 + OffDiag*(ESN1+ESN3))*MsFacR

C...     Free surface terms from LHS (time levels s-1 & s)
     &        -GDPAvgOAreaIE4*(  C00  *(FDX2*E0XGrad2A+FDY2*E0YGrad2A)
     &                        +A00pB00*(FDX2*E1XGrad2A+FDY2*E1YGrad2A))

C...     Terms from momentum eqs.
     &        +(JXAvg*FDX2 + JYAvg*FDY2)/2.d0

C...     Spatially varying Tau0 terms
     &        +timewtgwce0*Tau0SpaVar0+timewtgwce1*Tau0SpaVar
     &                   +timewtgwce2*Tau0SpaVar2


C...     Assemble forcing for node NM3 (local index j=3)

         Temp_LV_A3=

C...     Transient and Tau0 terms from LHS
C...    (consistent mass matrix: ILump=0, lumped mass matrix: ILump=1)
     &         (OnDiag*ESN3 + OffDiag*(ESN1+ESN2))*MsFacR

C...     Free surface terms from LHS (time levels s-1 & s)
     &        -GDPAvgOAreaIE4*(  C00  *(FDX3*E0XGrad2A+FDY3*E0YGrad2A)
     &                        +A00pB00*(FDX3*E1XGrad2A+FDY3*E1YGrad2A))

C...     Terms from momentum eqs.
     &        +(JXAvg*FDX3 + JYAvg*FDY3)/2.d0

C...     Spatially varying Tau0 terms
     &        +timewtgwce0*Tau0SpaVar0+timewtgwce1*Tau0SpaVar
     &                    +timewtgwce2*Tau0SpaVar2


C...     Put these partial products directly into nodal storage
         GWCE_LV(NM1)=GWCE_LV(NM1)+Temp_LV_A1*NCEle
         GWCE_LV(NM2)=GWCE_LV(NM2)+Temp_LV_A2*NCEle
         GWCE_LV(NM3)=GWCE_LV(NM3)+Temp_LV_A3*NCEle

c        IF(IE.EQ.1) THEN
c           WRITE(101,*) ' '
c           WRITE(101,*) '  ************* GWCE Load Vector ************'
c           WRITE(101,*) '  Time Step = ',IT
c           ENDIF
c        WRITE(101,*) IE, ESN1, ESN2, ESN3
c        WRITE(101,*) IE, TEMP_LV_A1, TEMP_LV_A2, TEMP_LV_A3

ckmd  Change the number of the loop
      END DO      !End of elemental loop


C...  Save the elevation at the past time step into Eta1 and zero out Eta2
ckmd
ckmd  Already did this and haven't advanced in time yet, so just
ckmd  comment out the save elevation line. But we do need to zero
ckmd  out eta2 because it's involved in the summation below.
ckmd
      DO I=1,NP
c         Eta1(I)=Eta2(I)
         Eta2(I)=0.0d0
      END DO

C...  At elevation boundary condition nodes, determine the elevation at
C...  the s+1 time step
C...
C...  For periodic elevation boundary conditions

      DO J=1,NBFR
         IF(PER(J).EQ.0.) THEN
            NCYC=0
         ELSE
            NCYC=INT(timeh/PER(J))
         ENDIF
         ARGJ=AMIG(J)*(timeh-NCYC*PER(J))+FACE(J)
         RFF=FF(J)*RampElev
         DO I=1,NETA
            ARG=ARGJ-EFA(J,I)
            NBDI=NBD(I)
            Eta2(NBDI)=Eta2(NBDI)+EMO(J,I)*RFF*COS(ARG)
         END DO
      END DO

C...  FOR APERIODIC ELEVATION BOUNDARY CONDITION

       IF (NPEBC) THEN
         IF(TimeLoc.GT.ETIME2) THEN
            ETIME1=ETIME2
            ETIME2=ETIME1+ETIMINC
            DO J=1,NETA
               ESBIN1(J)=ESBIN2(J)
               READ(19,*) ESBIN2(J)
            END DO
         ENDIF
         ETRATIO=(TimeLoc-ETIME1)/ETIMINC
         DO I=1,NETA
            NBDI=NBD(I)
            Eta2(NBDI)=RampElev
     &           *(ESBIN1(I)+ETRATIO*(ESBIN2(I)-ESBIN1(I)))
         END DO
      ENDIF


C...  IMPOSE NORMAL FLOW, RADIATION OR GRADIENT BOUNDARY CONDITIONS
C...  ALONG FLOW BOUNDARY TO LOAD VECTOR GWCE_LV(I)

C...  Note 2, Boundary conditions using specified fluxes (LBCODEI < 29)
C...  assume that QN is positive into the domain.  QFORCEJ has a -1
C...  built in and the terms are not explicitly negated. Boundary
C...  conditions using computed fluxes (LBCODEI 30, 40) compute a normal
C...  flux that  is positive out of the domain.  Therefore, to match
C...  the formulation these terms must be explicitly multiplied by -1.

C...Note 3, Eta1 is the latest computed elevation (it was updated above).

      IF((NFLUXF.EQ.1).OR.(NFLUXB.EQ.1).OR.(NFLUXIB.EQ.1)
     &     .OR.(NFLUXGBC.EQ.1).OR.(NFLUXRBC.EQ.1)) THEN
         QFORCEJ=0.d0
         NBDJ=0
         DO J=1,NVEL
            NBDI=NBDJ
            QFORCEI=QFORCEJ
            NBDJ=NBV(J)

            IF((LBCODEI(J).LE.29).OR.(LBCODEI(J).EQ.64))     ! 64 is added for VEW  08-22-2022 SB
     &         QFORCEJ=(QN2(J)-QN0(J))/DT2+Tau0VAR(NBDJ)*QN1(J)

            IF(LBCODEI(J).EQ.30) THEN
C..............DMW202401 Use saved H1
               CELERITY=SQRT(G*H1(NBDJ))
               QFORCEJ=-CELERITY*ETAS(NBDJ)/DT - Tau0VAR(NBDJ)*QN1(J)
               ENDIF

            IF(LBCODEI(J).EQ.32) THEN
C..............DMW202401 Use saved H1
               CELERITY=SQRT(G*H1(NBDJ))
               QFORCEJ=(QN1(J)-QN0(J))/DT
     &              -CELERITY*(ETAS(NBDJ)-(EN1(J)-EN0(J)))/DT
     &              +TAU0VAR(NBDJ)*(QN1(J)-CELERITY*(ETA1(NBDJ)-EN1(J)))
               ENDIF

            IF((LBCODEI(J).EQ.40).OR.(LBCODEI(J).EQ.41)) QFORCEJ=
     &        -(QN1(J)-QN0(J))/DT - TAU0VAR(NBDJ)*(QN1(J)+QN0(J))/2.d0

            IF(J.EQ.1) CYCLE

            NCI=NodeCode(NBDI)
            NCJ=NodeCode(NBDJ)
            BndLenO6NC=NCI*NCJ*BndLen2O3(J-1)/4.d0
            GWCE_LV(NBDI)=GWCE_LV(NBDI)
     &                              + BndLenO6NC*(2.d0*QForceI+QForceJ)
            GWCE_LV(NBDJ)=GWCE_LV(NBDJ)
     &                              + BndLenO6NC*(2.d0*QForceJ+QForceI)
          ENDDO
        ENDIF

C...
C...  IMPOSE ELEVATION BOUNDARY CONDITIONS TO LOAD VECTOR GWCE_LV(I) NOTE; EP
C...  IS THE RMS OF ALL THE DIAGONAL MEMBERS IN THE GWCE.  IT IS USED TO
C...  SCALE THE DIAGONAL ELEMENT FOR THE ELEVATION SPECIFIED BOUNDARY
C...  NODES AND THEREFORE MUST ALSO BE USED TO SCALE THE RHS OF THE
C...  EQUATIONS
C...
      DO I=1,NETA
         NBDI=NBD(I)
         ETAS(NBDI)=ETA2(NBDI)-ETA1(NBDI)
         GWCE_LV(NBDI)=ETAS(NBDI)*NODECODE(NBDI)*EP
         DO J=2,NNEIGH(NBDI)
            GWCE_LV(NEITAB(NBDI,J))=GWCE_LV(NEITAB(NBDI,J))
     &           -ETAS(NBDI)*OBCCOEF(I,J-1)
         END DO
      END DO

C...
C...  SOLVE GWCE FOR ELEVATION AT NEW TIME LEVEL
C...

C...  UPDATE LOAD VECTOR INITIAL GUESS and DIAGONAL FOR GWCE SOLVE

#ifdef CMPI
C...UPDATE LOAD VECTOR INITIAL GUESS and DIAGONAL FOR GWCE SOLVE
      CALL UPDATER(GWCE_LV,COEF(:,1),DUMY1,2)
#endif

C...  JCG ITERATIVE MATRIX SOLVER
      IPARM(1)=ITMAX
      RPARM(1)=CONVCR   ! see GWCE_New
      CALL JCG(NP,MNP,MNEI,NEITAB,COEF,GWCE_LV,ETAS,
     &     IWKSP,NW,WKSP,IPARM,RPARM,IER)

      NUMITR=IPARM(1)
      DO I=1,NP
         ETA2(I)=NODECODE(I)*ETAS(I)+ETA1(I) !COMPUTE NEW ELEVATIONS
      END DO

C     UPDATE ELEVATIONS

#ifdef CMPI
      CALL UPDATER(ETA2,DUMY1,DUMY2,1)
#endif

ckmd
ckmd  Eta2 values are now corrected elevations at time level s+1.
ckmd

      RETURN
C**********************************************************************
      END SUBROUTINE GWCE_NEW_PC
C**********************************************************************

C*************************************************************************
C   Subroutine to check if elemental slope limiting is needed
C       Chris Massey, USACE-ERDC-CHL Dec. 8, 2014 -- Removed this
C         section from timestep subroutine and put it in its own
C         subroutine.
C     jgf53.dev: Moved to GWCE module. 
C*************************************************************************
      subroutine check_slopes(it,TimeLoc)
      USE MOD_SIZES, ONLY : mnproc, myproc
      use global, only : eta2,nodecode,NOFF,ESLCOUNT,
     &      nodes_lg, IFSFM
      use mod_logging, only : t_log_scope, init_log_scope, screenUnit,
     &      allMessage, logMessage, DEBUG, ECHO, INFO, WARNING, ERROR
      use mesh, only : nm, ne, areas, FDXE, FDYE,
     &      SFacEle, SFMYEle, SFMXEle
      use NodalAttributes, ONLY : LoadEleSlopeLim,
     &     elemental_slope_limiter_active,
     &     elemental_slope_limiter_grad_max,
     &     elemental_slope_limiter_max_exceeded,
     &     LoadCondensedNodes, NCondensedNodes

      implicit none
      INTEGER, intent(in) :: IT
      Real(8), intent(in) :: TimeLoc
      INTEGER IE,I
      INTEGER NM1, NM2, NM3, NM123
      INTEGER NC1, NC2, NC3, NCEle, NCI
      REAL(8) DEta2DX, DEta2DY, DEta2Mag
      REAL(8) SFacAvg, SFmxAvg, SFmyAvg, sfdxfac, sfdyfac 
      REAL(8) FDX1,FDX2,FDX3,FDY1,FDY2,FDY3
      REAL(8) :: AreaIE2
      integer nodeNumber ! fulldomain node number where wse slope is exceeded
      character(1024) :: scratchMessage

      LOG_SCOPE_TRACED("check_slopes", GWCE_TRACING)
      ! jgf51.47: Per Rick's specification, start off by deactivating
      ! any slope limitation triggered in the previous time step;
      ! we have a fresh start each time step in determining whether
      ! to activate slope limiting at each node. 
      ! jgf51.50: Added this back to the subroutine version of the
      ! slope limiter. 
      elemental_slope_limiter_active(:) = .false.

Cobell  CHECK IF THE LOCAL GRADIENT FOR ELEMENTS IS EXCEEDED AND TRIGGER THE
C...  ELEMENTAL SLOPE LIMITER ACCORDINGLY (original routine by Crystal Fulcher)

      DO IE=1,NE
         NM1=NM(IE,1)
         NM2=NM(IE,2)
         NM3=NM(IE,3)
         NC1=NODECODE(NM1)
         NC2=NODECODE(NM2)
         NC3=NODECODE(NM3)
         NCEle=NC1*NC2*NC3*NOFF(IE)
         IF(NCEle.EQ.0)THEN
            CYCLE  ! this element is dry, go to the next one
         ENDIF
         AreaIE2 = Areas(IE)
C.... Beg WP:
         SFacAvg = SFacEle(IE)
C..... BEG DW/WJP
         SFmxAvg = SFMXEle(IE) ; 
         SFmyAvg = SFMYEle(IE) ; 
         sfdxfac = (1 - IFSFM)*SFacAvg + IFSFM*SFmxAvg ;
         sfdyfac = (1 - IFSFM)*1.0D0 + IFSFM*SFmyAvg ;
C..... END DW/WJP
         FDX1 = FDXE(1,IE)*sfdxfac ; !c FDX1=(Y(NM2)-Y(NM3))*MX !b1*mx
         FDX2 = FDXE(2,IE)*sfdxfac ; !c FDX2=(Y(NM3)-Y(NM1))*MX !b2*mx
         FDX3 = FDXE(3,IE)*sfdxfac ; !c FDX3=(Y(NM1)-Y(NM2))*MX !b3*mx
         FDY1 = FDYE(1,IE)*sfdyfac ; !c FDY1=(X(NM3)-X(NM2))*MY !a1*my
         FDY2 = FDYE(2,IE)*sfdyfac ; !c FDY2=(X(NM1)-X(NM3))*MY !a2*my
         FDY3 = FDYE(3,IE)*sfdyfac ; !c FDY3=(X(NM2)-X(NM1))*MY !a3*my         
C.... end WP
         dEta2Dx  = (Eta2(NM1)*FDX1+Eta2(NM2)*FDX2+Eta2(NM3)*FDX3)
     &                 /AreaIE2
         dEta2Dy  = (Eta2(NM1)*FDY1+Eta2(NM2)*FDY2+Eta2(NM3)*FDY3)
     &                 /AreaIE2
         dEta2Mag = sqrt(dEta2Dx*dEta2Dx + dEta2Dy*dEta2Dy)
         !
         ! jgf51.51: Now that the slope limiter gets reset at 
         ! every time step, I had to rewrite the logging so that
         ! a log message is only written the first time the slope
         ! limiter is activated at a node during a particular run.
         DO I=1,3
            ! If the limiter is on already, go to the next node. 
            IF (elemental_slope_limiter_active(NM(IE,I))) CYCLE
            ! If this is one of the condensed nodes, go to the next node. 10/12/2023 sb
            IF (LoadCondensedNodes) THEN
                IF (NCondensedNodes(NM(IE,I)) > 0) CYCLE
            ENDIF
            ! Compare the elemental slope to the maximum elemental gradient.
            grad_check: IF (dEta2Mag.GE.
     &           ABS(elemental_slope_limiter_grad_max(NM(IE,I)))) THEN
               ! jgf51.51: Log the fulldomain node number.
               nodeNumber = nm(ie,i)
               if (mnproc.gt.1) then
                  nodeNumber = nodes_lg(nm(ie,i))
               endif
               ! zc - If gradmax is positive or zero, activate slope
               ! limiting. 
               grad_case: if (elemental_slope_limiter_grad_max(nm(ie,i))
     &               .ge.0.0d0) then
                  ! If it is the first time that the slope limiter
                  ! has been activated at this node, write a log 
                  ! message. 
                  if (eslcount(nm(ie,i)).eq.0) then
                     write(scratchMessage,1983) nodeNumber,dEta2Mag, 
     &                     elemental_slope_limiter_grad_max(NM(IE,I)),
     &                     it, timeLoc
                     call allMessage(INFO,scratchMessage)
                     eslcount(nm(ie,i)) = 1 ! for output file
                  endif
                  elemental_slope_limiter_active(NM(IE,I)) = .true.
               else
                  ! Just print log message the first time the 
                  ! gradient is exceeded. 
                  IF (elemental_slope_limiter_max_exceeded(NM(IE,I))
     &                  .eqv..false.) THEN
                     write(scratchMessage,1984) nodeNumber,dEta2Mag, 
     &                     elemental_slope_limiter_grad_max(NM(IE,I)),
     &                     it, timeLoc
                     call allMessage(INFO,scratchMessage)
                     elemental_slope_limiter_max_exceeded(NM(IE,I)) =
     &                      .true.
                  endif
               endif grad_case
            endif grad_check
         enddo ! loop around nodes of an element
      enddo ! loop over the elements

1983  format('Elemental slope limiter turned on at fulldomain node ',i0,
     &  ' where the elemental slope is ',1pE12.4E3,
     &  ' and the maximum elemental slope is ',1pE12.4E3,
     &  ' on time step ',i0,' and time = ',e15.8,'.')

1984  format('Maximum elemental slope exceeded at fulldomain node ',i0,
     &  ' where the elemental slope is ',1pE12.4E3,
     &  ' and the maximum elemental slope is ',1pE12.4E3,
     &  ' on time step ',i0,' and time = ',e15.8,'.')

C...  END CHECKING ELEMENT GRADIENTS

      !-----------------------------------------------------------------
      END SUBROUTINE CHECK_SLOPES
      !-----------------------------------------------------------------   
C
C***********************************************************************

C***********************************************************************
C  Apply Elemental Slope Limiter 
C    Chris Massey, USACE-ERDC-CHL, Dec. 8, 2014 
C       Made into a subroutine
C     jgf53.dev: Moved to GWCE module. 
C***********************************************************************
C
      SUBROUTINE APPLY_SLOPE_LIMITS(ETA2Lim,LocNP)
      use global, only : nodecode,NOFF,IFNLFA
      use mod_logging, only : t_log_scope, init_log_scope,
     &      allMessage, logMessage, DEBUG, ECHO, INFO, WARNING, ERROR
      use mesh, only : ne, nm, areas, totalArea
      use NodalAttributes, ONLY : LoadEleSlopeLim,
     &     elemental_slope_limiter_active
      implicit none
      integer :: IE,NM1,NM2,NM3,NC1,NC2,NC3,NCEle
      integer, intent(in) :: LocNP
      REAL(8) :: EtaN1,EtaN2,EtaN3,EtaN123
      real(8), intent(inout) :: Eta2lim(LocNP)
      REAL(8) :: AreaEle
      REAL(8), ALLOCATABLE, SAVE :: elevSum(:) ! used if elemental slope limiter is active
      LOGICAL, SAVE :: firstCall = .true.

      LOG_SCOPE_TRACED("check_slopes", GWCE_TRACING)

      IF (LoadEleSlopeLim.eqv..true.) THEN
         IF (firstCall.eqv..true.) THEN
            allocate(elevSum(LocNP))
            firstCall = .false.
            elevSum(:) = 0.d0
         ENDIF
      ENDIF


C       ELEMENTAL SLOPE LIMITER
C
C        CHECK TO SEE IF A HIGH GRADIENT HAS BEEN DETECTED IN THE PREVIOUS
C        TIME STEP AND APPLY SMOOTHING IF DESIRED. -ZC

      IF (LoadEleSlopeLim.eqv..true.) THEN
C
         elevSum(:) = 0.d0
         DO IE=1,NE
            NM1=NM(IE,1)
            NM2=NM(IE,2)
            NM3=NM(IE,3)
            NC1=NODECODE(NM1)
            NC2=NODECODE(NM2)
            NC3=NODECODE(NM3)
            NCEle=NC1*NC2*NC3*NOFF(IE)
            EtaN1=IFNLFA*Eta2Lim(NM1)
            EtaN2=IFNLFA*Eta2Lim(NM2)
            EtaN3=IFNLFA*Eta2Lim(NM3)
            AreaEle=NCEle*Areas(IE)/2.d0
            EtaN123=(EtaN1+EtaN2+EtaN3)/3.d0
            elevSum(NM1)=elevSum(NM1)+AreaEle*EtaN123
            elevSum(NM2)=elevSum(NM2)+AreaEle*EtaN123
            elevSum(NM3)=elevSum(NM3)+AreaEle*EtaN123
         ENDDO

Cobell   CHECK TO SEE IF A HIGH GRADIENT HAS BEEN DETECTED IN THE PREVIOUS
C        TIME STEP AND APPLY SMOOTHING IF DESIRED. THIS ROUTINE PARALLELS THE
C        ABOVE ROUTINE.
         WHERE ((elemental_slope_limiter_active.eqv..true.).and.
     &         (TotalArea.ne.0.d0))
               Eta2Lim = elevSum / TotalArea
         END WHERE
      ENDIF

C... Will apply the updating outside the subroutine
!#ifdef CMPI
!      CALL UPDATER(ETA2Lim,DUMY1,DUMY2,1)
!#endif


      RETURN

      END SUBROUTINE APPLY_SLOPE_LIMITS

C***********************************************************************

!----------------------------------------------------------------------
!     S U B R O U T I N E   E N F O R C E  G  W  C  E  L  V  O  B
!----------------------------------------------------------------------
!     This subroutine changes the value of the GWCE_LV vector
!     elements of the outer boundary nodes of subdomains so
!     that jcg solver leads to the enforced values of ETA for
!     the outer boundary nodes.
!     (Moved from subdomain.F to gwce.F to allow GWCE_LV and COEF
!     to be module-private to gwce)
!----------------------------------------------------------------------
      SUBROUTINE enforceGWCELVob()
      use mod_sizes, only : mnei
      use global, only : etas
      use mesh, only : neitab
      use mod_subdomain, only : nobn, obn
      implicit none
      integer :: i,j,n,neighbor
      real(8) :: newGWCElv

      do i=1,nobn
          n = obn(i)
          newGWCElv = 0.d0
          do j=1,mnei
              neighbor = neitab(n,j)
              if (neighbor.ne.0) then
                  newGWCElv = newGWCElv + COEF(n,j)*ETAS(neighbor)
              endif
          enddo
          GWCE_LV(n) = newGWCElv
      enddo

      END SUBROUTINE enforceGWCELVob
!----------------------------------------------------------------------

C----------------------------------------------------------------------
C----------------------------------------------------------------------
      end module gwce
C----------------------------------------------------------------------
C----------------------------------------------------------------------
