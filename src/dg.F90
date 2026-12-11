
module DG

   use mod_sizes, only: mne, mnp, mneta, mnbfr, mnei, mnffr, mnbfr

   implicit none
   private
   public :: ze, ze_nodal, U_modal, V_modal, nedel, wdflg, neled, ncele, dg_basis
   public :: rhs_ze, g2root, slopeflag
   public :: phi_corner, el_count, eletab, leq, nleq, nleqg
   public :: needn, qnph_dg, qnam_dg, nedno
   public :: sinnx, cosnx, hb, xlen, nedsd, niedn, nagp, xfac, yfac
   public :: dbathdx, bath, srfac, sfac_elem, phi_area, negp, phi_edge
   public :: wegp, bathed, sfaced, xegp, emo_dg, efa_dg
   public :: M_inv, dbathdy, needs, nieds, dofh, pa
   public :: mned, nedges
   public :: psi2, psi3, psi1, etiminc_dg
   public :: edgeq, nfeds, qtratio
   public :: nfedn, fluxtype, jumpX, jumpY
   public :: trace_node

   ! Local number of the node whose momentum terms are printed this step
   ! (0 = none). Set each step by DG_HYDRO_TIMESTEP from the &dgControl
   ! traceNode/traceStart options (dg_control module).
   integer :: trace_node = 0

   protected :: nedel, neled
   protected :: g2root, slopeflag
   protected :: phi_corner, el_count, eletab, leq, nleq, nleqg
   protected :: needn, nedno
   protected :: sinnx, cosnx, hb, xlen, nedsd, niedn, nagp, xfac, yfac
   protected :: dbathdx, bath, srfac, sfac_elem, phi_area, negp, phi_edge
   protected :: wegp, bathed, sfaced, xegp, emo_dg, efa_dg
   protected :: M_inv, dbathdy, needs, nieds, dofh, pa
   protected :: psi2, psi3, psi1, etiminc_dg
   protected :: edgeq, nfeds, qtratio
   protected :: nfedn

   public :: prep_DG, modal_to_nodal

   integer, parameter, private :: sz = 8

  !! Listing of public variables

   real(SZ), allocatable :: ZE(:, :, :)
  !! `ze(i,j,k)` = ith mode of water elevation on element j at RK stage k
   real(SZ), allocatable :: ZE_nodal(:, :, :)
   !! nodal representation of ZE, local to each element. Contains two timesteps.
   real(SZ), allocatable :: U_modal(:, :)
  !! `u_modal(i,j)` = ith mode of x-velocity on element j
   real(sz), allocatable :: V_modal(:, :)
  !! `v_modal(i,j)` = ith mode of y-velocity on element j
   integer, allocatable :: WDFLG(:)
  !! Same as `NOFF(j)`: 1 if element j is wet, 0 if dry
   integer, allocatable :: NCELE(:)
  !! `NCELE` = `NOFF*NODECODE(n1)*NODECODE(n2)*NODECODE(n3)`
   real(sz), allocatable :: jumpX(:), jumpY(:)

   integer :: fluxtype
   integer :: dofh
  !! DG polynomial order (degrees of freedom). Currently only 1 is supported.

   integer :: NAGP(8)
  !! `NAGP(i)` = number of area quadrature points for dofh = i
   integer :: NEGP(8)
  !! `NEGP(i)` = number of edge quadrature points for dofh = i

   integer :: EL
   integer :: J1, J2, J3
   integer :: NCHECK(8), NEDGES
   integer, parameter :: NRK = 1
  !! Number of time-stepping stages: forward Euler, eq. (5)
   integer :: NIEDS, NLEDS, NEEDS, NFEDS, NREDS, NEBEDS, NIBEDS
   integer :: NIBSEG, NEBSEG
   integer :: MNED
   integer, target :: MODAL_IC
   integer, target :: SLOPEFLAG
   integer, target :: pl, ph
   integer :: pa
   !

   !.....Declare real variables

   real(SZ) :: DOT, DPHIDX, DPHIDY
   real(SZ) :: EL_ANG
   real(SZ) :: MAG1, MAG2
   real(SZ) :: S1, S2, SAV

   !     sb...Wetting and drying

   ! LEDGE_NVEC(1,1:3,1:NELEM) = whether a node is on the land boundary
   ! LEDGE_NVEC(2,1:3,1:NELEM) = x component of the normal vector
   ! LEDGE_NVEC(3,1:3,1:NELEM) = y component of the normal vector

   !Declare some stuff for function parsing for bed load

   !.....Declare real variable arrays

   real(SZ) :: DRPSI(3), DSPSI(3)
   real(SZ) :: VEC1(2), VEC2(2)

   !.....Declare allocatable integer arrays

   integer, allocatable :: NCOUNT(:)
   integer, allocatable :: NEDEL(:, :), NEDNO(:, :), NEDSD(:, :)
   integer, allocatable :: NIEDN(:), NLEDN(:), NEEDN(:)
   integer, allocatable :: NFEDN(:), NREDN(:), NEBEDN(:), NIBEDN(:)
   integer, allocatable :: NIBSEGN(:, :)
   integer, allocatable :: NEBSEGN(:)
   integer, allocatable :: EL_NBORS(:, :)
   integer, allocatable :: BACKNODES(:, :)

   !.....Declare allocatable real arrays

   real(SZ), allocatable :: BATH(:, :, :), DBATHDX(:, :, :), DBATHDY(:, :, :)
   real(SZ), allocatable :: SFAC_ELEM(:, :, :)
   real(SZ), allocatable :: BATHED(:, :, :, :), SFACED(:, :, :, :)
   real(SZ), allocatable :: COSNX(:), SINNX(:)
   real(SZ), allocatable :: DP_NODE(:, :, :)
   real(SZ), allocatable :: DP_VOL(:, :)
   real(SZ), allocatable :: DRPHI(:, :, :), DSPHI(:, :, :)
   real(SZ), allocatable :: DRDX(:), DSDX(:), DRDY(:), DSDY(:)
   real(SZ), allocatable :: EFA_DG(:, :, :), EMO_DG(:, :, :)
   real(SZ), allocatable :: UFA_DG(:, :, :), UMO_DG(:, :, :)
   real(SZ), allocatable :: VFA_DG(:, :, :), VMO_DG(:, :, :)
   real(SZ), allocatable :: XLEN(:)
   real(SZ), allocatable :: HB(:, :, :)
   real(SZ), allocatable :: MANN(:, :)
   real(SZ), allocatable :: M_INV(:, :)
   real(SZ), allocatable :: PHI_AREA(:, :, :), PHI_EDGE(:, :, :, :)
   real(SZ), allocatable :: PHI_CORNER(:, :, :)
   real(SZ), allocatable :: PHI_CHECK(:, :, :)
   real(SZ), allocatable :: PHI_INTEGRATED(:, :)
   real(SZ), allocatable :: PSI1(:, :), PSI2(:, :), PSI3(:, :)
   real(SZ), allocatable :: CORI_EL(:), FRIC_EL(:)
   real(SZ), allocatable :: DPE_MIN(:)
   real(SZ), allocatable :: QNAM_DG(:, :, :), QNPH_DG(:, :, :)
   real(SZ), allocatable :: RHS_ZE(:, :, :)
   real(SZ), allocatable :: XAGP(:, :), YAGP(:, :), WAGP(:, :)
   real(SZ), allocatable :: XEGP(:, :), WEGP(:, :)
   real(SZ), allocatable :: SL3(:, :)
   real(SZ), allocatable :: XBC(:), YBC(:)
   real(SZ), allocatable :: XFAC(:, :, :, :), YFAC(:, :, :, :), &
                            SRFAC(:, :, :, :)
   real(SZ), allocatable :: EDGEQ(:, :, :, :)
   real(SZ), allocatable :: PHI(:)

   !.....These (below) are defined in prep_slopelim.F

   integer, allocatable :: bj(:)
   real(SZ), allocatable :: f(:, :, :, :)

   !.....These (below) are defined in slopelimiter.F

   ! namo - for ADCIRC -----------------------------------------------

   real(sz) :: G2ROOT

   real(SZ) :: etiminc_dg

   ! initialized in prep_DG.F
   real(SZ), allocatable ::    UMO(:, :), UFA(:, :), VMO(:, :), VFA(:, :)

   ! initialized in prep_DG.F
   integer, allocatable :: EL_COUNT(:)

   ! initialized in hstart.F

   ! initialized in write_results.F (temp variable?)

   ! init in prep_DG.F
   real(sz) :: qtratio

   ! initialized in prep_DG.F
   integer, allocatable :: NNOEL(:, :)

   ! initialized in read_input.F
   ! same as ibtype_orig in ADCIRC
   !INTEGER,ALLOCATABLE ::    SEGTYPE(:)

   ! initialized in prep_DG.F
   real(SZ), allocatable :: ANGTAB(:, :)
   integer, allocatable :: ELETAB(:, :)
   !INTEGER,ALLOCATABLE ::    NEITAB(:,:), neigh_elem(:,:)

   ! initialized in read_input.F
   ! this is probably the same as ndel?
   !integer, allocatable :: NEIGH_ELEM(:,:)

   ! init in prep_DG.F

   ! init in prep_DG.F
   real(sz), allocatable :: ydub(:, :, :)

   ! init in prep_DG.F
   real(8) :: x1, x2, x3, y1, y2, y3

   ! init in read_input.F / prep_DG.F
   integer :: nstartdry

   ! init in create_edge_data.F
   integer, allocatable ::    EDFLG(:, :)

   ! init in create_edge_data.F
   integer, allocatable ::    NELED(:, :)

   ! init in read_input.F
   ! NOTE: nndel = nneighele and ndel = neitabele
   !$$$      integer, allocatable :: nndel(:) ! number of elements associated with a node
   !$$$      integer, allocatable :: ndel(:,:) ! NDEL(I,J) = number of Jth element associated with node I
   !$$$      integer MNNDEL            ! max number of elements associated with a node

   ! init in create_edge_data.F
   integer, allocatable ::    NOT_AN_EDGE(:), weir_buddy_node(:, :)
   integer, allocatable ::    ONE_OR_TWO(:)

   ! more variables not in prep_DG but somewhere else in dgswem
   ! init in adcirc.F
   real(SZ) :: NLEQ, LEQ, NLEQG

   !**********************END OF DATA DECLARATIONS ***********************

contains

   !namo - allocate DG variables not in ADCIRC global.F

   subroutine alloc_adcirc()
      allocate (UMO(MNBFR, MNETA), UFA(MNBFR, MNETA))
      allocate (VMO(MNBFR, MNETA), VFA(MNBFR, MNETA))
      !ALLOCATE ( EL_COUNT(MNP) )
      !ALLOCATE ( NNOEL(MNP,mnei),CENTAB(MNP,mnei+1) )
      !ALLOCATE (ELETAB(MNP,mnei+1),ANGTAB(MNP,mnei+1))
      allocate (YDUB(36, MNE, 8))
      allocate (EDFLG(3, MNE))
      allocate (NELED(3, MNE))
      allocate (NOT_AN_EDGE(MNP))
      allocate (WEIR_BUDDY_NODE(MNP, 2))
      allocate (one_or_two(mnp))
      allocate (jumpX(MNP), jumpY(MNP))

   end subroutine alloc_adcirc

   subroutine ALLOC_NNOEL1()
      allocate (el_count(mnp))
   end subroutine ALLOC_NNOEL1

   subroutine ALLOC_NNOEL2(maxel)
      integer, intent(in) :: maxel
      allocate (NNOEL(MNP, MAXEL))
      allocate (ELETAB(MNP, MAXEL + 1), ANGTAB(MNP, MAXEL + 1))
   end subroutine ALLOC_NNOEL2

   !.....Set edge array sizes

   subroutine ALLOC_EDGES1()
      allocate (NEDNO(2, MNED), NEDEL(2, MNED), NEDSD(2, MNED))
      allocate (NIBSEGN(2, MNED))
      allocate (NEBSEGN(MNED))
      allocate (NIEDN(MNED), NLEDN(MNED), NEEDN(MNED))
      allocate (NFEDN(MNED), NREDN(MNED), NIBEDN(MNED), NEBEDN(MNED))
      allocate (NCOUNT(MNED))
      allocate (COSNX(MNED), SINNX(MNED), XLEN(MNED))
      return
   end subroutine ALLOC_EDGES1

   !.....Set DG SWE array sizes

   subroutine ALLOC_DG1()
      allocate (EFA_DG(MNBFR, NEEDS + 2, 2), EMO_DG(MNBFR, NEEDS + 2, 2))
      allocate (UFA_DG(MNBFR, NEEDS + 2, 2), UMO_DG(MNBFR, NEEDS + 2, 2))
      allocate (VFA_DG(MNBFR, NEEDS + 2, 2), VMO_DG(MNBFR, NEEDS + 2, 2))
      return
   end subroutine ALLOC_DG1

   subroutine ALLOC_DG2()
      allocate (QNAM_DG(MNFFR, NFEDS, 2), QNPH_DG(MNFFR, NFEDS, 2))
      return
   end subroutine ALLOC_DG2

   subroutine ALLOC_DG3()
      return
   end subroutine ALLOC_DG3

   subroutine ALLOC_DG4()
      !sb-20070228 NRK+1-->NRK+2 --- XX(:,:,NRK+2) will be used by slope limiter
      allocate (HB(DOFH, MNE, NRK + 2))
      allocate (MANN(DOFH, MNE)) !,arrayfix(DOFH,MNE,NRK+2) )
      allocate (U_modal(DOFH, MNE), V_modal(DOFH, MNE))
      allocate (ZE(DOFH, MNE, NRK + 2))
      allocate (ZE_nodal(3, MNE, 2))
      !sb-20060711 For wet/dry
      allocate (DPE_MIN(MNE))
      !em-2012 for sediment

      !--
      !sb-20070101
      !--
      allocate (RHS_ZE(DOFH, MNE, NRK))
      allocate (DRDX(MNE), DSDX(MNE), DRDY(MNE), DSDY(MNE))
      allocate (CORI_EL(MNE), FRIC_EL(MNE))
      allocate (PHI(DOFH))
      return
   end subroutine ALLOC_DG4

   !.....Set sizes for arrays used in orthobasis

   !.....Set sizes for arrays for area integrals

   subroutine ALLOC_AREA_GAUSS()
      allocate (XAGP(NAGP(ph), ph), YAGP(NAGP(ph), ph), WAGP(NAGP(ph), ph))
      allocate (PHI_AREA(DOFH, NAGP(ph) + 1, ph))
      allocate (DSPHI(DOFH, NAGP(ph) + 1, ph), DRPHI(DOFH, NAGP(ph) + 1, ph))
      allocate (PHI_CORNER(DOFH, 3, ph))
      allocate (PSI1(NAGP(ph), ph), PSI2(NAGP(ph), ph), PSI3(NAGP(ph), ph))
      allocate (BATH(NAGP(ph), MNE, ph), DBATHDX(NAGP(ph), MNE, ph))
      allocate (DBATHDY(NAGP(ph), MNE, ph))
      allocate (SFAC_ELEM(NAGP(ph), MNE, ph))
      allocate (XFAC(DOFH, NAGP(ph), MNE, ph), YFAC(DOFH, NAGP(ph), MNE, ph))
      allocate (SRFAC(DOFH, NAGP(ph), MNE, ph))
      return
   end subroutine ALLOC_AREA_GAUSS

   !.....Set sizes for arrays for edge integrals

   subroutine ALLOC_EDGE_GAUSS()
      allocate (XEGP(NEGP(ph), ph), WEGP(NEGP(ph), ph))
      allocate (PHI_EDGE(DOFH, NEGP(ph) + 1, 3, ph))
      allocate (M_INV(DOFH, ph))
      allocate (BATHED(NEGP(ph), 3, MNE, ph), SFACED(NEGP(ph), 3, MNE, ph))
      allocate (EDGEQ(DOFH, NEGP(ph), 3, ph))
      return
   end subroutine ALLOC_EDGE_GAUSS

   !.....Set sizes for the arrays for the slope limiter
   !.....slopelim arrays

   subroutine ALLOC_SLOPELIM()
      allocate (XBC(MNE), YBC(MNE))
      allocate (EL_NBORS(4, MNE))
      allocate (SL3(3, MNE))

      !.....These are defined in prep_slopelim.F

      allocate (bj(dofh))
      allocate (f(MNE, NAGP(ph), 0:ph, 0:ph))

      !.....These (below) are defined in slopelimiter.F (slopelimiter4)

   end subroutine ALLOC_SLOPELIM

   !sb...Set sizes for arrays for wetting and drying
   subroutine ALLOC_DG_WETDRY()
      allocate (WDFLG(MNE), ncele(MNE))
      allocate (DP_VOL(MNE, ph))
      allocate (PHI_INTEGRATED(DOFH, ph))
      allocate (PHI_CHECK(DOFH, NCHECK(ph), ph))
      allocate (DP_NODE(NCHECK(ph), MNE, ph))
      return
   end subroutine ALLOC_DG_WETDRY

   subroutine PREP_DG()
    !! Allocate and initialize DG variables for solving the
    !! continuity equation

      use adc_constants, only: G, rad2deg
      use mod_terminate, only: terminate, ADCIRC_EXIT_FAILURE
      use mod_sizes, only: myproc, mnffr
      use GLOBAL, only: ftiminc, eta2, efa, emo, noff, &
                        qnin1, qnam, qnph, qnin2, qtime1, h0, ifwind, nbfr, nffr, &
                        corif, &
                        nolifa, ihot, statim
      use NodalAttributes, only: STARTDRY, FRIC, GeoidOffset, &
                                 LoadGeoidOffset, LoadManningsN, ManningsN
#ifdef CMPI
      use MESSENGER_ELEM, only: msg_table_elem, message_start_elem
#endif
      use BOUNDARIES, only: NOPE, NVDLL, nvell, nbou, nvel, ibtype_orig, lbcodei
      use mesh, only: NE, NM, neitab, nneigh, ics, sfea0, &
                      X, Y, areas, DP, SFAC

      implicit none

      ! dummy
      integer :: maxel

      !.....Declare local variables
      logical :: wetflag
      real(sz) :: col
      real(sz) :: qtratio_dg

      integer :: n1, n2, n3
      integer :: II, l, DOF_0, j, k, kk, jj, i, chi, Q, M, P, SZ2, w
      real(sz) :: ireal, jjreal
      real(SZ) :: AREA, timedg
      real(SZ) :: ZE1, ZE2, ZE3
      real(SZ), allocatable :: VERT(:, :), BASIS(:), DBASIS(:, :)
      real(SZ), allocatable :: PTS(:, :), WTS(:), PT(:)
      real(sz) :: R
      integer :: ELEM, ADDGP, NEDGS
      integer :: phh, DIM, NQEDS
      real(SZ), allocatable :: hbo(:, :, :), &
                               ydubo(:, :)
      real(SZ), allocatable :: YELEM(:), YED(:), zeo(:, :, :)

      !     ....................................................................

      !.....Allocate variables from DG not already in ADCIRC
      call alloc_adcirc()

      !.....Define variables from read fort.dg routine (will be added later)
      TIMEDG = statim
      DIM = 2
      PL = 1
      PH = 1
      SLOPEFLAG = 6
      fluxtype = 2
      G2ROOT = sqrt(G/2.d0)

      !.....Set nonlinear flags
      ! Linear vs. nonlinear DG continuity follows NOLIFA, the ADCIRC finite-amplitude
      ! flag: NOLIFA=0 uses the still-water depth HB in the flux and wave speed
      ! (linear), NOLIFA>=1 uses HB+ZE. (DG-SWEM keyed this on NOLICAT, which in
      ! ADCIRC only refers to a GWCE time-derivative advective term.)
      if (nolifa == 0) then
         NLEQ = 0
         LEQ = 1
      else
         NLEQ = 1
         LEQ = 0
      end if
      NLEQG = NLEQ*G

      ! The linear LLF wave speed sqrt(g*HB) is NaN wherever HB <= 0.
      if (nolifa == 0 .and. minval(DP) <= 0.d0) then
         call terminate(exit_code=ADCIRC_EXIT_FAILURE, message= &
                        'NOLIFA=0 makes the DG continuity equation linear (depth = still-water '// &
                        'depth), which needs DP > 0 everywhere, but this mesh has DP <= 0. '// &
                        'Use NOLIFA=2 for wetting and drying.')
      end if

      IFWIND = 1
      allocate (hbo(36, MNE, 1), &
                ydubo(36, mne))
      allocate (YELEM(ph), YED(ph), zeo(36, mne, 1))
      allocate (PT(DIM))

      R = 6378206.4d0

      !.....Compute the degrees of freedom per element

      DOF_0 = (pl + 1)*(pl + 2)/2
      dofh = (ph + 1)*(ph + 2)/2

      pa = pl

      !.....Compute the number of gauss points needed for the edge integrals

      call ALLOC_DG4()
      pa = pl

      do chi = pl, ph
         NEGP(chi) = chi + 1
      end do

#ifdef CMPI
      call MSG_TABLE_ELEM() ! Read Message-Passing Tables
#endif

      !.....Create the edge based data

      if (MYPROC == 0) then
         print *, 'CREATING EDGE DATA...'
         print *, ''
      end if
      call CREATE_EDGE_DATA()
      if (MYPROC == 0) then
         print *, 'CREATING EDGE DATA DONE'
         print *, ''
      end if

#ifdef CMPI
      call MESSAGE_START_ELEM() ! Startup persistent message passing
#endif

      !.....Re-arrange elevation specified boundary segment data for DG

      if (NEEDS > 0) then
         call ALLOC_DG1()
         II = 1
         JJ = 1
         do I = 1, NBFR
            do J = 1, NOPE
               do K = 1, NVDLL(J) - 1
                  EMO_DG(I, II, 1) = EMO(I, JJ)
                  EMO_DG(I, II, 2) = EMO(I, JJ + 1)
                  EFA_DG(I, II, 1) = EFA(I, JJ)
                  EFA_DG(I, II, 2) = EFA(I, JJ + 1)
                  UMO_DG(I, II, 1) = UMO(I, JJ)
                  UMO_DG(I, II, 2) = UMO(I, JJ + 1)
                  UFA_DG(I, II, 1) = UFA(I, JJ)
                  UFA_DG(I, II, 2) = UFA(I, JJ + 1)
                  VMO_DG(I, II, 1) = VMO(I, JJ)
                  VMO_DG(I, II, 2) = VMO(I, JJ + 1)
                  VFA_DG(I, II, 1) = VFA(I, JJ)
                  VFA_DG(I, II, 2) = VFA(I, JJ + 1)
                  II = II + 1
                  JJ = JJ + 1
               end do
               JJ = JJ + 1
            end do
            II = 1
            JJ = 1
         end do
      end if

      !.....Re-arrange non-zero flow specified boundary segment data for DG

      if (NFEDS > 0) then
         call ALLOC_DG2()
         II = 1
         JJ = 1
         do I = 1, MNFFR
            if (NFFR == 0) then
               QTRATIO_DG = (TIMEDG - QTIME1)/FTIMINC
               NQEDS = 0
               do J = 1, NVEL
                  if ((LBCODEI(J) == 2) .or. (LBCODEI(J) == 12) &
                      .or. (LBCODEI(J) == 22)) then
                     NQEDS = NQEDS + 1
                     if (NQEDS <= NFEDS) then
                        QNAM_DG(1, NQEDS, 1) = (QNIN1(J) + &
                                                QTRATIO_DG*(QNIN2(J) - QNIN1(J)))
                        QNPH_DG(1, NQEDS, 1) = 0.d0
                        QNAM_DG(1, NQEDS, 2) = (QNIN1(J + 1) + &
                                                QTRATIO_DG*(QNIN2(J + 1) - QNIN1(J + 1)))
                        QNPH_DG(1, NQEDS, 2) = 0.d0
                     end if
                  end if
               end do
            else
               do J = 1, NBOU
                  if ((ibtype_orig(J) == 2) .or. (ibtype_orig(J) == 12) &
                      .or. (ibtype_orig(J) == 22)) then
                     do K = 1, NVELL(J) - 1
                        QNAM_DG(I, II, 1) = QNAM(I, JJ)
                        QNAM_DG(I, II, 2) = QNAM(I, JJ + 1)
                        QNPH_DG(I, II, 1) = QNPH(I, JJ)
                        QNPH_DG(I, II, 2) = QNPH(I, JJ + 1)
                        II = II + 1
                        JJ = JJ + 1
                     end do
                     JJ = JJ + 1
                  end if
               end do
               II = 1
               JJ = 1
            end if
         end do
      end if

      !.....If there are internal barriers allocate some stuff

      if (NIBEDS /= 0) call ALLOC_DG3()

      !.....Allocate the array for node to element table

      call ALLOC_NNOEL1()

      !.....Determine the number of elements connected at each node

      EL_COUNT = 0
      MAXEL = 1
      do K = 1, 3
         do J = 1, MNE
            N1 = NM(J, K)
            EL_COUNT(N1) = EL_COUNT(N1) + 1
         end do
      end do
      MAXEL = maxval(EL_COUNT)

      !.....Allocate the array for the node to element table

      call ALLOC_NNOEL2(maxel)

      !.....Construct node to element table

      EL_COUNT = 0
      do K = 1, 3
         do J = 1, MNE
            N1 = NM(J, K)
            NNOEL(N1, 1 + EL_COUNT(N1)) = J
            EL_COUNT(N1) = EL_COUNT(N1) + 1
         end do
      end do

      !.....Construct node to element angle table

      do I = 1, MNP
         !ETAMAX(I) = -99999
         KK = 1
         ELETAB(I, 1) = I
         S1 = SFAC(I)
         J1 = NEITAB(I, 1)
         do K = 1, NNEIGH(I) - 1
            J2 = NEITAB(I, 1 + K)
            if (K < (NNEIGH(I) - 1)) then
               J3 = NEITAB(I, 2 + K)
            else
               J3 = NEITAB(I, 2)
            end if
            do J = 1, EL_COUNT(I)
               EL = NNOEL(I, J)
               N1 = NM(EL, 1)
               N2 = NM(EL, 2)
               N3 = NM(EL, 3)
               if ((J1 == N1) .or. (J1 == N2) .or. (J1 == N3)) then
                  if ((J2 == N1) .or. (J2 == N2) .or. (J2 == N3)) then
                     if ((J3 == N1) .or. (J3 == N2) .or. (J3 == N3)) then
                        ELETAB(I, 1 + KK) = EL
                        S2 = SFAC(J2)
                        SAV = (S1 + S2)/2.d0
                        VEC1(1) = X(J1) - X(J2)
                        VEC1(2) = SAV*(Y(J1) - Y(J2))
                        VEC2(1) = X(J1) - X(J3)
                        VEC2(2) = SAV*(Y(J1) - Y(J3))
                        MAG1 = sqrt(VEC1(1)**2 + VEC1(2)**2)
                        MAG2 = sqrt(VEC2(1)**2 + VEC2(2)**2)
                        DOT = dot_product(VEC1, VEC2)
                        EL_ANG = acos(DOT/(MAG1*MAG2))
                        ANGTAB(I, KK + 1) = RAD2DEG*EL_ANG
                        KK = KK + 1
                        exit
                     end if
                  end if
               end if
            end do
         end do
      end do

      !     C.....Allocate some DG stuff

      !     CALL ALLOC_DG4()

      !.....Initialize the DG arrays

      ZE = 0.d0
      zeo = 0.d0
      hbo = 0.d0
      hb = 0.d0
      RHS_ZE = 0.d0
      !.....If using modal initial conditions transform the bathymetry from
      !.....nodal coordinates to modal dof

      ! namo - set eta to constant to test projection to modal
      ! ETA2 = 0.1
      ! hotstart = .false.

      do J = 1, MNE
         N1 = NM(J, 1)
         N2 = NM(J, 2)
         N3 = NM(J, 3)
         hbo(1, J, 1) = 1.d0/3.d0*(DP(N1) + DP(N2) + DP(N3))
         hbo(2, J, 1) = -1.d0/6.d0*(DP(N1) + DP(N2)) + 1.d0/3.d0*DP(N3)
         hbo(3, J, 1) = -0.5d0*DP(N1) + 0.5d0*DP(N2)

         ydubo(1, J) = 1.d0/3.d0*(Y(N1) + Y(N2) + Y(N3))
         ydubo(2, J) = -1.d0/6.d0*(Y(N1) + Y(N2)) &
                       + 1.d0/3.d0*Y(N3)
         ydubo(3, J) = -0.5d0*Y(N1) + 0.5d0*Y(N2)

         ! namo - if hotstart from adcirc

         if (IHOT /= 0) then

            ZE(1, J, 1) = 1.d0/3.d0*(ETA2(N1) + ETA2(N2) + ETA2(N3))
            ZE(2, J, 1) = -1.d0/6.d0*(ETA2(N1) + ETA2(N2)) + 1.d0/3.d0*ETA2(N3)
            ZE(3, J, 1) = -0.5d0*ETA2(N1) + 0.5d0*ETA2(N2)

            do I = 1, 3
               col = ze(i, j, 1) + hbo(i, j, 1)
            end do
         end if
      end do

      if (LoadManningsN) then
         do J = 1, NE
            N1 = NM(J, 1)
            N2 = NM(J, 2)
            N3 = NM(J, 3)
            MANN(1, J) = 1.d0/3.d0*(ManningsN(N1) &
                                    + ManningsN(N2) + ManningsN(N3))
            MANN(2, J) = -1.d0/6.d0*(ManningsN(N1) &
                                     + ManningsN(N2)) + 1.d0/3.d0*ManningsN(N3)
            MANN(3, J) = -0.5d0*ManningsN(N1) + 0.5d0*ManningsN(N2)
         end do
      end if

      if (MODAL_IC == 0) then
         !     this assumes a cold start
         if (LoadGeoidOffset) then
            do J = 1, NE
               N1 = NM(J, 1)
               N2 = NM(J, 2)
               N3 = NM(J, 3)
               zeo(1, J, 1) = 1.d0/3.d0*(GeoidOffset(N1) + GeoidOffset(N2) + &
                                         GeoidOffset(N3))
               zeo(2, J, 1) = -1.d0/6.d0*(GeoidOffset(N1) + GeoidOffset(N2)) &
                              + 1.d0/3.d0*GeoidOffset(N3)
               zeo(3, J, 1) = -.5d0*GeoidOffset(N1) + .5d0*GeoidOffset(N2)
            end do
         end if
      end if

      !--

      !As part of initializing the system, let us determine the partials
      !of the sediment discharge equation, fed in by fort.dg

      if (MYPROC == 0) then
         print *, 'PREP FOR WET/DRY BEGINS...'
      end if

      !.....1. Set initial surface elevation above the bed elevation
      !.....if wetting-and-drying is enabled and the initial water depth is
      !.....not specified by fort.12
      !.....2. Set wet-and-dry elemental flags
      !.....3. Set the DOF at dry elements = 1
      do j = 1, ph
         jj = 2*j
         NEGP(j) = ceiling(real((jj + 3), 8)/2.0d0)
      end do

      NCHECK(1) = 3

      call ALLOC_DG_WETDRY()
      PHI_CHECK = 0.d0

      !.....Retrieve the normals to the edges

      call CALC_NORMAL()
      !***********************************************************************
      !.....Master element: triangle (ELEM = 1). Only linear triangles (ph = 1)
      !.....are supported.
      ELEM = 1

      !.....Area integral quadrature: 3-point rule exact for degree 2*ph = 2

      phh = 2*ph
      NAGP(ph) = 3
      call ALLOC_AREA_GAUSS()
      do j = 1, ph
         SZ2 = NAGP(j)
         allocate (PTS(SZ2, DIM), WTS(SZ2))

         call QUADRATURE(2*j, 'TRIANGLE', PTS, WTS, NAGP(j), SZ2, 2)
         XAGP(1:NAGP(j), j) = PTS(1:NAGP(j), 1)
         YAGP(1:NAGP(j), j) = PTS(1:NAGP(j), 2)

         WAGP(1:NAGP(j), j) = WTS(1:NAGP(j))
         deallocate (PTS, WTS)
      end do
      !.....Retrieve the edge integral gauss quadrature points

      do j = 1, ph

         if (j == 1) then

            NEGP(ph) = ceiling(real((phh + 3), 8)/2.0d0)
            call ALLOC_EDGE_GAUSS()

         end if
         jj = 2*j
         SZ2 = ceiling(real((jj + 3), 8)/2.0d0)
         NEGP(j) = SZ2

         allocate (PTS(SZ2, 1), WTS(SZ2))
         call gauss_lobatto_legendre(NEGP(j), PTS, WTS)

         XEGP(1:NEGP(j), j) = PTS(1:NEGP(j), 1)
         WEGP(1:NEGP(j), j) = WTS(1:NEGP(j))
         deallocate (PTS, WTS)
      end do

      !.....Evaluate the orthogonal basis and its derivatives at the area
      !.....gauss quadrature points

      !.....Determine vertices and element barycenter by elements type

      allocate (VERT(3, DIM))
      VERT(1, :) = [-1.d0, -1.d0]
      VERT(2, :) = [1.d0, -1.d0]
      VERT(3, :) = [-1.d0, 1.d0]
      ADDGP = 3

      !.....Loop over orders of polynomials required
      do w = 1, ph
         P = w
         L = w
         SZ2 = (P + 2)*(P + 1)**(DIM - 1)/2
         allocate (BASIS(SZ2), DBASIS(SZ2, DIM))

         !.......Calculate orthogonal basis functions and derivatives at
         !.......gauss area integral points, element barycenter and vertices

         !....Loop over area gauss points, then vertices
         do Q = 1, NAGP(L) + ADDGP
            if (Q <= NAGP(L)) then
               PT(1) = XAGP(Q, L)
               PT(2) = YAGP(Q, L)
            else
               PT(1) = VERT(Q - NAGP(L), 1)
               PT(2) = VERT(Q - NAGP(L), 2)
            end if

            !...........Evaluate basis functions for specified element at current
            !...........point, order basis functions hierarchically
            call ORTHOGONAL_BASIS(ELEM, PT, P, DIM, BASIS, DBASIS)
            if (Q <= NAGP(L)) then
               PHI_AREA(1:SZ2, Q, P) = BASIS
               DRPHI(1:SZ2, Q, P) = DBASIS(:, 1)
               DSPHI(1:SZ2, Q, P) = DBASIS(:, 2)
            else
               PHI_CORNER(:, Q - NAGP(L), P) = BASIS
            end if
         end do
         deallocate (BASIS, DBASIS)
      end do
      deallocate (VERT)

      !.....Evaluate the orthogonal basis at the edge gauss quadrature points

      NEDGS = 3

      do w = 1, ph
         P = w
         L = w
         SZ2 = (P + 2)*(P + 1)**(DIM - 1)/2
         allocate (BASIS(SZ2), DBASIS(SZ2, DIM))

         !........Calculate entries for inverse mass stiffness matrix

         !........For triangular elements
         M = 1
         do J = 0, P
            do I = 0, J
               ireal = real(i, 8)
               JJ = J - I
               jjreal = real(jj, 8)
               M_INV(M, P) = ((2.d0*Ireal + 1.d0)*(2.d0*JJreal + 2.d0*Ireal + 2.d0)/4.d0)
               M = M + 1
            end do
         end do

         !........Loop over edges
         do II = 1, NEDGS
            !..........Loop over edge gauss points
            do Q = 1, NEGP(L)
               !..............Edge gauss point on the master triangle edge II
               if (II == 1) then
                  PT(1) = -XEGP(Q, L)
                  PT(2) = XEGP(Q, L)
               elseif (II == 2) then
                  PT(1) = -1.d0
                  PT(2) = -XEGP(Q, L)
               else
                  PT(1) = XEGP(Q, L)
                  PT(2) = -1.d0
               end if

               !..............Evaluate basis functions for specified element at current
               !..............point, order basis functions hierarchically
               call ORTHOGONAL_BASIS(ELEM, PT, P, DIM, BASIS, DBASIS)
               PHI_EDGE(:, Q, II, P) = BASIS
            end do

         end do
         deallocate (BASIS, DBASIS)
      end do
      !***********************************************************************

      !.....Do the L2-projection of the initial conditions

      !hb = 0.D0
      !qx = 0.D0
      !qy = 0.D0
      !ze = 0.D0
      !ydub = 0.d0
      !hb1 = 0.D0
      !
      hb(1:dofh, :, 1) = hbo(1:dofh, :, 1)

      if (IHOT == 0) then
         ze(1:dofh, :, 1) = zeo(1:dofh, :, 1)
      end if

      ydub(1:dofh, :, 1) = ydubo(1:dofh, :)
      do chi = pl, ph
      end do
      !....if layers are on, distribute them evenly across the total bed load
      !....other approaches are clearly available, this is a simple choice
      !....adapt for higher order initial data

      do J = 1, NE
         DPE_MIN(J) = min(DP(NM(J, 1)), DP(NM(J, 2)), DP(NM(J, 3)))
      end do

      !.....Compute the values of the nodal basis functions at the
      !.....area gauss quadrature points, at every p level chi

      do chi = 1, ph
         do I = 1, NAGP(chi)
            PSI1(I, chi) = -1.d0/2.d0*(XAGP(I, chi) + YAGP(I, chi))
            PSI2(I, chi) = 1.d0/2.d0*(XAGP(I, chi) + 1.d0)
            PSI3(I, chi) = 1.d0/2.d0*(YAGP(I, chi) + 1.d0)
         end do
      end do

      !.....Store the derivatives of the (linear) nodal basis functions

      DRPSI(1) = -1.d0/2.d0
      DRPSI(2) = 1.d0/2.d0
      DRPSI(3) = 0.d0
      DSPSI(1) = -1.d0/2.d0
      DSPSI(2) = 0.d0
      DSPSI(3) = 1.d0/2.d0

      !.....Pre-compute the derivatives of the coordinate transformation for
      !.....each element

      do J = 1, MNE

         !.....Retrieve the global node numbers for the element

         N1 = NM(J, 1)
         N2 = NM(J, 2)
         N3 = NM(J, 3)
         x1 = x(n1)
         y1 = y(n1)
         x2 = x(n2)
         y2 = y(n2)
         x3 = x(n3)
         y3 = y(n3)
         AREA = (X1 - X3)*(Y2 - Y3) + (X3 - X2)*(Y1 - Y3)
         area = area*.5d0

         !.....Compute the derivatives of the coordinate transformation

         DRDX(J) = 1.d0/AREA*(Y(N3) - Y(N1))
         DSDX(J) = 1.d0/AREA*(Y(N1) - Y(N2))

         DRDY(J) = 1.d0/AREA*(X(N1) - X(N3))
         DSDY(J) = 1.d0/AREA*(X(N2) - X(N1))

         !.......Compute elemental Coriolis and friction terms

         CORI_EL(J) = (CORIF(N1) + CORIF(N2) + CORIF(N3))/3.d0
         FRIC_EL(J) = (FRIC(N1) + FRIC(N2) + FRIC(N3))/3.d0

         !.......Pre-compute the bathymetry and the gradient of the bathymetry at
         !.......the quadrature points and compute volume of water

         DP_VOL(J, :) = 0.d0
         SFAC_ELEM(:, J, :) = 0.d0

         chi = 1
         area_quad: do I = 1, NAGP(chi) ! Area quadrature points

            BATH(I, J, chi) = 0.d0
            DBATHDX(I, J, chi) = 0.d0
            DBATHDY(I, J, chi) = 0.d0
            YELEM(chi) = 0.d0

            do K = 1, (chi + 1)*(chi + 2)/2

               DPHIDX = DRPHI(K, I, chi)*DRDX(J) + DSPHI(K, I, chi)*DSDX(J)
               DPHIDY = DRPHI(K, I, chi)*DRDY(J) + DSPHI(K, I, chi)*DSDY(J)
               XFAC(K, I, J, chi) = M_INV(K, chi)*WAGP(I, chi)*DPHIDX
               YFAC(K, I, J, chi) = M_INV(K, chi)*WAGP(I, chi)*DPHIDY
               SRFAC(K, I, J, chi) = M_INV(K, chi)*WAGP(I, chi)* &
                                     PHI_AREA(K, I, chi)
               BATH(I, J, chi) = BATH(I, J, chi) + HB(K, J, 1)* &
                                 PHI_AREA(K, I, chi)
               YELEM(chi) = YELEM(chi) + YDUB(K, J, chi)* &
                            PHI_AREA(K, I, chi)

               if (ICS == 1) then
                  SFAC_ELEM(I, J, chi) = 1.0d0
               else
                  SFAC_ELEM(I, J, chi) = cos(SFEA0)/cos(YELEM(chi)/R)
               end if

               DBATHDX(I, J, chi) = DBATHDX(I, J, chi) + HB(K, J, 1)*DPHIDX
               DBATHDY(I, J, chi) = DBATHDY(I, J, chi) + HB(K, J, 1)*DPHIDY
               DP_VOL(J, chi) = DP_VOL(J, chi) + WAGP(I, chi)*HB(K, J, 1)* &
                                PHI_AREA(K, I, chi)

            end do

         end do area_quad

         do chi = 1, ph
            DP_VOL(J, chi) = 0.25d0*AREAS(J)*DP_VOL(J, chi)
         end do

         do chi = 1, ph

            if (chi >= 1) then

               do L = 1, 3
                  do I = 1, NEGP(chi) ! Edge quadrature points

                     BATHED(I, L, J, chi) = 0.d0
                     yed(chi) = 0.d0

                     do K = 1, (chi + 1)*(chi + 2)/2

                        BATHED(I, L, J, chi) = BATHED(I, L, J, chi) + HB(K, J, 1)* &
                                               PHI_EDGE(K, I, L, chi)

                        YED(chi) = YED(chi) + YDUB(K, J, chi)* &
                                   PHI_EDGE(K, I, L, chi)

                        if (ICS == 1) then
                           SFACED(I, L, J, chi) = 1.0d0
                        else
                           SFACED(I, L, J, chi) = cos(SFEA0)/cos(YED(chi)/R)
                        end if

                        EDGEQ(K, I, L, chi) = 2.0d0*M_INV(K, chi)* &
                                              PHI_EDGE(K, I, L, chi)*WEGP(I, chi)

                     end do
                  end do
               end do

            else

               do L = 1, 3
                  do I = 1, NEGP(chi) ! Edge quadrature points

                     BATHED(I, L, J, chi) = 0.d0
                     yed(chi) = 0.d0

                     do K = 1, (chi + 1)*(chi + 2)/2

                        BATHED(I, L, J, chi) = BATHED(I, L, J, chi) + HB(K, J, 1)* &
                                               PHI_EDGE(K, I, L, chi)

                        YED(chi) = YED(chi) + YDUB(K, J, chi)* &
                                   PHI_EDGE(K, I, L, chi)

                        if (ICS == 1) then
                           SFACED(I, L, J, chi) = 1.0d0
                        else
                           SFACED(I, L, J, chi) = cos(SFEA0)/cos(YED(chi)/R)
                        end if

                        EDGEQ(K, I, L, chi) = 2.0d0*M_INV(K, chi)* &
                                              PHI_EDGE(K, I, L, chi)*WEGP(I, chi)

                     end do
                  end do
               end do

            end if

         end do

         !........Store bathymetry at triangular vertices and edge gauss points
         !........for wet-dry

         do chi = 1, ph

            do I = 1, 3
               DP_NODE(I, J, chi) = DP(NM(J, I))
            end do

         end do
      end do

      do I = 1, 3
         do chi = 1, ph
            do K = 1, (chi + 1)*(chi + 2)/2
               PHI_CHECK(K, I, chi) = PHI_CORNER(K, I, chi)
            end do
         end do
      end do

      do chi = 1, ph
      end do
      !.....Integrate the basis functions

      PHI_INTEGRATED = 0.d0
      do chi = 1, ph
         do I = 1, NAGP(chi)
            do K = 1, (chi + 1)*(chi + 2)/2
               PHI_INTEGRATED(K, chi) = PHI_INTEGRATED(K, chi) + WAGP(I, chi)* &
                                        PHI_AREA(K, I, chi)
            end do
         end do
      end do
      !.....Wetting and drying is not turned on

      ! namo - disable this part on wet/dry

      wetflag = .true.

      NSTARTDRY = 0

      if (wetflag) then
         if (NOLIFA == 0 .or. NOLIFA == 1) then
            do J = 1, MNE
               WDFLG(J) = 1
               !DOFS(J) = 3
            end do

            !.....Wetting and drying is turned on but there are no dry nodes below
            !.....geoid

         elseif (NOLIFA == 2 .and. NSTARTDRY == 0) then

            do J = 1, MNE

               !.........Check to see if there are initially any dry nodes

               !ZE1 = 0.D0
               !ZE2 = 0.D0
               !ZE3 = 0.D0

               ZE1 = ze(1, J, 1)
               ZE2 = ze(1, J, 1)
               ZE3 = ze(1, J, 1)
               if (DP(NM(J, 1)) < H0) ZE1 = max(ze1, H0 - DP(NM(J, 1)))
               if (DP(NM(J, 2)) < H0) ZE2 = max(ze2, H0 - DP(NM(J, 2)))
               if (DP(NM(J, 3)) < H0) ZE3 = max(ze3, H0 - DP(NM(J, 3)))

               !.........If so set initial surface elevation values

               if (abs((ZE1 + ZE2 + ZE3)/3.d0 - ze(1, J, 1)) >= 1d-12) then
                  if (ze(1, J, 1) > (ZE1 + ZE2 + ZE3)/3.d0) then
                     ze(2, J, 1) = 0.d0
                     ze(3, J, 1) = 0.d0
                     ze(4:dofh, J, 1) = 0.d0 ! forced again for
                     ! transparency
                  else
                     ze(1, J, 1) = (ZE1 + ZE2 + ZE3)/3.d0
                     ze(2, J, 1) = -1.d0/6.d0*(ZE1 + ZE2) + 1.d0/3.d0*ZE3
                     ze(3, J, 1) = -0.5d0*ZE1 + 0.5d0*ZE2
                     ze(4:dofh, J, 1) = 0.d0 ! forced again for
                     ! transparency
                  end if

                  !............and set wet/dry flag (0 = dry, 1 = wet)

                  WDFLG(J) = 0
               else
                  WDFLG(J) = 1
               end if

            end do

            !.....If there are dry nodes below geoid

         elseif (NOLIFA == 2 .and. NSTARTDRY == 1) then

            !.......Loop over elements

            do J = 1, NE

               !........Retrieve global node numbers for element

               N1 = NM(J, 1)
               N2 = NM(J, 2)
               N3 = NM(J, 3)

               !........Check to see if nodes are initially dry

               ZE1 = 0.d0
               ZE2 = 0.d0
               ZE3 = 0.d0
               if (int(STARTDRY(N1)) == 1) ZE1 = H0 - DP(N1)
               if (DP(N1) < H0) ZE1 = H0 - DP(N1)
               if (int(STARTDRY(N2)) == 1) ZE2 = H0 - DP(N2)
               if (DP(N2) < H0) ZE2 = H0 - DP(N2)
               if (int(STARTDRY(N3)) == 1) ZE3 = H0 - DP(N3)
               if (DP(N3) < H0) ZE3 = H0 - DP(N3)

               if (MODAL_IC == 3) then
                  if (int(STARTDRY(N1)) == -88888) then
                     ZE1 = H0 - DP(N1)
                  else
                     ZE1 = STARTDRY(N1)
                  end if
                  if (int(STARTDRY(N2)) == -88888) then
                     ZE2 = H0 - DP(N2)
                  else
                     ZE2 = STARTDRY(N2)
                  end if
                  if (int(STARTDRY(N3)) == -88888) then
                     ZE3 = H0 - DP(N3)
                  else
                     ZE3 = STARTDRY(N3)
                  end if
               end if

               !.........If so set initial surface elevation values

               if (abs(ZE1 + ZE2 + ZE3) >= 0.d0) then
                  if (ze(1, J, 1) > (ZE1 + ZE2 + ZE3)/3.d0) then
                     ze(2, J, 1) = 0.d0
                     ze(3, J, 1) = 0.d0
                     ze(4:dofh, J, 1) = 0.d0 ! forced again for
                     ! transparency
                  else
                     ze(1, J, 1) = (ZE1 + ZE2 + ZE3)/3.d0
                     ze(2, J, 1) = -1.d0/6.d0*(ZE1 + ZE2) + 1.d0/3.d0*ZE3
                     ze(3, J, 1) = -0.5d0*ZE1 + 0.5d0*ZE2
                     ze(4:dofh, J, 1) = 0.d0 ! forced again for
                     ! transparency
                  end if

                  !...........Set wet/dry flag (0 = dry, 1 = wet)

                  WDFLG(J) = 0
               else
                  WDFLG(J) = 1
               end if
            end do
         end if

         if (MYPROC == 0) then
            print *, 'DONE'
            print *, ''
         end if

      end if

      !.....Prep the slopelimiter

      if (SLOPEFLAG /= 0) then
         if (MYPROC == 0) then
            print *, 'Slope limiting prep begins, "kshanti"'
            print *, 'Using slope limiter ', SLOPEFLAG
            print *, 'H0 = ', H0
         end if
         call ALLOC_SLOPELIM()
         call PREP_SLOPELIM()
         if (MYPROC == 0) then
            print *, 'Finished'
         end if
      end if
      !--
      ! 2/1/24 - Hot starting Only works when everything is wet
      ! ETA2, UU2, and VV2 have been read from a hotstart file
      ! after the call to HOTSTART() in adcirc.F
      !H2 = eta2 + dp

      NOFF = WDFLG

      call modal_to_nodal(ze(:, :, 1), ze_nodal(:, :, 2))
      call modal_to_nodal(ze(:, :, 1), ze_nodal(:, :, 1))

   end subroutine PREP_DG

   subroutine CALC_NORMAL()

      !.....Use appropriate modules

      use mesh, only: X, Y, sfac

      implicit none

      !.....Declare local variables

      integer :: i, n1, n2

      !.....Loop over the edges

      do I = 1, NEDGES

         !.....Retrieve the node numbers for the given edge

         N1 = NEDNO(1, I)
         N2 = NEDNO(2, I)

         !.....Compute an average SFAC to adjust normal for CPP coordinates

         SAV = (SFAC(N1) + SFAC(N2))/2.d0

         !.....Compute the length of the given egde

         XLEN(I) = sqrt((Y(N2) - Y(N1))**2.d0 &
                        + (X(N2) - X(N1))**2.d0)

         !.....Compute the components of the normal vector

         !COSNX(I) = SAV*(Y(N2) - Y(N1))/XLEN(I)
         COSNX(I) = (Y(N2) - Y(N1))/XLEN(I)
         SINNX(I) = -(X(N2) - X(N1))/XLEN(I)
      end do

      return
   end subroutine CALC_NORMAL

   !
   !     SUBROUTINE  CREATE_EDGE_DATA.F
   !
   !     This program takes the original ADCIRC data sets given in files
   !     'fort.14' and 'fort.15' and generates edge based data structures
   !
   !     Written by: Srinivas Chippada
   !
   !     Turned into a subroutine by Clint Dawson, May 2002
   !
   !     Modifications for different boundary types and notational changes
   !     made by Ethan Kubatko, March 2005
   !
   !     Modifications for parallel runs
   !     made by Shintaro Bunya, Aug 2005
   !
   !     Bug fix
   !     made by Shintaro Bunya, Aug 26, 2005
   !
   !     Modifications to skip an edge on a barriar overlapping on
   !     the external boundary.  Boundary edge creation in a group
   !     used to be aborted when such an edge is found.
   !     made by Shintaro Bunya, Sep  1, 2005
   !
   !     Speed up in generating edge pairs
   !     made by Shintaro Bunya, Feb 26, 2006
   !
   !***********************************************************************

   subroutine CREATE_EDGE_DATA()

      !.....Use appropriate modules

      !USE GLOBAL
      use mod_sizes, only: myproc
      use mesh, only: NM, NE, neitabele, nneighele
      use boundaries, only: nvel, ibconn, nvell, nbou, nope, nvdll, nbdv, &
                            nbv, nbvv, lbcodei, ibtype_orig
      implicit none

      !.....Declare local variables

      integer :: IED, JED, JJED, IEL, IEL1, IEL2, JJ1, JJ2
      !sb--
      integer :: JEL, JJEL, ED_ID, I, J, K
      !--
      integer :: I1, I2, II, LED(2, 3), n1, n2, n3
      integer :: NERR, NN1, NN2
      integer :: IERROR

      ! namo - for adcirc
      !nndel = nodele

      !.....Compute maximum number of edges

      MNED = 3*MNE

      !.....Allocate the edge data arrays

      call ALLOC_EDGES1()

      !.....Generate the edge connectivity

      do J = 1, MNE
         EDFLG(1, J) = 0
         EDFLG(2, J) = 0
         EDFLG(3, J) = 0
         NELED(1, J) = 0
         NELED(2, J) = 0
         NELED(3, J) = 0
      end do

      NEDNO(:, :) = 0
      NEDEL(:, :) = 0

      NEDGES = 0

      if (MYPROC == 0) then
         print *, 'CREATING EDGE PAIRS...'
      end if

      do IEL = 1, NE
         N1 = NM(IEL, 1)
         N2 = NM(IEL, 2)
         N3 = NM(IEL, 3)
         LED(1, 1) = N2
         LED(2, 1) = N3
         LED(1, 2) = N3
         LED(2, 2) = N1
         LED(1, 3) = N1
         LED(2, 3) = N2

         do IED = 1, 3
            if (EDFLG(IED, IEL) == 1) cycle

            I1 = LED(1, IED)
            I2 = LED(2, IED)

            NEDGES = NEDGES + 1
            ED_ID = NEDGES
            NELED(IED, IEL) = ED_ID
            NEDNO(1, ED_ID) = I1
            NEDNO(2, ED_ID) = I2
            NEDEL(1, ED_ID) = IEL
            EDFLG(IED, IEL) = 1

            do JJEL = 1, nneighele(I1)
               JEL = neitabele(I1, JJEL)
               if (JEL == IEL) cycle
               do JED = 1, 3
                  J1 = NM(JEL, mod(JED + 0, 3) + 1)
                  J2 = NM(JEL, mod(JED + 1, 3) + 1)
                  if (((J1 == I1) .and. (J2 == I2)) .or. &
                      ((J1 == I2) .and. (J2 == I1))) then

                     if (EDFLG(JED, JEL) == 1) then
                        print *, 'POSSIBLE DUPLICATE ELEMENT'
                        print *, 'MYPROC=', MYPROC
                        print *, 'EL1=', JEL, ' EL2=', IEL, ', J1=', J1, ', J2=', J2
                        print *, '  (CREATE_EDGE_DATA.F)'
                        print *, 'EXECUTION WILL BE TERMINATED'
                        print *, '! CHECK THE GRID CAREFULLY !'
                        print *, '--------------------------------------'
                     else

                        NELED(JED, JEL) = ED_ID
                        NEDEL(2, ED_ID) = JEL
                        EDFLG(JED, JEL) = 1
                        exit
                     end if

                  end if
               end do
            end do
         end do
      end do

      deallocate (EDFLG)

      if (MYPROC == 0) then
         print *, 'DONE'
         print *, ''
      end if

      !.....An index to keep track of the edges

      do I = 1, NEDGES
         NCOUNT(I) = -1
      end do

      !.....Zero out internal edge counter and array

      NIEDS = 0
      NIEDN = 0

      !.....Zero out land (no-normal flow) edge counter and array

      NLEDS = 0
      NLEDN = 0

      !.....Zero out elevation specified open edge counter and array

      NEEDS = 0
      NEEDN = 0

      !.....Zero out flow specified open edge counter and array

      NFEDS = 0
      NFEDN = 0

      !.....Zero out the radiation edge counter and array

      NREDS = 0
      NREDN = 0

      !.....Zero out internal and external barrier counters and arrays

      NIBEDS = 0
      NEBEDS = 0

      NIBSEG = 0
      NEBSEG = 0

      NIBEDN = 0
      NEBEDN = 0
      NIBSEGN = 0
      NEBSEGN = 0

      !.....Find node pairs that are not edges of elements (eg. an internal
      !.....barrier against a land boundary)

      NOT_AN_EDGE = 0
      WEIR_BUDDY_NODE = 0
      do II = 1, NVEL
         if ((LBCODEI(II) == 4) .or. (LBCODEI(II) == 24) .or. &
             (LBCODEI(II) == 5) .or. (LBCODEI(II) == 25)) then
            J1 = NBV(II) ! GLOBAL NODE NUMBER ON BACK SIDE OF BARRIER
            J2 = IBCONN(II) ! GLOBAL NODE NUMBER ON FRONT SIDE OF BARRIER
            do K = 1, NBOU
               if ((IBTYPE_ORIG(K) == 4) .or. (IBTYPE_ORIG(K) == 24)) then
                  if (WEIR_BUDDY_NODE(J1, 1) == 0) then
                     WEIR_BUDDY_NODE(J1, 1) = J2
                  else
                     WEIR_BUDDY_NODE(J1, 2) = J2
                  end if
               end if
               if ((IBTYPE_ORIG(K) == 0) .or. (IBTYPE_ORIG(K) == 3) .or. &
                   (IBTYPE_ORIG(K) == 2) .or. (IBTYPE_ORIG(K) == 12) .or. &
                   (IBTYPE_ORIG(K) == 13) .or. (IBTYPE_ORIG(K) == 20) .or. &
                   (IBTYPE_ORIG(K) == 22) .or. (IBTYPE_ORIG(K) == 23)) then
                  do IED = 1, NVELL(K) - 1
                     N1 = NBVV(K, IED)
                     N2 = NBVV(K, IED + 1)
                     if ((N1 == J1) .or. (N1 == J2)) then
                        if ((N2 == J1) .or. (N2 == J2)) then
                           NOT_AN_EDGE(N1) = 1
                           NOT_AN_EDGE(N2) = 1
                        end if
                     end if
                  end do
               elseif ((IBTYPE_ORIG(K) == 1) .or. (IBTYPE_ORIG(K) == 11) .or. &
                       (IBTYPE_ORIG(K) == 21)) then
                  do IED = 1, NVELL(K) - 1
                     N1 = NBVV(K, IED)
                     N2 = NBVV(K, IED + 1)
                     if ((N1 == J1) .or. (N1 == J2)) then
                        if ((N2 == J1) .or. (N2 == J2)) then
                           NOT_AN_EDGE(N1) = 1
                           NOT_AN_EDGE(N2) = 1
                        end if
                     end if
                  end do
               end if
            end do
         end if
      end do

      !.....Find the interior edges

      do I = 1, NEDGES
         IEL1 = NEDEL(1, I)
         IEL2 = NEDEL(2, I)
         if ((IEL1 /= 0) .and. (IEL2 /= 0)) then
            NIEDS = NIEDS + 1
            NIEDN(NIEDS) = I
            NCOUNT(I) = 0
         end if
      end do

      !.....Find elevation specified boundary edges

      do K = 1, NOPE
         do IED = 1, NVDLL(K) - 1
            N1 = NBDV(K, IED)
            N2 = NBDV(K, IED + 1)
            IERROR = 0
            do JED = 1, NEDGES
               J1 = NEDNO(1, JED)
               J2 = NEDNO(2, JED)
               if ((J1 == N1) .or. (J1 == N2)) then
                  if ((J2 == N1) .or. (J2 == N2)) then
                     NEEDS = NEEDS + 1
                     NEEDN(NEEDS) = JED
                     NCOUNT(JED) = 4
                     IERROR = 1
                  end if
               end if
            end do
            !sb-PDG1
#ifdef CMPI
            if (IERROR == 0) then
               write (16, *) &
                  'ERROR IN PROCESSING OPEN OCEAN BOUNDARY CONDITIONS'
            end if
#else
            if (IERROR == 0) then
               stop 'ERROR IN PROCESSING OPEN OCEAN BOUNDARY CONDITIONS'
            end if
#endif
            !--
         end do
      end do

      !.....Find flux specified boundary edges

      ONE_OR_TWO = 1
      do K = 1, NBOU
         !sb-
         do IED = 1, NVELL(K) - 1
            !--
            N1 = NBVV(K, IED)
            N2 = NBVV(K, IED + 1)

            IERROR = 0
            do JED = 1, NEDGES
               J1 = NEDNO(1, JED)
               J2 = NEDNO(2, JED)
               if ((NOT_AN_EDGE(N1) == 1) .and. (NOT_AN_EDGE(N2) == 1)) then
                  !              PRINT*,'NODES ',N1,' AND ',N2,' MAKE UP A BOUNDARY',
                  !     &                  'SEGMENT THAT IS NOT AN EDGE TO AN ELEMENT; ',
                  !sb-
                  !     &                  'THIS EDGE IS SKIPPED'
                  cycle
                  !--
               end if
               if ((N1 == J1) .or. (N1 == J2)) then
                  if ((N2 == J1) .or. (N2 == J2)) then

                     IERROR = 1
                     NCOUNT(JED) = 1

                     !.....Determine the different boundary types

                     if ((IBTYPE_ORIG(K) == 0) .or. (IBTYPE_ORIG(K) == 10) .or. &
                         (IBTYPE_ORIG(K) == 20)) then
                        NLEDS = NLEDS + 1
                        NLEDN(NLEDS) = JED
                     end if

                     if ((IBTYPE_ORIG(K) == 1) .or. (IBTYPE_ORIG(K) == 11) .or. &
                         (IBTYPE_ORIG(K) == 21)) then
                        NLEDS = NLEDS + 1
                        NLEDN(NLEDS) = JED
                     end if

                     if ((IBTYPE_ORIG(K) == 2) .or. (IBTYPE_ORIG(K) == 12) .or. &
                         (IBTYPE_ORIG(K) == 22)) then
                        NFEDS = NFEDS + 1
                        NFEDN(NFEDS) = JED
                     end if

                     if ((IBTYPE_ORIG(K) == 3) .or. (IBTYPE_ORIG(K) == 13) .or. &
                         (IBTYPE_ORIG(K) == 23)) then
                        NEBSEG = NEBSEG + 1
                        NEBEDS = NEBEDS + 1
                        NEBEDN(NEBEDS) = JED
                        NEBSEGN(NEBSEG) = JED
                     end if

                     if ((IBTYPE_ORIG(K) == 4) .or. (IBTYPE_ORIG(K) == 14) .or. &
                         (IBTYPE_ORIG(K) == 24)) then
                        NIBSEG = NIBSEG + 1
                        NIBEDS = NIBEDS + 1
                        NIBEDN(NIBEDS) = JED
                        NIBSEGN(1, NIBSEG) = JED

                        !.....Find the edge on the opposite side of the barrier

                        NN1 = BACKNODES(1, NIBSEG)
                        NN2 = BACKNODES(2, NIBSEG)
                        !                  if (myproc.eq.24) then
                        !                     write(200+myproc,*) jed,nn1,nn2
                        !                  endif
                        do JJED = 1, NEDGES
                           JJ1 = NEDNO(1, JJED)
                           JJ2 = NEDNO(2, JJED)
                           if ((NN1 == JJ1) .or. (NN1 == JJ2)) then
                              if ((NN2 == JJ1) .or. (NN2 == JJ2)) then
                                 NIBEDS = NIBEDS + 1
                                 NIBEDN(NIBEDS) = JJED
                                 NIBSEGN(2, NIBSEG) = JJED
                                 NCOUNT(JJED) = 1
                                 ONE_OR_TWO(N1) = 2
                                 ONE_OR_TWO(N2) = 2
                              end if
                           end if
                        end do
                        !                  if (nibsegn(2,nibseg).eq.0) then
                        !                     write(200+myproc,*) 'error in create_edge_data'
                        !                     write(200+myproc,*) myproc,nibseg,jed,nn1,nn2
                        !                  endif
                     end if

                     if ((IBTYPE_ORIG(K) == 30)) then
                        NREDS = NREDS + 1
                        NREDN(NREDS) = JED
                     end if

                  end if
               end if
               !sb-
            end do
            !--
            !sb-PDG1
#ifdef CMPI
            if (IERROR == 0) then
               write (16, *) 'NODE PAIR (', N1, ',', N2, ') IS NOT AN EDGE.'
               write (16, *) 'ERROR IN PROCESSING LAND SEGMENT'
               write (16, *) ''
            end if
#else
            if (IERROR == 0) then
               write (*, *) 'NODE PAIR (', N1, ',', N2, ') IS NOT AN EDGE.'
               write (*, *) ''
               write (*, *) 'ERROR IN PROCESSING LAND SEGMENT'
               write (*, *) ''
               !             STOP 'ERROR IN PROCESSING LAND SEGMENT'
            end if
#endif
            !--
         end do
      end do

      !.....Check the order of the nodes assigned to an edge - important in
      !.....the calculation of the unit normal

      do I = 1, NEDGES
         N1 = NEDNO(1, I)
         N2 = NEDNO(2, I)
         IEL = NEDEL(1, I)
         if ((N1 == NM(IEL, 2)) .and. (N2 == NM(IEL, 1))) then
            write (6, *) 'THE ORDER OF NODES ASSIGNED IS WRONG FOR EDGE', I
            write (16, *) 'THE ORDER OF NODES ASSIGNED IS WRONG FOR EDGE', I
            stop
         end if
         if ((N1 == NM(IEL, 3)) .and. (N2 == NM(IEL, 2))) then
            write (6, *) 'THE ORDER OF NODES ASSIGNED IS WRONG FOR EDGE', I
            write (16, *) 'THE ORDER OF NODES ASSIGNED IS WRONG FOR EDGE', I
            stop
         end if
         if ((N1 == NM(IEL, 1)) .and. (N2 == NM(IEL, 3))) then
            write (6, *) 'THE ORDER OF NODES ASSIGNED IS WRONG FOR EDGE', I
            write (16, *) 'THE ORDER OF NODES ASSIGNED IS WRONG FOR EDGE', I
            stop
         end if
      end do

      !.....Check for missing edges

      !sb-PDG1 modified
      NERR = NEDGES - (NIEDS + NLEDS + NEEDS + NFEDS + NIBEDS + NEBEDS + &
                       NREDS)

      if (MYPROC == 0) then
         write (6, *) '  '
         write (6, *) 'TOTAL NO. OF EDGES = ', NEDGES
         write (6, *) '  '
         write (6, *) 'NO. OF INTERNAL (NON-BOUNDARY) EDGES = ', NIEDS
         write (6, *) 'NO. OF NO-NORMAL FLOW EDGES = ', NLEDS
         write (6, *) 'NO. OF NON-ZERO NORMAL FLOW EDGES = ', NFEDS
         write (6, *) 'NO. OF ELEVATION SPECIFIED EDGES = ', NEEDS
         write (6, *) 'NO. OF EXTERNAL BARRIER EDGES = ', NEBEDS
         write (6, *) 'NO. OF INTERNAL BARRIER EDGES = ', NIBEDS
         write (6, *) 'NO. OF RADIATION EDGES = ', NREDS
         write (6, *) &
            '-----------------------------------------------------'
         write (6, *) 'NO. OF MISSING EDGES = ', NERR
         write (6, *) ''
      end if
      write (16, *) '  '
      write (16, *) 'TOTAL NO. OF EDGES = ', NEDGES
      write (16, *) '  '
      write (16, *) 'NO. OF INTERNAL (NON-BOUNDARY) EDGES = ', NIEDS
      write (16, *) 'NO. OF NO-NORMAL FLOW EDGES = ', NLEDS
      write (16, *) 'NO. OF NON-ZERO NORMAL FLOW EDGES = ', NFEDS
      write (16, *) 'NO. OF ELEVATION SPECIFIED EDGES = ', NEEDS
      write (16, *) 'NO. OF EXTERNAL BARRIER EDGES = ', NEBEDS
      write (16, *) 'NO. OF INTERNAL BARRIER EDGES = ', NIBEDS
      write (16, *) 'NO. OF RADIATION EDGES = ', NREDS
      write (16, *) &
         '-----------------------------------------------------'
      write (16, *) 'NO. OF MISSING EDGES = ', NERR
      write (16, *) ''

      do I = 1, NEDGES
         if (NCOUNT(I) < 0) then
            N1 = NEDNO(1, I)
            N2 = NEDNO(2, I)
            !sb-PDG1
#ifdef CMPI
            !          WRITE(6,*)' '
            !          WRITE(6,*)'EDGE ',I,' IS MADE UP OF NODES ',N1,' AND ',N2
            !          WRITE(6,*)'EDGE ',I, ' IS NEITHER AN INTERNAL NOR A BOUNDARY',
            !     &       'MAKE SURE IF THIS IS DUE TO THE DOMAIN DECOMPOSITION'
#else
            write (16, *) ' '
            write (16, *) 'EDGE', I, ',MADE UP OF NODES', N1, 'AND', N2, ', IS NOT'
            write (16, *) 'AN INTERNAL(NON-BOUNDARY) EDGE OR A BOUNDARY EDGE'
            write (16, *) 'ASSUMING EDGE', I, 'IS A NO-NORMAL FLOW EDGE !!!'
            !          STOP
#endif
            !--
            NLEDS = NLEDS + 1
            NLEDN(NLEDS) = I
         end if
      end do

      !.....Add internal barrier edges to land edge table for wet-dry
      !.....post-processing

      do I = 1, NIBEDS
         NLEDN(NLEDS + I) = NIBEDN(I)
      end do

      !.....Construct global edge to local edge (1,2, or 3) table

      NEDSD(:, :) = 0
      do I = 1, MNED
         do K = 1, 2
            if (NEDEL(K, I) /= 0) then
               N1 = NELED(1, NEDEL(K, I))
               N2 = NELED(2, NEDEL(K, I))
               N3 = NELED(3, NEDEL(K, I))
               if (N1 == I) NEDSD(K, I) = 1
               if (N2 == I) NEDSD(K, I) = 2
               if (N3 == I) NEDSD(K, I) = 3
            end if
         end do
      end do

      return
   end subroutine CREATE_EDGE_DATA

   !> Originally written by Ethan Kubatko (02-05-2010) for DG-SWEM.
   !> Area quadrature on the master triangle with vertices (-1,-1), (1,-1),
   !> (-1,1). Linear DG needs a rule exact for degree 2p = 2, so only the
   !> 3-point degree-2 rule (Stroud 1971) is kept; the higher-order, edge and
   !> square rules of the DG-SWEM version were removed.
   !> @param[in]  D      polynomial degree the rule must integrate (must be 2)
   !> @param[in]  REGION master element (must be 'TRIANGLE')
   !> @param[out] PTS    quadrature points (master coordinates)
   !> @param[out] WTS    quadrature weights
   !> @param[out] N      number of points (3)
   !> @param[in]  SZ2    first dimension of PTS and size of WTS (>= 3)
   !> @param[in]  SZ3    second dimension of PTS (2)
   subroutine QUADRATURE(D, REGION, PTS, WTS, N, SZ2, SZ3)
      implicit none
      integer, intent(in) :: D, SZ2, SZ3
      character(LEN=8), intent(in) :: REGION
      integer, intent(out) :: N
      real(SZ), intent(inout) :: PTS(SZ2, SZ3)
      real(SZ), intent(inout) :: WTS(SZ2)

      real(SZ), parameter :: AREA = 2.d0
      real(SZ) :: V1(2), V2(2), V3(2)
      real(SZ) :: A, B, C, W

      if (REGION /= 'TRIANGLE' .or. D /= 2 .or. SZ2 < 3 .or. SZ3 < 2) then
         print *, 'ERROR: QUADRATURE supports only the degree-2 triangle rule'
         stop
      end if

      !.....Barycentric point (A, A, 1-2A) with multiplicity 3 and weight W
      A = 0.166666666666666d0
      W = 0.333333333333333d0

      !.....Vertices of the master triangular element
      V1 = [-1.d0, -1.d0]
      V2 = [1.d0, -1.d0]
      V3 = [-1.d0, 1.d0]

      !.....Transform the point and its rotations to master coordinates
      B = A
      C = 1.d0 - (A + B)
      PTS(1, 1) = V1(1)*A + V2(1)*B + V3(1)*C
      PTS(1, 2) = V1(2)*A + V2(2)*B + V3(2)*C
      WTS(1) = AREA*W
      PTS(2, 1) = V1(1)*B + V2(1)*C + V3(1)*A
      PTS(2, 2) = V1(2)*B + V2(2)*C + V3(2)*A
      WTS(2) = AREA*W
      PTS(3, 1) = V1(1)*C + V2(1)*A + V3(1)*B
      PTS(3, 2) = V1(2)*C + V2(2)*A + V3(2)*B
      WTS(3) = AREA*W
      N = 3
   end subroutine QUADRATURE

   !> Gauss-Lobatto-Legendre points and weights on [-1, 1], used for the edge
   !> integrals. The interior points are the eigenvalues of the
   !> Lobatto-modified Jacobi matrix (Golub-Welsch, found by QR iteration);
   !> the weights come from the Legendre recurrence. Based on
   !> quad_rules_general by Dylan Wood (03-10-2017), reduced to the Lobatto
   !> case with Legendre weight function, the only one DG continuity uses.
   !> @param[in]  n   number of points, including both endpoints (>= 3)
   !> @param[out] pts quadrature points, ascending
   !> @param[out] wts quadrature weights
   subroutine gauss_lobatto_legendre(n, pts, wts)
      implicit none
      integer, intent(in) :: n
      real(8), dimension(n), intent(out) :: pts, wts
      real(8), dimension(n) :: aj, bj
      real(8) :: Jac(n, n), eig(n)
      real(8), dimension(0:n + 1) :: polyo
      real(8) :: eps, jrl, ajp1, bjp1, x, prl, nrl
      integer :: j, m, k, nn, nin, p

      !.....Jacobi matrix of the Legendre polynomials (order k = n - 1),
      !.....modified in its last row/column so that +-1 are eigenvalues
      k = n - 1
      nn = k - 1
      nrl = real(nn, kind=8)
      Jac(:, :) = 0.0d0
      ajp1 = 0.0d0
      bjp1 = 4.0d0*(nrl + 1.0d0)*(nrl + 1.0d0) &
             *(nrl + 1.0d0) &
             /((2.0d0*nrl + 1.0d0) &
               *(2.0d0*nrl + 2.0d0) &
               *(2.0d0*nrl + 2.0d0))
      bjp1 = sqrt(bjp1)
      Jac(k + 1, k + 1) = ajp1
      Jac(k, k + 1) = bjp1
      Jac(k + 1, k) = bjp1
      nn = k + 1

      aj(1:k) = 0.0d0
      do j = 1, k - 1
         jrl = real(j, kind=8)
         bj(j) = jrl*jrl/(4.0d0*jrl*jrl - 1.0d0)
      end do
      bj(k) = 0.0d0
      bj(1:k) = sqrt(bj(1:k))
      do j = 1, k
         Jac(j, j) = aj(j)
      end do
      do j = 2, k
         Jac(j, j - 1) = bj(j - 1)
         Jac(j - 1, j) = bj(j - 1)
      end do

      !.....Points: eigenvalues by QR iteration, snapped to 0 and +-1
      eps = epsilon(aj(1))
      call QRdecomp(Jac, nn, eps, eig)
      pts(:) = eig(:)
      do j = 1, nn
         if (abs(pts(j)) < 1.0d-12) pts(j) = 0.0d0
      end do
      if (abs(pts(1) - (-1.0d0)) < 1.0d-12) pts(1) = -1.0d0
      if (abs(pts(nn) - 1.0d0) < 1.0d-12) pts(nn) = 1.0d0

      !.....Weights
      nin = nn - 2
      nrl = real(nin, kind=8)
      do m = 1, nn
         x = pts(m)
         if (m == 1) then
            wts(m) = 2.0d0/((nrl + 1.0d0)*(nrl + 2.0d0))
         elseif (m == nn) then
            wts(m) = wts(1)
         else
            polyo(0) = 1.0d0
            polyo(1) = x
            do p = 1, nin
               prl = real(p, kind=8)
               polyo(p + 1) = ((2.0d0*prl + 1.0d0)*x*polyo(p) - prl &
                               *polyo(p - 1))/(prl + 1.0d0)
            end do
            wts(m) = 2.0d0/((nrl + 1.0d0)*(nrl + 2.d0) &
                            *polyo(nin + 1)*polyo(nin + 1))
         end if
      end do
   end subroutine gauss_lobatto_legendre

   subroutine QRdecomp(A, n, eps, eig)
      !.....QR decomposition with shifting
      implicit none
      integer, intent(in)::n
      integer :: i, k
      real(8), dimension(n, n), intent(in):: A
      real(8), dimension(n, n) :: A2, oldA2, Q, QT, R, EYE
      real(8) :: res, sig, normA
      real(8), intent(in):: eps
      real(8), dimension(n) :: vec1, vec2
      real(8), dimension(n), intent(out)::eig

      EYE(:, :) = 0.0d0
      do i = 1, n
         EYE(i, i) = 1.0d0
      end do

      oldA2(:, :) = 1.0d0
      A2(:, :) = A(:, :)

      do while (DoIterate(A2, oldA2, eps, n))
         sig = 0.0d0
         do i = 1, n
            normA = 0.0d0
            do k = 1, n
               normA = normA + A2(i, k)*A2(i, k)
            end do
            normA = sqrt(normA)
            sig = max(normA, sig)
         end do

         oldA2(:, :) = A2(:, :)
         A2(:, :) = A2(:, :) - sig*EYE(:, :)

         Q(:, :) = A2(:, :)
         do i = 1, n
            do k = 1, i - 1
               vec1 = Q(:, i)
               vec2 = Q(:, k)
               call dotprod(vec1, vec2, n, res)
               Q(:, i) = Q(:, i) - res*Q(:, k)
            end do
            call dotprod(Q(:, i), Q(:, i), n, res)
            if (abs(res) < eps) res = eps
            Q(:, i) = Q(:, i)/sqrt(res)
         end do
         QT = transpose(Q)
         R = matmul(QT, A2)
         A2 = matmul(R, Q) + sig*EYE(:, :)
      end do

      do i = 1, n
         eig(i) = A2(i, i)
      end do
   end subroutine QRdecomp

   subroutine dotprod(vec1, vec2, n, prod)
      ! Compute the dot product of two vector inputs
      implicit none
      integer, intent(in) ::n
      integer :: i
      real(8), intent(in), dimension(n)::vec1, vec2
      real(8), intent(out) ::prod
      prod = 0.0d0
      do i = 1, n
         prod = prod + vec1(i)*vec2(i)
      end do

   end subroutine dotprod

   pure function DoIterate(A1, A2, eps, n)
      ! Evaluate whether or not to iterate QR decomp.
      implicit none
      integer, intent(in) ::n
      integer :: i, j
      real(8), intent(in), dimension(n, n)::A1, A2
      real(8), intent(in) ::eps
      logical::DoIterate

      DoIterate = .false.
      do i = 1, n
         do j = 1, n
            if (abs(abs(A1(i, j)) - abs(A2(i, j))) > eps) then
               DoIterate = .true.
               exit
            end if
         end do
      end do
      return

   end function DoIterate

   !
   !     Subroutine ORTHOGONAL_BASIS
   !
   !     Written by Ethan Kubatko (11-12-2009)
   !
   !     This subroutine evaluates the orthogonal basis functions and its
   !     derivatives at a given point for a 2D triangle, a 3D
   !     triangular prism, a 2D quadrilateral or a 3D
   !     hexahedral.  The recurrence relations used in the 2D triangle
   !     are from [1].
   !
   !-----------------------------------------------------------------------
   !
   !     Input:
   !     ------
   !       ELEM:    Element type (1 for Triangle 2 for Quad)
   !       PT:      Coordinate point (of dimension 2 or 3)
   !       D:       Polynomial degree of basis
   !       DIM:     Dimension (2 or 3)
   !
   !     Output:
   !     -------
   !       BASIS:  Array of length (D+2)*(D+1)**(DIM-1)/2 containing the
   !               values of the basis functions evaluated at PT.
   !       DBASIS: Array of size (D+2)*(D+1)**(DIM-1)/2 by DIM containing
   !               the values of the gradients of the basis functions
   !               evaluated at PT.
   !
   !-----------------------------------------------------------------------
   !
   !     Reference: [1] Robert C. Kirby, "Singularity-free evaluation of
   !                    collapsed-coordinate orthogonal polynomials", ACM
   !                    Transactions on Mathematical Software, Volume 37
   !                    Issue 1, January 2010, Article No. 5, Pages 5:1--
   !                    5:16.
   !
   !                    http://doi.acm.org/10.1145/1644001.1644006
   !
   !-----------------------------------------------------------------------
   !
   !     Only the 2D triangular (Dubiner) basis is kept; the quadrilateral
   !     and 3D bases of the DG-SWEM version were removed. ELEM must be 1
   !     and DIM must be 2.
   !
   !-----------------------------------------------------------------------

   subroutine ORTHOGONAL_BASIS(ELEM, PT, D, DIM, BASIS, DBASIS)

      implicit none

      !.....Declare subroutine input and output

      integer, intent(IN)  :: D, DIM, ELEM
      real(8), intent(IN)  :: PT(DIM)
      real(8), intent(OUT) :: BASIS((D + 2)*(D + 1)**(DIM - 1)/2)
      real(8), intent(OUT) :: DBASIS((D + 2)*(D + 1)**(DIM - 1)/2, DIM)

      !.....Explicitly declare remaining variables

      integer :: P, Q, R
      real(8) :: AQ, BQ, CQ, X, Y, preal, qreal
      real(8), dimension(0:D, 0:D) :: PHI
      real(8), dimension(0:D, 0:D, 2) :: DPHI
      real(8), dimension((D + 2)*(D + 1)/2) :: PHI_2D
      real(8), dimension((D + 2)*(D + 1)/2, 2) :: DPHI_2D

      !.....Check to make sure input is correct

      if (D < 0) then
         print *, '  ****** ERROR!!! D must be a positve integer *******  '
         print *, '  Execution terminated in subroutine orthogonal_basis  '
         stop
      elseif ((DIM /= 2) .or. (ELEM /= 1)) then
         print *, '  ** ERROR!!! only 2D triangles (DIM=2, ELEM=1) **  '
         print *, '  Execution terminated in subroutine orthogonal_basis  '
         stop
      end if

      !.....Assign X and Y coordinates

      X = PT(1)
      Y = PT(2)

      !.....Case D = 0

      if (D == 0) then
         BASIS = 1.d0
         DBASIS = 0.d0
         return
      end if

      !-----------------------------------------------------------------------
      !
      !     2D Triangular basis
      !
      !-----------------------------------------------------------------------

      !.......First basis function and derivatives

      PHI(0, 0) = 1.d0
      DPHI(0, 0, 1) = 0.d0
      DPHI(0, 0, 2) = 0.d0

      !.......Second basis function and derivatives

      PHI(1, 0) = (1.d0 + 2.d0*X + Y)/2.d0
      DPHI(1, 0, 1) = 1.d0
      DPHI(1, 0, 2) = 1.d0/2.d0

      !.......Recurrence relations

      do P = 1, D - 1
         preal = real(P, 8)
         PHI(P + 1, 0) = (2.d0*Preal + 1.d0)/(Preal + 1.d0)*PHI(1, 0)*PHI(P, 0) &
                         - Preal/(Preal + 1.d0)*((1.d0 - Y)/2.d0)**2.d0*PHI(P - 1, 0)
         DPHI(P + 1, 0, 1) = (2.d0*Preal + 1.d0)/(Preal + 1.d0)*(DPHI(1, 0, 1)*PHI(P, 0) &
                                                                 + PHI(1, 0)*DPHI(P, 0, 1)) &
                             - Preal/(Preal + 1.d0)*((1.d0 - Y)/2.d0)**2.d0*DPHI(P - 1, 0, 1)
         DPHI(P + 1, 0, 2) = (2.d0*Preal + 1.d0)/(Preal + 1.d0)*(DPHI(1, 0, 2)*PHI(P, 0) &
                                                                 + PHI(1, 0)*DPHI(P, 0, 2)) &
                             - Preal/(Preal + 1.d0)*((Y - 1)/2 &
                                                     *PHI(P - 1, 0) &
                                                     + ((1.d0 - Y)/2.d0)**2.d0*DPHI(P - 1, 0, 2))
      end do
      do P = 0, D - 1
         preal = real(P, 8)
         PHI(P, 1) = PHI(P, 0)*(1.d0 + 2.d0*Preal + (3.d0 + 2.d0*Preal)*Y)/2.d0
         DPHI(P, 1, 1) = DPHI(P, 0, 1)*(1.d0 + 2.d0*Preal + (3.d0 + 2.d0*Preal)*Y)/2.d0
         DPHI(P, 1, 2) = DPHI(P, 0, 2)*(1.d0 + 2.d0*Preal + (3.d0 + 2.d0*Preal)*Y)/2.d0 &
                         + PHI(P, 0)*(3.d0 + 2.d0*Preal)/2.d0
      end do

      do Q = 1, D - 1
         qreal = real(q, 8)
         do P = 0, D - Q - 1
            preal = real(p, 8)
            AQ = (2.d0*Qreal + 2.d0 + 2.d0*Preal)*(2.d0*Qreal + 3.d0 + 2.d0*Preal)/(2.d0*Qreal + 2.d0) &
                 /(Qreal + 2.d0 + 2.d0*Preal)
            BQ = (2.d0*Preal + 1.d0)**2.d0*(2.d0*Qreal + 2.d0 + 2.d0*Preal)/ &
                 (2.d0*Qreal + 2.d0)/(2.d0*Qreal + 2.d0*Preal + 1.d0)/(Qreal + 2.d0 + 2.d0*Preal)
            CQ = (Qreal + 2.d0*Preal + 1.d0)*Qreal*(2.d0*Qreal + 3.d0 + 2.d0*Preal)/ &
                 (Qreal + 1.d0)/(Qreal + 2.d0 + 2.d0*Preal)/(2.d0*Qreal + 2.d0*Preal + 1.d0)
            PHI(P, Q + 1) = (AQ*Y + BQ)*PHI(P, Q) - CQ*PHI(P, Q - 1)
            DPHI(P, Q + 1, 1) = (AQ*Y + BQ)*DPHI(P, Q, 1) - CQ*DPHI(P, Q - 1, 1)
            DPHI(P, Q + 1, 2) = (AQ*Y + BQ)*DPHI(P, Q, 2) + AQ*PHI(P, Q) &
                                - CQ*DPHI(P, Q - 1, 2)
         end do
      end do

      !.....Re-order basis functions hierarchically

      R = 1
      do Q = 0, D
         do P = 0, Q
            PHI_2D(R) = PHI(P, Q - P)
            DPHI_2D(R, 1) = DPHI(P, Q - P, 1)
            DPHI_2D(R, 2) = DPHI(P, Q - P, 2)
            if (abs(PHI_2D(R)) < 1.0d-15) PHI_2D(R) = 0.d0
            if (abs(DPHI_2D(R, 1)) < 1.0d-15) DPHI_2D(R, 1) = 0.d0
            if (abs(DPHI_2D(R, 2)) < 1.0d-15) DPHI_2D(R, 2) = 0.d0
            R = R + 1
         end do
      end do

      BASIS = PHI_2D
      DBASIS = DPHI_2D

      return
   end subroutine ORTHOGONAL_BASIS

   !
   !     SUBROUTINE PREP_SLOPELIM()
   !
   !     This subroutine does preparatory stuff for the slope limiter
   !
   !     Written by Ethan Kubatko (07-13-2005)
   !     01-10-2011 - cem - adapted for slew of new limiters
   !     NOTE: This is a very expensive step and can be saved in a file
   !     for multiple runs; needs to be optimized still
   !
   !***********************************************************************

   subroutine PREP_SLOPELIM()

      !.....Use appropriate modules

      !namo - change neigh_elem to neightabele for now, not sure
      use mesh, only: NM, X, Y

      implicit none

      !.....Declare local variables

      integer :: GED, i, j, n1, n2, n3

      real(SZ), allocatable :: tempmat(:, :), tempInv(:, :), tempag(:, :)
      real(SZ), allocatable :: AreaV_integral(:, :, :, :), A(:, :)
      real(SZ), allocatable :: Full_M_inv(:, :), temp_p(:, :), temp_t(:, :)
      real(SZ), allocatable :: Taylor_mass(:, :, :)

      allocate (tempmat(dofh, dofh), tempInv(dofh, dofh), tempag(dofh, dofh))
      allocate (AreaV_integral(MNE, 0:ph, 0:ph, 3), A(dofh, dofh))
      allocate (Full_M_inv(dofh, dofh), temp_p(dofh, dofh))
      allocate (Taylor_mass(MNE, dofh, dofh), temp_t(dofh, dofh))

      !.....Initialize SL3

      SL3 = 0

      !.....Loop over the elements

      do J = 1, MNE

         !.....Retrieve the nodal coordinates of the given element

         N1 = NM(J, 1)
         N2 = NM(J, 2)
         N3 = NM(J, 3)

         !.....Compute the barycenter coordinates of the element and store

         XBC(J) = 1.d0/3.d0*(X(N1) + X(N2) + X(N3))
         YBC(J) = 1.d0/3.d0*(Y(N1) + Y(N2) + Y(N3))

         X1 = XBC(J)
         Y1 = YBC(J)

         !.....Loop over the edges to fnd the neighboring elements

         do I = 1, 3

            !.....Retrieve the global edge number of the element for the given edge

            GED = NELED(I, J)

            !.....Retrieve the neighboring element number and store into an array

            EL_NBORS(I, J) = NEDEL(1, GED)

            if (EL_NBORS(I, J) == J) EL_NBORS(I, J) = NEDEL(2, GED)

            !.....If the element has an edge that is on boundary go to next element
            !     sb-2007/07/27 commented out

            !     IF (EL_NBORS(I,J).EQ.0) GOTO 111

         end do

         !.....Set the 4th neighbroing element equal to the first

         EL_NBORS(4, J) = EL_NBORS(1, J)

         !.....Now loop over the three edges of the element again

         do I = 1, 3

            if (EL_NBORS(I, J) == 0 .or. EL_NBORS(I + 1, J) == 0) cycle

            !.....Compute the barycenter coordinates of two neighboring elements

            N1 = NM(EL_NBORS(I, J), 1)
            N2 = NM(EL_NBORS(I, J), 2)
            N3 = NM(EL_NBORS(I, J), 3)

            X2 = 1.d0/3.d0*(X(N1) + X(N2) + X(N3))
            Y2 = 1.d0/3.d0*(Y(N1) + Y(N2) + Y(N3))

            N1 = NM(EL_NBORS(I + 1, J), 1)
            N2 = NM(EL_NBORS(I + 1, J), 2)
            N3 = NM(EL_NBORS(I + 1, J), 3)

            X3 = 1.d0/3.d0*(X(N1) + X(N2) + X(N3))
            Y3 = 1.d0/3.d0*(Y(N1) + Y(N2) + Y(N3))

            !.....Compute the time independent planar constant

            SL3(I, J) = X1*(Y2 - Y3) + X2*(Y3 - Y1) + X3*(Y1 - Y2)

            if (SL3(I, J) <= 0 .and. SLOPEFLAG /= 0) then
               write (16, *) 'WARNING. SL3(', I, ',', J, ') =', SL3(I, J), ' <= 0.', &
                  '    ELEMENT ', J, &
                  ' WILL NOT BE CONSIDERED IN SLOPE LIMITING.'
               write (16, *)
               write (*, *) 'WARNING. SL3(', I, ',', J, ') =', SL3(I, J), ' <= 0.', &
                  '    ELEMENT ', J, &
                  ' WILL NOT BE CONSIDERED IN SLOPE LIMITING.'
               write (*, *)
               SL3(I, J) = 0.d0
            end if

         end do

      end do

   end subroutine prep_slopelim

   pure function dg_basis(A) result(B)
     !! Compute the DG expansion of a given triple containing nodal values
      implicit none
      real(sz), intent(in) :: A(:)
      real(sz) :: B(3)

      B(1) = 1.d0/3.d0*(A(1) + A(2) + A(3))
      B(2) = -1.d0/6.d0*(A(1) + A(2)) + 1.d0/3.d0*A(3)
      B(3) = -0.5d0*A(1) + 0.5d0*A(2)

   end function dg_basis

   subroutine modal_to_nodal(B, A)
      implicit none

     !! modal representation
      real(sz), intent(in) :: B(:, :)
     !! nodal representation
      real(sz), intent(inout) :: A(:, :)

      integer :: i, j

      do J = 1, MNE
         A(:, j) = 0.d0
         do i = 1, 3
            A(1, j) = A(1, j) + PHI_CORNER(i, 1, 1)*B(i, j)
            A(2, j) = A(2, j) + PHI_CORNER(i, 2, 1)*B(i, j)
            A(3, j) = A(3, j) + PHI_CORNER(i, 3, 1)*B(i, j)
         end do
      end do

   end subroutine modal_to_nodal

end module DG
