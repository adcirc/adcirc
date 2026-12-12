
module dg_integration
   use mod_sizes, only: MNE, myproc
   use NodalAttributes, only: GeoidOffset, LoadGeoidOffset
   use global, only: noff, nodecode, uu1, vv1, qtime1, uu2, vv2, dtdp, nodes_lg
   use mesh, only: NM
   use DG, only: ZE, RHS_ZE, NEDSD, NEDEL, NEEDN, QNPH_DG, QNAM_DG, &
                 NFEDN, WDFLG, COSNX, SINNX, XLEN, neled, hb, nedno, u_modal, &
                 v_modal, niedn, phi_corner, efa_dg, emo_dg, nfeds, pa, dofh, needs, edgeq, xegp, wegp, &
                 m_inv, phi_edge, phi_area, xfac, yfac, bathed, sfaced, negp, bath, srfac, ncele, nagp, &
                 bath, dbathdx, dbathdy, sfac_elem, leq, nieds, nleq, prep_DG, &
                 modal_to_nodal, ze_nodal, dg_basis, trace_node
   use dg_control, only: dg_mass_check, dg_trace_node, dg_trace_start, dg_lim_noflat_tol
   use ADC_CONSTANTS, only: G
#ifdef CMPI
   use mpi_f08, only: MPI_Send, MPI_INTEGER, MPI_Barrier, MPI_Abort, MPI_Finalize, &
                      MPI_COMM_WORLD
#endif

   implicit none

   private
   integer, parameter :: sz = 8
   real(sz) :: etratio, rampdg
   real(8) :: dg_time = 0.d0
      !! Model time (s) of the current DG step, for diagnostics
   integer :: trace_target = 0
      !! Local trace node; trace_node is set to it once dg_time >= dg_trace_start

   ! Mass-balance diagnostic, enabled with &dgControl massCheck=.true.
   ! Writes dg_mass_balance.txt (rank 0 under MPI;
   ! sums over owned elements, reduced across ranks).
   logical :: mb_on = .false.
   integer :: mb_unit
   real(8), allocatable :: mb_edge_flux(:)
      !! Integrated normal mass flux across each edge, oriented NEDEL(1,:) -> NEDEL(2,:) (m^3/s)
   logical, allocatable :: mb_is_bnd(:)
      !! True for elevation- or flux-specified boundary edges
   real(8), allocatable :: mb_ze_old(:)
      !! Element-mean elevation at the start of the step
   real(8) :: mb_vol0 = 0.d0, mb_cum_inflow = 0.d0

   public :: DG_HYDRO_TIMESTEP
contains

   subroutine DG_HYDRO_TIMESTEP(IT, timeh)
      !! Set `ETA1 := ETA2`, and
      !! compute `ETA2` at the next timestep using DG formulation

#ifdef CMPI
      use GLOBAL, only: &
         DTDP, STATIM, NFFR, NBFR, FTIMINC, QNIN1, QNIN2, &
         ESBIN1, ESBIN2, ETA2, ETA1, noff
#else
      use GLOBAL, only: DTDP, STATIM, NFFR, NBFR, FTIMINC, QNIN1, QNIN2, &
                        ESBIN1, ESBIN2, ETA2, ETA1, noff, uu1, vv1
#endif
      use mod_ramp, only: NRamp, rampsAt, t_ramps
      use mod_terminate, only: terminate, ADCIRC_EXIT_FAILURE
      use mod_sizes, only: MNE, mnp
      use DG, only: ze, rhs_ze
      use BOUNDARIES, only: NVEL, LBCODEI, NFLUXF, NOPE, NETA, NBD
      use GWCE, only: ETIME1, ETIME2, ETIMINC
#ifdef CMPI
      use MESSENGER_ELEM, only: updater_elem_mod
      use messenger, only: updateR, updatei
#endif
      use mesh, only: DP

      implicit none
      integer, intent(in) :: IT
      !! Current time step number
      real(8), intent(in) :: timeh
      !! Current time in seconds (including reference time)

      integer :: NQEDS
      integer :: I, J, K, NBDI, IRK
      real(SZ) :: time_a, timedg, qtratio
      type(t_ramps) :: ramps

      dg_time = timeh
      if (it == 1) then
         call prep_DG()
         call mass_check_init()
         ! &dgControl traceNode is a full-domain node number
         trace_target = dg_trace_node
#ifdef CMPI
         ! Only the rank on which it is resident traces it, using its local number.
         if (trace_target > 0) then
            k = trace_target
            trace_target = 0
            do i = 1, size(NODES_LG)
               if (NODES_LG(i) == k) trace_target = i
            end do
            if (trace_target > 0) write (*, '(a,i9,a,i6,a,i8)') ' TRACE global node', k, &
               ' is resident on proc', MYPROC, ' as local node', trace_target
         end if
#endif
      end if
      if (trace_target > 0 .and. dg_time >= dg_trace_start) trace_node = trace_target

      TIME_A = real(IT, 8)*DTDP + STATIM*86400.d0

      eta1 = eta2
      ze_nodal(:, :, 1) = ze_nodal(:, :, 2)

      do i = 1, mnp
         if (isnan(uu1(i)) .or. isnan(vv1(i))) then
#ifdef CMPI
            write (*, *) 'PROC ', MYPROC, ' IS ABORTING, NAN VEL at timestep ', it
            call MPI_ABORT(MPI_COMM_WORLD, MYPROC)
#else
            print *, "nan in velocity at timestep ", it
            stop
#endif
         end if
      end do

#ifdef CMPI
      !call UPDATER(UU1, VV1, DUMY2, 2)
      !call UPDATER_elem_mod(ze, ze, ze, 1, 1)
#endif
      call projectMomentum()

      if (mb_on) call mass_check_begin()

!.....Single forward Euler stage (IRK = 1), eq. (5)

      IRK = 1

      call positive_depth(it, irk)
      call nan_check(it, irk, irk, 'positive_depth')
#ifndef NDEBUG
      call check_bathy(IT, irk)
      call check_element_depth(IT, irk)
      call check_edge_depth(IT, irk)
#endif
      TIMEDG = TIME_A - DTDP

!.....Compute the ramping

      ! Forward Euler: the boundary forcing is ramped at the old time level.
      ! NRAMP = 1 has a single ramp length, so ramps%ramp is also the
      ! elevation and flux boundary ramp; flux settling (NRAMP > 1) is not
      ! implemented for DG.
      if (NRamp > 1) then
         call terminate(exit_code=ADCIRC_EXIT_FAILURE, &
                        message="NRAMP > 1 is not supported with DG continuity (IM ending in 4)")
      end if
      ramps = rampsAt(IT - 1, real(IT - 1, 8)*DTDP + STATIM*86400.d0, &
                      real(IT - 1, 8)*DTDP + STATIM*86400.d0)
      RAMPDG = ramps%ramp

!.......For non-periodic flux bcs (fort.20)
      ! Copy this from timestep.F
      if (NFLUXF == 1) then
         if ((NFFR == 0) .or. (NFFR == -1)) then
            QTRATIO = (TIMEDG - QTIME1)/FTIMINC
            NQEDS = 0
            do I = 1, NVEL
               if ((LBCODEI(I) == 2) .or. (LBCODEI(I) == 12) .or. (LBCODEI(I) == 22)) then
                  NQEDS = NQEDS + 1
                  if (NQEDS <= NFEDS) then
                     QNAM_DG(1, NQEDS, 1) = RAMPDG*(QNIN1(I) + QTRATIO*(QNIN2(I) - QNIN1(I)))
                     QNPH_DG(1, NQEDS, 1) = 0.d0
                     QNAM_DG(1, NQEDS, 2) = RAMPDG*(QNIN1(I + 1) + QTRATIO*(QNIN2(I + 1) - QNIN1(I + 1)))
                     QNPH_DG(1, NQEDS, 2) = 0.d0
                  end if
               end if
            end do
         end if

      end if ! NFLUXF

!........For non-periodic elevation BCs (fort.19). Will be used in ocean_edge_hydro

      if ((NBFR == 0) .and. (NOPE > 0)) then
         if (TIME_A > ETIME2) then
            ETIME1 = ETIME2
            ETIME2 = ETIME1 + ETIMINC
            do J = 1, NETA
               ESBIN1(J) = ESBIN2(J)
               read (19, *) ESBIN2(J)
            end do
         end if
         ETRATIO = (TIMEDG - ETIME1)/ETIMINC
         do I = 1, NETA
            NBDI = NBD(I)
            ETA2(NBDI) = RAMPDG*(ESBIN1(I) + ETRATIO*(ESBIN2(I) - ESBIN1(I)))
         end do
      end if
      if (LoadGeoidOffset) then
         do I = 1, NETA
            ETA2(NBD(I)) = ETA2(NBD(I)) + GeoidOffset(NBD(I))
         end do
      end if

      if (NFEDS > 0) call FLOW_EDGE_HYDRO(irk, timedg)

      if (NEEDS > 0) call OCEAN_EDGE_HYDRO(IRK, timedg, rampdg)

      call INTERNAL_EDGE_HYDRO(IRK)

      call RHS_DG_HYDRO(IRK)

!.......Forward Euler update, eq. (5): stage 2 holds zeta^{n+1}

      do J = 1, MNE
         do K = 1, DOFH
            ZE(K, J, 2) = ZE(K, J, 1) + DTDP*RHS_ZE(K, J, 1)
         end do
      end do

#ifdef CMPI
      call updater_elem_mod(ZE, ZE, ZE, IRK + 1, 1)
#endif
      call nan_check(it, irk, irk + 1, 'flux update')

      call slopelimiter(IRK)
      call nan_check(it, irk, irk + 1, 'slope limiter')

#ifdef CMPI
      call updater_elem_mod(ZE, ZE, ZE, IRK + 1, 1)
#endif

!.....Copy the new state zeta^{n+1} from stage 2 to stage 1
      do J = 1, MNE
         do K = 1, DOFH
            ZE(K, J, 1) = ZE(K, J, 2)
         end do
      end do
      call jump_EDGE_HYDRO(1)

      if (mb_on) call mass_check_end(IT, real(IT, 8)*DTDP)

!.....Zero out the stage arrays
      do J = 1, MNE
         do K = 1, DOFH
            ZE(K, J, 2) = 0.d0
            RHS_ZE(K, J, 1) = 0.d0
         end do
      end do

      call write_results()

#ifdef CMPI
      call UPDATER(ETA2, uu1, vv1, 3)
#endif

      call modal_to_nodal(ze(:, :, 1), ze_nodal(:, :, 2))
      call computeOceanPressure(timeh)

      call momentum_area()
      if (trace_node > 0) then
         do j = 1, MNE
            do k = 1, 3
               if (NM(j, k) /= trace_node) cycle
               write (*, '(a,i8,i7,i2,a,es11.3,a,3es11.3)') ' TRACE dg it,el,noff', it, j, noff(j), &
                  '  H(node)', ze_nodal(k, j, 2) + DP(trace_node), '  H(vertices)', &
                  (ze_nodal(i, j, 2) + DP(NM(j, i)), i=1, 3)
            end do
         end do
      end if

   end subroutine DG_HYDRO_TIMESTEP

   subroutine nan_check(it, irk, stage, where)
      !! Abort with the state of the first element whose elevation modes in
      !! ZE(:,:,stage) are NaN, naming the step that produced them.
      use mesh, only: DP
      implicit none
      integer, intent(in) :: it, irk, stage
      character(*), intent(in) :: where
      integer :: j, k, n
      do j = 1, MNE
         if (.not. any(isnan(ZE(1:DOFH, j, stage)))) cycle
         write (*, '(a,i8,a,i2,3a,i8)') ' ERROR: NaN elevation at step', it, ' stage', irk, &
            ' after ', where, ', element', j
         write (*, '(a,i2,a,3es13.5)') '  wdflg', wdflg(j), '  ZE(:,stage)', ZE(1:3, j, stage)
         write (*, '(a,3es13.5)') '  ZE(:,irk) at stage start', ZE(1:3, j, irk)
         do k = 1, 3
            n = NM(j, k)
            write (*, '(a,i8,a,es12.4,a,2es12.4,a,es12.4)') '  node', n, '  dp', DP(n), &
               '  u,v', uu1(n), vv1(n), '  ze_nodal(old)', ze_nodal(k, j, 1)
         end do
#ifdef CMPI
         call MPI_ABORT(MPI_COMM_WORLD, MYPROC)
#else
         stop
#endif
      end do
   end subroutine nan_check

   subroutine momentum_area()
      !! Set TotalArea and MJU (used to normalize the lumped CG momentum load
      !! vector) from the elements Mom_Eqs_New_NC actually assembles (NCELE = NOFF).
      !! This is what totalAreaCalc/wetdry.F do for the GWCE path; with DG_CONT,
      !! wetdry.F is bypassed, so this runs every step.
      use mesh, only: TotalArea, MJU, areas, NE
      use mod_sizes, only: mnp
#ifdef CMPI
      use messenger, only: updateR
      use global, only: dumy1, dumy2
#endif
      implicit none
      real(8), allocatable, save :: wet_area(:)
      integer, allocatable, save :: n_wet(:)
      integer :: ie, k, n

      if (.not. allocated(wet_area)) allocate (wet_area(mnp), n_wet(mnp))
      wet_area = 0.d0
      n_wet = 0
      do ie = 1, NE
         do k = 1, 3
            n = NM(ie, k)
            if (noff(ie) == 1) then
               wet_area(n) = wet_area(n) + 0.5d0*areas(ie)
               n_wet(n) = n_wet(n) + 1
            end if
         end do
      end do

      TotalArea(1:mnp) = wet_area
      MJU(1:mnp) = max(n_wet, 1)
#ifdef CMPI
      call updateR(TotalArea, dumy1, dumy2, 1)
#endif
   end subroutine momentum_area

   subroutine FLOW_EDGE_HYDRO(irk, timedg)

      use mod_sizes, only: mnffr
      use mesh, only: areas
      use global, only: nffr, fper, famig, fface, fff

      implicit none

      integer, intent(in) :: irk
      real(sz), intent(in) :: timedg

      integer :: L, LED, GED, i, k, jj, el_in, ncyc
      real(sz) :: q_n_ext, q_t_ext, argj, rff, qnam_gp, qnph_gp, arg
      real(SZ) :: TX, TY
      real(SZ) :: W_IN
      real(sz) :: ze_in, ze_ex, qx_in, qx_ex, qy_in, qy_ex, &
                  hb_in, hb_ex, sfac_in, sfac_ex, nx, ny
      real(sz) :: f_hat

      do L = 1, NFEDS

!.....Retrieve the global and local edge number

         GED = NFEDN(L)
         LED = NEDSD(1, GED)

!.....Retrieve the element to which the edge belongs

         EL_IN = NEDEL(1, GED)

!.....If the element is dry then skip the edge calculation

         if (WDFLG(EL_IN) == 0) cycle

!.....Retrieve the components of the normal vector to the edge

         NX = COSNX(GED)
         NY = SINNX(GED)

!.....Set the components for the tangential vector to the edge

         TX = -NY
         TY = NX

!.....Compute ZE, QX, QY, and HB at each edge Gauss quadrature point

         do I = 1, 3

            ZE_IN = 0.d0
            QX_IN = 0.d0
            QY_IN = 0.d0

            ZE_EX = 0.d0
            QX_EX = 0.d0
            QY_EX = 0.d0

            HB_IN = 0.d0
            SFAC_IN = SFACED(I, LED, EL_IN, pa)

!.....Compute the specified flow boundaries for the exterior state

            Q_N_EXT = 0.d0
            do JJ = 1, MNFFR
               if (NFFR == 0) then
                  ARGJ = 0.d0
                  RFF = RAMPDG
               elseif (abs(FPER(JJ)) <= 1d-15) then
                  NCYC = 0
                  ARGJ = FAMIG(JJ)*(TIMEDG - real(NCYC, 8)*FPER(JJ)) + FFACE(JJ)
                  RFF = FFF(JJ)*RAMPDG
               else
                  NCYC = int(TIMEDG/FPER(JJ))
                  ARGJ = FAMIG(JJ)*(TIMEDG - real(NCYC, 8)*FPER(JJ)) + FFACE(JJ)
                  RFF = FFF(JJ)*RAMPDG
               end if

               QNAM_GP = 0.5d0*(QNAM_DG(JJ, L, 1) + QNAM_DG(JJ, L, 2)) + &
                         0.5d0*(QNAM_DG(JJ, L, 2) - QNAM_DG(JJ, L, 1))*XEGP(I, PA)
               QNPH_GP = 0.5d0*(QNPH_DG(JJ, L, 1) + QNPH_DG(JJ, L, 2)) + &
                         0.5d0*(QNPH_DG(JJ, L, 2) - QNPH_DG(JJ, L, 1))*XEGP(I, PA)

               ARG = ARGJ - QNPH_GP

               Q_N_EXT = Q_N_EXT + QNAM_GP*RFF*cos(ARG)
               Q_T_EXT = 0.d0

               QX_EX = -(TY*Q_N_EXT - NY*Q_T_EXT)/(NX*TY - NY*TX)
               QY_EX = -(-TX*Q_N_EXT + NX*Q_T_EXT)/(NX*TY - NY*TX)

            end do

!.....Compute the solution at the interior state

            do K = 1, 3
               ZE_IN = ZE_IN + ZE(K, EL_IN, IRK)*PHI_EDGE(K, I, LED, pa)
               HB_IN = HB_IN + HB(K, EL_IN, 1)*PHI_EDGE(K, I, LED, pa)
            end do

            qy_ex = qy_ex/(hb_in + ze_in)
            qx_ex = qx_ex/(hb_in + ze_in)

!.....Set the exterior bed and surface elevation equal to the interior

            ZE_EX = ZE_IN
            HB_EX = HB_IN
            SFAC_EX = SFAC_IN

            f_hat = numerical_flux(ZE_IN, ZE_EX, HB_IN, HB_EX, qx_ex, qy_ex, &
                                   qx_ex, qy_ex, NX, NY, SFAC_IN, SFAC_EX)
            if (mb_on) mb_edge_flux(GED) = mb_edge_flux(GED) + 0.5d0*XLEN(GED)*WEGP(I, pa)*F_HAT

!.....Compute the edge integral

            do K = 1, 3

               W_IN = 2.d0*M_INV(K, pa)/AREAS(EL_IN)*XLEN(GED)* &
                      PHI_EDGE(K, I, LED, pa)*WEGP(I, pa)

               RHS_ZE(K, EL_IN, IRK) = RHS_ZE(K, EL_IN, IRK) - W_IN*F_HAT

            end do

         end do

      end do

   end subroutine FLOW_EDGE_HYDRO
!
   subroutine jump_EDGE_HYDRO(IRK)

!.....Use appropriate modules

      use mesh, only: NM
      use DG, only: ze, wdflg, jumpX, jumpY, wegp
      implicit none

      integer, intent(in) :: IRK
      !! Current RK stage

      real(sz) :: ze_ex, ze_in
      real(sz) :: nx, ny
      integer :: el_in, el_ex
      integer :: n1, n2
      integer :: L, LED_IN, LED_EX, GED, GP_IN, GP_EX, k, i
      !REAL(SZ), PARAMETER :: ZERO = 1.D-12
      real(sz) :: phi1(3), phi2(3)
      real(sz) :: phi1_edge, phi2_edge, jump1x, jump1y, jump2x, jump2y, jump
      integer :: n1_loc, n2_loc, nm1, nm2, nm3

      jumpX = 0.d0
      jumpY = 0.d0
      do L = 1, NIEDS

!.......Retrieve the global and local edge number

         GED = NIEDN(L)
         LED_IN = NEDSD(1, GED)
         LED_EX = NEDSD(2, GED)

!.......Retrieve the elements which share the edge

         EL_IN = NEDEL(1, GED)
         EL_EX = NEDEL(2, GED)

!.......Momentum is assembled over wet elements only (NCELE = NOFF, TotalArea =
!.......wet area), so the consistent eq. (4) jump term uses only edges interior
!.......to the wet region: skip edges with a dry element on either side
         if ((wdflg(el_in) == 0) .or. (wdflg(el_ex) == 0)) cycle

!.....Retrieve the components of the normal vector to the edge

         NX = COSNX(GED)
         NY = SINNX(GED)

         N1 = NEDNO(1, GED)
         N2 = NEDNO(2, GED)

         nm1 = nm(el_in, 1)
         nm2 = nm(el_in, 2)
         nm3 = nm(el_in, 3)

         ! find which nodes (1,2,3) are connected to the edge
         n1_loc = findloc([nm1, nm2, nm3], n1, dim=1)
         n2_loc = findloc([nm1, nm2, nm3], n2, dim=1)

         ! construct the CG basis functions for the edge
         phi1 = 0.d0
         phi2 = 0.d0
         phi1(n1_loc) = 1.d0
         phi2(n2_loc) = 1.d0
         ! convert to DG modal representation
         phi1 = dg_basis(phi1)
         phi2 = dg_basis(phi2)

!.....Compute ZE, QX, QY, and HB at each edge Gauss quadrature point

         jump1x = 0.d0
         jump2x = 0.d0
         jump1y = 0.d0
         jump2y = 0.d0

         quad: do I = 1, 3

            GP_IN = I
            GP_EX = NEGP(pa) - I + 1

            ZE_IN = 0d0
            ZE_EX = 0d0

            phi1_edge = 0.d0
            phi2_edge = 0.d0

            do K = 1, 3
               phi1_edge = phi1_edge + phi1(K)*phi_edge(K, gp_in, led_in, pa)
               phi2_edge = phi2_edge + phi2(K)*phi_edge(K, gp_in, led_in, pa)
               ZE_IN = ZE_IN + ZE(K, EL_IN, IRK)*PHI_EDGE(K, GP_IN, LED_IN, pa)
               ZE_EX = ZE_EX + ZE(K, EL_EX, IRK)*PHI_EDGE(K, GP_EX, LED_EX, pa)
            end do

            jump = ze_in - ze_ex

            jump1x = jump1x + phi1_edge*NX*jump*wegp(I, 1)
            jump2x = jump2x + phi2_edge*NX*jump*wegp(I, 1)
            jump1y = jump1y + phi1_edge*NY*jump*wegp(I, 1)
            jump2y = jump2y + phi2_edge*NY*jump*wegp(I, 1)

         end do quad

         ! add the jump terms to the two nodes of this edge
         jumpX(n1) = jumpX(n1) + jump1x*XLEN(GED)/2.d0
         jumpX(n2) = jumpX(n2) + jump2x*XLEN(GED)/2.d0
         jumpY(n1) = jumpY(n1) + jump1Y*XLEN(GED)/2.d0
         jumpY(n2) = jumpY(n2) + jump2Y*XLEN(GED)/2.d0

      end do

   end subroutine jump_EDGE_HYDRO

   subroutine INTERNAL_EDGE_HYDRO(IRK)

!.....Use appropriate modules

      use mesh, only: AREAS
      use DG, only: ze, wdflg
#ifdef CMPI
      use global, only: IMAP_EL_LG, NODES_LG
#endif
      implicit none

      integer, intent(in) :: IRK
      !! Current RK stage

      real(sz) :: ze_ex, hb_ex, sfac_ex, ze_in
      real(sz) :: sfac_in, hb_in, nx, ny
      integer :: el_in, el_ex, el
      integer :: n1, n2
      real(sz) :: U_EDGE, V_EDGE, f_hat
      integer :: L, LED_IN, LED_EX, GED, GP_IN, GP_EX, k, i
      !REAL(SZ), PARAMETER :: ZERO = 1.D-12
      real(SZ) :: TX, TY, W_IN, W_EX
      real(SZ) :: EDFAC_IN, EDFAC_EX
      real(SZ) :: XLEN_EL_IN, XLEN_EL_EX
      real(SZ) :: MASS_EL_IN, MASS_EL_EX

      do L = 1, NIEDS

!.......Retrieve the global and local edge number

         GED = NIEDN(L)
         LED_IN = NEDSD(1, GED)
         LED_EX = NEDSD(2, GED)

!.......Retrieve the elements which share the edge

         EL_IN = NEDEL(1, GED)
         EL_EX = NEDEL(2, GED)

         EL = EL_EX

!.......If both elements on either side of edge are dry then skip

         wet: if ((WDFLG(EL_IN) == 1) .or. (WDFLG(EL_EX) == 1)) then

!.....Compute the sum of the lengths of three edges

            XLEN_EL_IN = XLEN(NELED(1, EL_IN))
            XLEN_EL_IN = XLEN_EL_IN + XLEN(NELED(2, EL_IN))
            XLEN_EL_IN = XLEN_EL_IN + XLEN(NELED(3, EL_IN))

            XLEN_EL_EX = XLEN(NELED(1, EL_EX))
            XLEN_EL_EX = XLEN_EL_EX + XLEN(NELED(2, EL_EX))
            XLEN_EL_EX = XLEN_EL_EX + XLEN(NELED(3, EL_EX))

!.....Compute the total mass in the elements

            MASS_EL_IN = (ZE(1, EL_IN, IRK) + HB(1, EL_IN, 1))*AREAS(EL_IN)*0.5d0
            MASS_EL_EX = (ZE(1, EL_EX, IRK) + HB(1, EL_EX, 1))*AREAS(EL_EX)*0.5d0

!.....Retrieve the components of the normal vector to the edge

            NX = COSNX(GED)
            NY = SINNX(GED)

            N1 = NEDNO(1, GED)
            N2 = NEDNO(2, GED)

!.....Set the components for the tangential vector to the edge

            TX = -NY
            TY = NX

            EDFAC_IN = XLEN(GED)/AREAS(EL_IN)
            EDFAC_EX = XLEN(GED)/AREAS(EL_EX)

!.....Compute ZE, QX, QY, and HB at each edge Gauss quadrature point
! namo - for now, use constant velocities across edge, obtained
            ! by averaging the values at the 2 nodes of the edge

            do I = 1, 3

               GP_IN = I
               GP_EX = NEGP(pa) - I + 1

               HB_IN = BATHED(GP_IN, LED_IN, EL_IN, pa)
               SFAC_IN = SFACED(GP_IN, LED_IN, EL_IN, pa)

               HB_EX = HB_IN
               SFAC_EX = SFACED(GP_EX, LED_EX, EL_EX, pa)

               ZE_IN = 0d0
               ZE_EX = 0d0

               U_EDGE = 0d0
               V_EDGE = 0d0
               do K = 1, 3
                  U_EDGE = U_EDGE + U_modal(K, EL_IN)*PHI_EDGE(K, GP_IN, LED_IN, pa)
                  V_EDGE = V_EDGE + V_modal(K, EL_IN)*PHI_EDGE(K, GP_IN, LED_IN, pa)
                  ZE_IN = ZE_IN + ZE(K, EL_IN, IRK)*PHI_EDGE(K, GP_IN, LED_IN, pa)
                  ZE_EX = ZE_EX + ZE(K, EL_EX, IRK)*PHI_EDGE(K, GP_EX, LED_EX, pa)
               end do

!DIR$ FORCEINLINE
               f_hat = numerical_flux(ZE_IN, ZE_EX, HB_IN, HB_EX, U_EDGE, V_EDGE, &
                                      U_EDGE, V_EDGE, NX, NY, SFAC_IN, SFAC_EX)

!.....Check if the flux is large enough to dry up the elements
!.....1.01D0 is a safty factor.

               if ((1.01d0*F_HAT*XLEN(GED)*DTDP >= MASS_EL_IN) &
                   .or. (1.01d0*F_HAT*XLEN(GED)*DTDP*(-1.d0) >= &
                         MASS_EL_EX)) then
                  print '(a,i6,a,es14.6,a,i9)', 'ERROR: Mass violation on proc ', MYPROC, &
                     '  t=', dg_time, '  local edge ', ged
#ifdef CMPI
                  print '(a,2i10,a,2i10)', '  el_in/el_ex (local)', el_in, el_ex, &
                     '  (global)', abs(IMAP_EL_LG(el_in)), abs(IMAP_EL_LG(el_ex))
                  print '(a,2i10)', '  edge nodes (global)', abs(NODES_LG(N1)), abs(NODES_LG(N2))
#else
                  print '(a,2i10,a,2i10)', '  el_in/el_ex', el_in, el_ex, '  edge nodes', N1, N2
#endif
                  print '(a,2i2,a,2es12.4,a,es12.4,a,i2)', '  wdflg', wdflg(el_in), wdflg(el_ex), &
                     '  mass', MASS_EL_IN, MASS_EL_EX, '  F_hat*len*dt', F_HAT*XLEN(GED)*DTDP, '  gp', I
                  print '(a,3f12.5,a,3es12.4)', '  ze_in/ze_ex/hb at gp', ZE_IN, ZE_EX, HB_IN, &
                     '  u,v,|e|', U_EDGE, V_EDGE, XLEN(GED)
                  print '(a,2es12.4,a,2f12.5)', '  areas in/ex', AREAS(EL_IN), AREAS(EL_EX), &
                     '  mean H in/ex', ZE(1, EL_IN, IRK) + HB(1, EL_IN, 1), ZE(1, EL_EX, IRK) + HB(1, EL_EX, 1)
                  flush (6)
#ifdef CMPI
                  call MPI_ABORT(MPI_COMM_WORLD, MYPROC)
#else
                  stop
#endif
               end if

!........Check to make sure mass flux is not coming from a dry element
               if (wdflg(el_in) == 0) then
! el_in is dry !
                  if (f_hat > 0) then
! flux going from the dry element (in)
! skip flux
                     ! uu1(n1) = 0.d0
                     ! uu1(n2) = 0.d0
                     ! vv1(n1) = 0.d0
                     ! vv1(n2) = 0.d0
                     ! U_T = uu2(n1)*TX + vv2(n1)*TY
                     ! uu1(n1) = U_T*TX
                     ! vv1(n1) = U_T*TY
                     ! U_T = uu2(n2)*TX + vv2(n2)*TY
                     ! uu1(n2) = U_T*TX
                     ! vv1(n2) = U_T*TY
                     !call projectMomentum()
                     cycle
                  end if

               elseif (wdflg(el_ex) == 0) then

! el_ex is dry
                  if (f_hat < 0) then
! flux comming from dry size (ex)
! skip flux
                     ! uu1(n1) = 0.d0
                     ! uu1(n2) = 0.d0
                     ! vv1(n1) = 0.d0
                     ! vv1(n2) = 0.d0
                     ! U_T = uu1(n1)*TX + vv1(n1)*TY
                     ! uu1(n1) = U_T*TX
                     ! vv1(n1) = U_T*TY
                     ! U_T = uu1(n2)*TX + vv1(n2)*TY
                     ! uu1(n2) = U_T*TX
                     ! vv1(n2) = U_T*TY
                     !call projectMomentum()
                     cycle
                  end if
               end if
               if (mb_on) mb_edge_flux(GED) = mb_edge_flux(GED) + 0.5d0*XLEN(GED)*WEGP(I, pa)*F_HAT
               do K = 1, 3

                  W_IN = EDFAC_IN*EDGEQ(K, GP_IN, LED_IN, pa)
                  W_EX = EDFAC_EX*EDGEQ(K, GP_EX, LED_EX, pa)

                  RHS_ZE(K, EL_IN, IRK) = RHS_ZE(K, EL_IN, IRK) - W_IN*F_HAT
                  RHS_ZE(K, EL_EX, IRK) = RHS_ZE(K, EL_EX, IRK) + W_EX*F_HAT
               end do
            end do
         end if wet
      end do

   end subroutine INTERNAL_EDGE_HYDRO

   subroutine RHS_DG_HYDRO(IRK)
!! This subroutine computes the area integrals for the DG hydro and
!! adds them into the RHS. For each element E, these terms appear as
!! $$(\nabla v, F)_{E} - \langle \hat{F}_n, v \rangle_{\partial E}$$

      use GLOBAL, only: dtdp
      use mod_sizes, only: MNE

      implicit none

      integer, intent(in) :: IRK

      integer :: L, k, i
      real(SZ) :: DEPTH, F1_NL
      real(SZ) :: DTDPH, SFACQUAD

      real(sz) :: ze_in, hb_in, dhb_x, dhb_y
      real(sz) :: fx_in, fy_in
      real(sz) :: u_quad, v_quad

      DTDPH = 1.d0/DTDP

!$omp simd
      do L = 1, MNE

!.......If element is dry then skip calculations

         wet: if (WDFLG(L) == 1) then

!.......Compute ZE, QX, QY, and HB at each area Gauss quadrature point

            do I = 1, 3

               U_QUAD = 0d0
               V_QUAD = 0d0

               ZE_IN = 0d0
               HB_IN = BATH(I, L, pa)
               DHB_X = DBATHDX(I, L, pa)
               DHB_Y = DBATHDY(I, L, pa)

               SFACQUAD = SFAC_ELEM(I, L, pa)

               do K = 1, 3
                  U_QUAD = U_QUAD + U_modal(K, L)*PHI_AREA(K, I, pa)
                  V_QUAD = V_QUAD + V_modal(K, L)*PHI_AREA(K, I, pa)
                  ZE_IN = ZE_IN + ZE(K, L, IRK)*PHI_AREA(K, I, pa)

               end do

               DEPTH = ZE_IN + HB_IN

!.........Compute continuity fluxes

               F1_NL = NLEQ + LEQ*HB_IN

!FX_IN = QX_IN*F1_NL*SFACQUAD
               FX_IN = U_QUAD*HB_IN*SFACQUAD*LEQ + U_QUAD*DEPTH*SFACQUAD*NLEQ
!     for linear swe
               FY_IN = V_QUAD*HB_IN*LEQ + V_QUAD*DEPTH*NLEQ

               do K = 2, 3

                  RHS_ZE(K, L, IRK) = RHS_ZE(K, L, IRK) + XFAC(K, I, L, pa)*FX_IN &
                                      + YFAC(K, I, L, pa)*FY_IN
               end do
            end do
         end if wet
      end do

      return
   end subroutine RHS_DG_HYDRO

   subroutine ocean_edge_hydro(irk, timedg, rampdg)

! adcirc new stuff
      use boundaries, only: nope
      use mesh, only: areas
      use GLOBAL, only: NBFR, PER, AMIG, FF, H0, IFNLFA, FACE, ETA2

      implicit none

      !! Current RK stage
      integer, intent(in) :: irk
      real(sz), intent(in) :: timedg, rampdg

!.....Declare local variables

      real(sz) :: u_edge, v_edge, nx, ny, ze_in, ze_ex, hb_in, hb_ex
      real(sz) :: f_hat, sfac_ex, sfac_in, w_in
      integer ::  el_in, n1, n2

      integer :: L, LED, GED, i, k, jj
      integer:: IPT
      real(SZ):: ZEFREQ
      real(SZ), dimension(2):: EFA_GPT, EMO_GPT, ARG_GPT, ZE_GPT
      integer :: ncyc
      real(sz) :: argj, rff

      do L = 1, needs

!.....Retrieve the global and local edge number

         GED = NEEDN(L)
         LED = NEDSD(1, GED)

!.....Retrieve the elements which share the edge

         EL_IN = NEDEL(1, GED)

!.....If the element is dry then skip the edge calculation

         wet: if (WDFLG(EL_IN) == 1) then

!.....Retrieve the components of the normal vector to the edge

            NX = COSNX(GED)
            NY = SINNX(GED)

!.....Retrieve the nodes of the edge

            N1 = NEDNO(1, GED)
            N2 = NEDNO(2, GED)

!.....Compute ZE, QX, QY, and HB at each edge Gauss quadrature point

            do I = 1, 3
               ZE_EX = 0.d0

               HB_IN = BATHED(I, LED, EL_IN, pa)
               SFAC_IN = SFACED(I, LED, EL_IN, pa)

!.....Compute the specified open ocean elevation

               do JJ = 1, NBFR

                  if (abs(PER(JJ)) <= 1d-15) then
                     NCYC = 0
                  else
                     NCYC = int(TIMEDG/PER(JJ))
                  end if

!...........Surface Elevation

                  ARGJ = AMIG(JJ)*(TIMEDG - real(NCYC, 8)*PER(JJ)) + FACE(JJ)
                  RFF = FF(JJ)*RAMPDG

!..............linearly interpolate from the time-series of the harmonic forcing
                  do IPT = 1, 2
                     EFA_GPT(IPT) = EFA_DG(JJ, L, IPT)
                     EMO_GPT(IPT) = EMO_DG(JJ, L, IPT)
                     ARG_GPT(IPT) = ARGJ - EFA_GPT(IPT)
                     ZE_GPT(IPT) = EMO_GPT(IPT)*RFF*cos(ARG_GPT(IPT))
                  end do

                  ZEFREQ = 0.5d0*(ZE_GPT(1) + ZE_GPT(2)) + &
                           0.5d0*(ZE_GPT(2) - ZE_GPT(1))*XEGP(I, pa)
                  ZE_EX = ZE_EX + ZEFREQ
               end do

!.....For non-periodic elevation bcs

               if ((NBFR == 0) .and. (NOPE > 0)) then
                  ZE_EX = 0.5d0*(ETA2(N1) + ETA2(N2)) &
                          + 0.5d0*(ETA2(N2) - ETA2(N1))*XEGP(I, pa)
               end if

!.....Compute the solution at the interior state

               ZE_IN = 0d0
               U_EDGE = 0d0
               V_EDGE = 0d0
               do K = 1, 3

                  U_EDGE = U_EDGE + U_modal(K, EL_IN)*PHI_EDGE(K, I, LED, pa)
                  V_EDGE = V_EDGE + V_modal(K, EL_IN)*PHI_EDGE(K, I, LED, pa)
                  ZE_IN = ZE_IN + ZE(K, EL_IN, IRK)*PHI_EDGE(K, I, LED, pa)

               end do

!.....Set the exterior value of the bathymetry equal to the interior

               HB_EX = HB_IN
               SFAC_EX = SFAC_IN

               if (LoadGeoidOffset) then
                  ZE_EX = ZE_EX + .5d0*(GeoidOffset(N1) + GeoidOffset(N2))
               end if

               ! Eirik's fix
               if ((ZE_EX*real(IFNLFA, 8) + HB_EX) <= 0.d0) then
                  ZE_EX = abs(HB_EX) + H0
               end if
!DIR$ FORCEINLINE
               F_hat = numerical_flux(ZE_IN, ZE_EX, HB_IN, HB_EX, U_EDGE, V_EDGE, &
                                      U_EDGE, V_EDGE, NX, NY, SFAC_IN, SFAC_EX)
               if (mb_on) mb_edge_flux(GED) = mb_edge_flux(GED) + 0.5d0*XLEN(GED)*WEGP(I, pa)*F_HAT

!.....Compute the edge integral
               do K = 1, 3

                  W_IN = 2.0d0*M_INV(K, pa)/AREAS(EL_IN)*XLEN(GED)* &
                         PHI_EDGE(K, I, LED, pa)*WEGP(I, pa)

                  RHS_ZE(K, EL_IN, IRK) = RHS_ZE(K, EL_IN, IRK) - W_IN*F_HAT

               end do
            end do

         end if wet
      end do

   end subroutine ocean_edge_hydro

!
!     SUBROUTINE:  WRITE_RESULTS
!
!     Taken from the timestep subroutine.  Modified to include
!     interpolation of DG modal degrees of freedom to the nodes.  These
!     multiple nodal values are then averaged to a single value.
!
!     Aug ??, 2005, sb, Modifications for parallel runs
!     Jan 01, 2007, sb, Files are forced to be written if FORCE_WRITE = .TRUE.
!
!***********************************************************************

   subroutine WRITE_RESULTS()

!.....Use appropriate modules

      use GLOBAL, only: eta2, h0
      use MESH, only: NM, AREAS, dp
      use mod_sizes, only: MNP
      use dg, only: ze

      integer ::   kk, i, n1, n2, n3
      real(sz) ::  ze1, ze2, ze3
      real(sz) :: node_area(MNP), node_ze(MNP)
!.....Transform from modal coordinates to nodal coordinates and average
!.....to single nodal values
      node_area = 0.d0
      node_ze = 0.d0
      do I = 1, MNE
         if (NOFF(I) == 1) then
            N1 = NM(I, 1)
            N2 = NM(I, 2)
            N3 = NM(I, 3)

            node_area(n1) = node_area(n1) + 0.5d0*areas(I)
            node_area(n2) = node_area(n2) + 0.5d0*areas(I)
            node_area(n3) = node_area(n3) + 0.5d0*areas(I)

            ze1 = 0
            ze2 = 0
            ze3 = 0
            do KK = 1, DOFH
               ZE1 = ZE1 + PHI_CORNER(KK, 1, 1)*ZE(KK, I, 1)
               ZE2 = ZE2 + PHI_CORNER(KK, 2, 1)*ZE(KK, I, 1)
               ZE3 = ZE3 + PHI_CORNER(KK, 3, 1)*ZE(KK, I, 1)
            end do

            node_ze(N1) = node_ze(n1) + ze1*0.5d0*areas(i)
            node_ze(N2) = node_ze(n2) + ze2*0.5d0*areas(i)
            node_ze(N3) = node_ze(n3) + ze3*0.5d0*areas(i)
         end if
      end do

!$omp simd
      do I = 1, MNP
         if ((node_area(i) > 0)) then
            ! The wet-element average of linear vertex values can put the
            ! nodal depth at or below zero next to steep elements. Momentum
            ! divides wind stress by H = DP + ETA2 and Manning friction
            ! uses H**(1/3), so keep the nodal depth >= H0 (dry threshold).
            eta2(i) = max(node_ze(i)/node_area(i), H0 - dp(i))
         else
            eta2(i) = H0 - dp(i)
            nodecode(i) = 0
         end if
         if (eta2(i) + dp(i) > h0 + 1.d-5) then
            nodecode(i) = 1
         else
            nodecode(i) = 0
         end if
      end do
   end subroutine WRITE_RESULTS

   subroutine projectMomentum()
!! Convert nodal `UU2`,`VV2` into DG modal representation
!!`U_modal`, `V_modal`

      use mesh, only: NM
      use mod_sizes, only: MNE
      implicit none

      integer :: N1, N2, N3, J
      real(8) :: u1, u2, u3, v1, v2, v3

      do J = 1, MNE
         N1 = NM(J, 1)
         N2 = NM(J, 2)
         N3 = NM(J, 3)

         u1 = UU1(N1)
         u2 = UU1(N2)
         u3 = UU1(N3)

         v1 = VV1(N1)
         v2 = VV1(N2)
         v3 = VV1(N3)

         U_modal(1, J) = (1.d0/3.d0*(u1 + u2 + u3))
         U_modal(2, J) = (-1.d0/6.d0*(u1 + u2) + 1.d0/3.d0*u3)
         U_modal(3, J) = (-0.5d0*u1 + 0.5d0*u2)

         V_modal(1, J) = (1.d0/3.d0*(v1 + v2 + v3))
         V_modal(2, J) = (-1.d0/6.d0*(v1 + v2) + 1.d0/3.d0*v3)
         V_modal(3, J) = (-0.5d0*v1 + 0.5d0*v2)

      end do

! Rearrange loops

   end subroutine projectMomentum

!     SUBROUTINE COMPUTE OCEAN PRESSURE
!--------------------------------------
!     Compute the elevation at the ocean boundary nodes specifically
!     for use in computing the barotropic pressure in the momentum equations.
!     The pressure terms require exact values at the ocean boundary (and
!     not just the weakly enforced DG values).
!--------------------------------------
!     Modifies: ETA2 at the elevation-specified nodes NBD(1:NETA), which
!               are overwritten with the specified elevation at timeh
!******************************************************************************
   subroutine computeOceanPressure(timeh)
      use global, only: PER, FACE, FF, EMO, EFA, &
                        nbfr, AMIG, ETA2, ESBIN1, ESBIN2
      use mod_ramp, only: RampElev
      use boundaries, only: NETA, NBD, NOPE

      real(sz), intent(in) :: timeh

      ! Local vars
      integer :: NCYC, NBDI, J, I
      real(sz) :: ARG, ARGJ, RFF

!.....If we have fort.19
      if ((NBFR == 0) .and. (NOPE > 0)) then
         do I = 1, NETA
            NBDI = NBD(I)
            ETA2(NBDI) = rampdg*(ESBIN1(I) + ETRATIO*(ESBIN2(I) - ESBIN1(I)))
         end do

      else

!.....Else if we use periodic elevation BC

         ! Zero the elevation-specified nodes
         do J = 1, NETA
            ETA2(NBD(J)) = 0.d0
         end do

         !Compute the elevation-specified values at timeh
         do J = 1, NBFR
            if (abs(PER(J)) <= 1d-15) then
               NCYC = 0
            else
               NCYC = int(timeh/PER(J))
            end if
            ARGJ = AMIG(J)*(timeh - real(NCYC, 8)*PER(J)) + FACE(J)
            RFF = FF(J)*RampElev
            do I = 1, NETA
               ARG = ARGJ - EFA(J, I)
               NBDI = NBD(I)
               ETA2(NBDI) = ETA2(NBDI) + EMO(J, I)*RFF*cos(ARG)
            end do
         end do

      end if
      if (LoadGeoidOffset) then
         do I = 1, NETA
            ETA2(NBD(I)) = ETA2(NBD(I)) + GeoidOffset(NBD(I))
         end do
      end if

   end subroutine computeOceanPressure

!------------------------------------------------------------------------------
!     Mass-balance diagnostic
!
!     For each element K (A_K = area, zbar = mode-1 coefficient = element mean
!     elevation, Phi_e = integral of F_hat.n over edge e):
!        r_K = A_K*(zbar_K^{n+1} - zbar_K^n) + dt*sum_{e in K} s_{K,e}*Phi_e
!     where s = +1 if K = NEDEL(1,e) (n points out of K) and -1 otherwise.
!     r_K = 0 means each element's mass change equals its single-valued edge
!     fluxes, i.e. local conservation. Globally:
!        V(t) - V(0) - (cumulative net boundary inflow) = 0.
!     Forward Euler (the only time stepper). Under MPI, r_K is
!     evaluated for owned elements only (their edge fluxes are all computed
!     locally), boundary inflow is counted on edges of owned elements, and
!     volume, inflow, sum|r_K|, n_wet (sum) and max|r_K|/A_K (max) are reduced.
!------------------------------------------------------------------------------
   subroutine mass_check_init()
      use DG, only: MNED
      use mesh, only: AREAS
      integer :: j

      if (.not. dg_mass_check) return

      mb_on = .true.
      allocate (mb_edge_flux(MNED), mb_ze_old(MNE), mb_is_bnd(MNED))
      mb_is_bnd = .false.
      mb_is_bnd(NEEDN(1:NEEDS)) = .true.
      mb_is_bnd(NFEDN(1:NFEDS)) = .true.
      mb_vol0 = 0.d0
      do j = 1, MNE
         if (.not. mb_owned(j)) cycle
         mb_vol0 = mb_vol0 + 0.5d0*AREAS(j)*(ZE(1, j, 1) + HB(1, j, 1))
      end do
#ifdef CMPI
      call mb_reduce_sum(mb_vol0)
#endif
      mb_cum_inflow = 0.d0
      if (myproc /= 0) return
      open (newunit=mb_unit, file='dg_mass_balance.txt', status='replace', action='write')
      write (mb_unit, '(a)') '# it  time(s)  volume(m3)  dV=V-V0  cum_inflow  global_err=dV-inflow'// &
         '  rel_global_err  max|r_K|/A_K(m)  sum|r_K|(m3)  n_wet'
   end subroutine mass_check_init

   logical function mb_owned(j)
            !! True if this rank owns element j (always true in serial)
#ifdef CMPI
      use messenger_elem, only: RESELEM
#endif
      integer, intent(in) :: j
#ifdef CMPI
      mb_owned = RESELEM(j)
#else
      mb_owned = j > 0
#endif
   end function mb_owned

#ifdef CMPI
   subroutine mb_reduce_sum(x)
      !! Sum a scalar across compute ranks
      use mpi_f08, only: MPI_Allreduce, MPI_IN_PLACE, MPI_DOUBLE_PRECISION, MPI_SUM
      use global, only: comm
      integer :: ierr
      real(8), intent(inout) :: x
      call MPI_Allreduce(MPI_IN_PLACE, x, 1, MPI_DOUBLE_PRECISION, MPI_SUM, comm, ierr)
   end subroutine mb_reduce_sum

   subroutine mb_reduce_max(x)
      !! Max of a scalar across compute ranks
      use mpi_f08, only: MPI_Allreduce, MPI_IN_PLACE, MPI_DOUBLE_PRECISION, MPI_MAX
      use global, only: comm
      integer :: ierr
      real(8), intent(inout) :: x
      call MPI_Allreduce(MPI_IN_PLACE, x, 1, MPI_DOUBLE_PRECISION, MPI_MAX, comm, ierr)
   end subroutine mb_reduce_max
#endif

   subroutine mass_check_begin()
      mb_edge_flux = 0.d0
      mb_ze_old(1:MNE) = ZE(1, 1:MNE, 1)
   end subroutine mass_check_begin

   subroutine mass_check_end(it, time)
      use mesh, only: AREAS
      use DG, only: NEDGES
      integer, intent(in) :: it
      real(8), intent(in) :: time

      integer :: j, ged
      real(8) :: area, r, rmax, rsum, vol, inflow, dv, gerr, nwet
      real(8), allocatable :: net_out(:)

      allocate (net_out(MNE))
      net_out = 0.d0
      inflow = 0.d0
      do ged = 1, NEDGES
         if (abs(mb_edge_flux(ged)) < tiny(1.d0)) cycle
         net_out(NEDEL(1, ged)) = net_out(NEDEL(1, ged)) + mb_edge_flux(ged)
         if (mb_is_bnd(ged)) then
            if (mb_owned(NEDEL(1, ged))) inflow = inflow - mb_edge_flux(ged)
         else
            net_out(NEDEL(2, ged)) = net_out(NEDEL(2, ged)) - mb_edge_flux(ged)
         end if
      end do
#ifdef CMPI
      call mb_reduce_sum(inflow)
#endif
      mb_cum_inflow = mb_cum_inflow + DTDP*inflow

      rmax = 0.d0
      rsum = 0.d0
      vol = 0.d0
      nwet = 0.d0
      do j = 1, MNE
         if (.not. mb_owned(j)) cycle
         if (WDFLG(j) == 1) nwet = nwet + 1.d0
         area = 0.5d0*AREAS(j)
         r = area*(ZE(1, j, 1) - mb_ze_old(j)) + DTDP*net_out(j)
         rmax = max(rmax, abs(r)/area)
         rsum = rsum + abs(r)
         vol = vol + area*(ZE(1, j, 1) + HB(1, j, 1))
      end do
#ifdef CMPI
      call mb_reduce_sum(vol)
      call mb_reduce_sum(rsum)
      call mb_reduce_sum(nwet)
      call mb_reduce_max(rmax)
#endif
      deallocate (net_out)
      if (myproc /= 0) return
      dv = vol - mb_vol0
      gerr = dv - mb_cum_inflow
      write (mb_unit, '(i10,1x,es16.8,1x,es22.14,6(1x,es13.5),1x,i9)') it, time, vol, dv, &
         mb_cum_inflow, gerr, gerr/mb_vol0, rmax, rsum, nint(nwet)
      if (mod(it, 100) == 0) flush (mb_unit)
   end subroutine mass_check_end

   subroutine positive_depth(it, irk)
!! Enforce ZE to have positive depth using the algorithm in
!! Shintaro's 2008 paper. There, it is referred to as the operator \(M\Pi_h\).

      use global, only: NOFF
      use global, only: H0
      use mesh, only: NM, DP
      use mod_sizes, only: MNE
      use DG, only: ze

      implicit none

      integer, intent(in) :: irk, it
      integer :: j, kk, k, m1, m2, m3, inds(3)
      real(sz) :: zevertex(3), depth(3), ze_hat(3), depth_avg, depth_hat(3)
      real(sz) :: H1
      real(sz), parameter :: SMALL = 1d-5
      real(sz) :: zeta_Hmax, hmin

      !call adjust_depth()
      H1 = H0

      do j = 1, MNE
         zevertex = 0.d0

         do KK = 1, 3
            ZEVERTEX(1) = ZEVERTEX(1) + PHI_CORNER(KK, 1, 1)*ZE(kk, j, irk)
            ZEVERTEX(2) = ZEVERTEX(2) + PHI_CORNER(KK, 2, 1)*ZE(kk, j, irk)
            ZEVERTEX(3) = ZEVERTEX(3) + PHI_CORNER(KK, 3, 1)*ZE(kk, j, irk)
         end do

         do k = 1, 3
            depth(k) = zevertex(k) + DP(NM(j, k))
         end do

         depth_avg = sum(depth)/3.d0

         dry_case: if (all(depth > H0 + SMALL)) then
            NOFF(j) = 1
            !nodecode(NM(j, :)) = 1
            cycle ! move on to the next element
         elseif (depth_avg < 0) then
#ifdef CMPI
            write (*, *) 'PROC ', MYPROC, ' IS ABORTING DUE TO negative depth at timestep ', it, ' elem ', j
            call MPI_ABORT(MPI_COMM_WORLD, MYPROC)
#else
            print *, 'negative depth at timestep ', it, 'at elem ', j
            stop
#endif
         elseif (depth_avg <= H0 + SMALL) then
            if (NOFF(j) == 1) then
               ! If mean value is less than H1, then set the whole element to that depth
               ze_hat(:) = depth_avg - DP(nm(j, :))
               NOFF(j) = 0
               ! reproject into DG basis without changing total mass (mode 1)
               ZE(2, J, irk) = -1.d0/6.d0*(ze_hat(1) + ze_hat(2)) + 1.d0/3.d0*ze_hat(3)
               ZE(3, J, irk) = -0.5d0*ze_hat(1) + 0.5d0*ze_hat(2)
            end if
         else
            call sort(3, depth, inds)
            m1 = inds(1)
            m2 = inds(2)
            m3 = inds(3)

            if (abs(h1 - depth(m1)) < 1d-12) cycle ! already processed

            depth_hat(m1) = H1
            depth_hat(m2) = max(H1, depth(m2) - (depth_hat(m1) - depth(m1))/2.d0)
            depth_hat(m3) = depth(m3) - (depth_hat(m1) - depth(m1)) - (depth_hat(m2) - depth(m2))

            ze_hat = depth_hat - DP(nm(j, :))

            ! wet/dry judgement
            ! if previously wet, remains wet
            ! if previously dry, use the criteria below
            if (NOFF(j) == 0) then
               zeta_Hmax = ze_hat(maxloc(depth_hat, 1))
               hmin = minval(dp(nm(j, :)))
               if (zeta_Hmax - (H0 - hmin) > SMALL) then ! dam break type
                  NOFF(j) = 1
               else ! flood type
                  NOFF(j) = 0
               end if
            end if
! Reproject vertex values into DG modes
! No need to reproject mode 1 since mass is conserved
            ZE(2, J, irk) = -1.d0/6.d0*(ze_hat(1) + ze_hat(2)) + 1.d0/3.d0*ze_hat(3)
            ZE(3, J, irk) = -0.5d0*ze_hat(1) + 0.5d0*ze_hat(2)
         end if dry_case

      end do
      WDFLG = NOFF

   end subroutine positive_depth

#ifndef NDEBUG
   subroutine check_element_depth(it, irk)
!! Loop through elements and check if the depth at any AREA
!! quadrature point is negative, in which case stop the program.

      use mod_sizes, only: MNE
      implicit none

      integer, intent(in) :: it, irk
      integer :: l, i, k
      real(sz) :: ze_in, hb_in, depth

      do l = 1, MNE
         if (.true.) then
            do I = 1, NAGP(pa)

               ze_in = 0.d0
               HB_IN = BATH(I, L, pa)

               do k = 1, DOFH
                  ZE_IN = ZE_IN + ZE(K, L, irk)*PHI_AREA(K, I, pa)
               end do

               depth = ze_in + hb_in

               if (depth <= 0) then
                  print *, 'negative element depth at timestep ', it
                  print *, 'element ', l
                  print *, 'ze = ', ze_in
                  print *, 'hb_in = ', hb_in
                  stop 5
               end if

            end do
         end if
      end do

   end subroutine check_element_depth

   subroutine check_edge_depth(it, irk)
!! Loop through internal edges and check if the depth at any EDGE
!! quadrature point is negative, in which case stop the program.

      implicit none

      integer, intent(in), value :: it, irk
      real(sz) :: depth_in, depth_ex
      real(sz) :: ze_ex, hb_ex, sfac_ex, ze_in
      real(sz) :: sfac_in, hb_in
      !real(sz) q_n_ext,q_t_ext,q_n_int,q_t_int
      integer :: el_in, el_ex
! function
      !real(sz) llf_flux_coupling

      integer :: L, LED_IN, LED_EX, GED, GP_IN, GP_EX, k, i
      !REAL(SZ), PARAMETER :: ZERO = 1.D-12

      do L = 1, NIEDS

!.......Retrieve the global and local edge number

         GED = NIEDN(L)
         LED_IN = NEDSD(1, GED)
         LED_EX = NEDSD(2, GED)

!.......Retrieve the elements which share the edge

         EL_IN = NEDEL(1, GED)
         EL_EX = NEDEL(2, GED)

         do I = 1, NEGP(pa)

            GP_IN = I
            GP_EX = NEGP(pa) - I + 1

            HB_IN = BATHED(GP_IN, LED_IN, EL_IN, pa)
            SFAC_IN = SFACED(GP_IN, LED_IN, EL_IN, pa)

            HB_EX = BATHED(GP_EX, LED_EX, EL_EX, pa)
            SFAC_EX = SFACED(GP_EX, LED_EX, EL_EX, pa)

            ZE_IN = 0d0
            ZE_EX = 0d0

            do K = 1, 3
               ZE_IN = ZE_IN + ZE(K, EL_IN, irk)*PHI_EDGE(K, GP_IN, LED_IN, pa)
               ZE_EX = ZE_EX + ZE(K, EL_EX, irk)*PHI_EDGE(K, GP_EX, LED_EX, pa)
            end do

            depth_in = ze_in + hb_in
            depth_ex = ze_ex + hb_ex

            if (depth_in <= 0 .or. depth_ex <= 0) then
               print *, 'negative edge depth at timestep ', it
               print *, 'internal edge ', L
               print *, 'ze = ', ze_in
               print *, 'hb_in = ', hb_in
               stop 5
            end if
         end do
      end do

   end subroutine check_edge_depth

   subroutine check_bathy(IT, irk)
      !! Check if the bathymetry in the DG basis matches the nodal DP
      use mesh, only: DP, NM
      implicit none

      integer, intent(in), value :: it, irk
      real(sz) :: vertex(3), dps(3)
      integer :: j, kk, i

      do j = 1, MNE
         vertex = 0.d0
         do i = 1, 3
            dps(i) = DP(NM(J, i))
         end do

         do KK = 1, 3
            VERTEX(1) = VERTEX(1) + PHI_CORNER(KK, 1, 1)*HB(kk, j, 1)
            VERTEX(2) = VERTEX(2) + PHI_CORNER(KK, 2, 1)*HB(kk, j, 1)
            VERTEX(3) = VERTEX(3) + PHI_CORNER(KK, 3, 1)*HB(kk, j, 1)
         end do

         do i = 1, 3
            if (abs(vertex(i) - dps(i)) > 1d-8) then
               print *, 'Bathymetry not matching at element, vertex ', J, i
               print *, 'hb, dp = ', vertex(i), dps(i)
               print *, 'at time step ', it
               stop 6
            end if
         end do
      end do

   end subroutine check_bathy
#endif
   subroutine sort(n, a, is)
!! Sort the input array `a` and write the corresponding indices into `is`.
      implicit none
      integer, intent(in) :: n
      real(sz), intent(in) :: a(n)
      integer, intent(out) :: is(n)

      integer :: i, j
      real(sz) :: x, b(n)

      b = a
      do i = 1, n
         is(i) = i
      end do

      do i = 2, n
         x = b(i)
         j = i - 1
         do while (j >= 1)
            if (b(j) <= x) exit
            b(j + 1) = b(j)
            is(j + 1) = is(j)
            j = j - 1
         end do
         b(j + 1) = x
         is(j + 1) = i
      end do
   end subroutine sort

   pure real(sz) function numerical_FLUX(ZE_IN, ZE_EX, HB_IN, HB_EX, U_IN, V_IN, &
                                         U_EX, V_EX, NX, NY, SFAC_IN, SFAC_EX)
      use DG, only: fluxtype
      implicit none
      real(sz), intent(in), value :: ZE_IN, ZE_EX, HB_IN, HB_EX
      real(sz), intent(in), value :: U_IN, V_IN, U_EX, V_EX, NX, NY, SFAC_IN, SFAC_EX

      if (fluxtype == 1) then
         numerical_flux = roe_FLUX(ZE_IN, ZE_EX, HB_IN, HB_EX, U_IN, V_IN, &
                                   U_EX, V_EX, NX, NY, SFAC_IN, SFAC_EX)
      else
         numerical_flux = llf_FLUX(ZE_IN, ZE_EX, HB_IN, HB_EX, U_IN, V_IN, &
                                   U_EX, V_EX, NX, NY, SFAC_IN, SFAC_EX)

      end if

   end function numerical_FLUX

!
   pure real(sz) function LLF_FLUX(ZE_IN, ZE_EX, HB_IN, HB_EX, U_IN, V_IN, &
                                   U_EX, V_EX, NX, NY, SFAC_IN, SFAC_EX)

      implicit none

      real(sz), intent(in), value :: ZE_IN, ZE_EX, HB_IN, HB_EX
      real(sz), intent(in), value :: U_IN, V_IN, U_EX, V_EX, NX, NY, SFAC_IN, SFAC_EX

!.....Declare local variables
      real(SZ) :: EIGVALS(6), EIGMAX, JUMP, HT_IN, HT_EX, QX_IN, QY_IN, QX_EX, QY_EX
      real(SZ) :: C_EX, C_IN, F1_NL, FY1_IN, FY1_EX, FX1_IN, FX1_EX, F1_AVG
      real(sz) :: Un_in, Un_ex

!.....Compute the jump in the variables.

      JUMP = ZE_EX - ZE_IN

!.....Compute the total height of the water column

      HT_IN = ZE_IN*NLEQ + HB_IN
      HT_EX = ZE_EX*NLEQ + HB_EX

!.....Compute the momentum flux from the velocities
      QX_IN = HT_IN*U_IN*NLEQ + U_IN*LEQ
      QY_IN = HT_IN*V_IN*NLEQ + V_IN*LEQ
      QX_EX = HT_EX*U_EX*NLEQ + U_EX*LEQ
      QY_EX = HT_EX*V_EX*NLEQ + V_EX*LEQ

!.....Compute continuity fluxes at interior state

      F1_NL = NLEQ + LEQ*HB_IN ! this is just 1 if nolica, nolicat = 1
      FX1_IN = QX_IN*F1_NL*SFAC_IN
      FY1_IN = QY_IN*F1_NL

!.....Compute continuity fluxes at exterior state

      F1_NL = NLEQ + LEQ*HB_EX
      FX1_EX = QX_EX*F1_NL*SFAC_EX
      FY1_EX = QY_EX*F1_NL

!.....Compute the average flux function

      F1_AVG = 0.5d0*((FX1_IN + FX1_EX)*NX + (FY1_IN + FY1_EX)*NY)

!.....Evaluate the eigenvalues at the interior and exterior states

      UN_IN = (U_IN*NX + V_IN*NY)*NLEQ
      C_IN = sqrt(G*HT_IN*(NY**2 + (NX*SFAC_IN)**2)) !srb - spherical coordinate correction
      EIGVALS(1) = abs(UN_IN + C_IN)
      EIGVALS(2) = abs(UN_IN)
      EIGVALS(3) = abs(UN_IN - C_IN)

      UN_EX = (U_EX*NX + V_EX*NY)*NLEQ
      C_EX = sqrt(G*HT_EX*(NY**2 + (NX*SFAC_EX)**2)) !srb - spherical coordinate correction
      EIGVALS(4) = abs(UN_EX + C_EX)
      EIGVALS(5) = abs(UN_EX)
      EIGVALS(6) = abs(UN_EX - C_EX)

!.....Find the maximum eigenvalue (in absolute value)

      EIGMAX = max(EIGVALS(1), EIGVALS(2), EIGVALS(3), &
                   EIGVALS(4), EIGVALS(5), eigvals(6))

!.....Compute the Local Lax Friedrichs Fluxes

      llf_flux = F1_AVG - 0.5d0*EIGMAX*(JUMP)

   end function llf_flux

   subroutine SLOPELIMITER(IRK)

      use DG, only: ze, el_count, eletab
      use mod_sizes, only: MNP, MNEI, MNE

#ifdef CMPI
      use MESSENGER, only: updateR
#endif

      implicit none

      integer, intent(in) :: IRK

      integer, parameter :: blocksize = 8
      integer ::  block_start, block_end
      integer ::  LL, INC1, INC2, INC3, I, J, jj, kk, k, bb

      real(SZ), dimension(blocksize, 3) :: ZEC, ZEVERTEX, DIF
      real(SZ), dimension(blocksize) :: SUMLOC, SUMDIF, SIGNDIF
      integer, dimension(blocksize) :: KDP
      real(SZ), dimension(blocksize, 3) :: zemin1, zemax1

      real(sz) :: REDFAC(blocksize), REDMAX(blocksize), bound, div(blocksize)
      real(sz) :: dev_un, dev_lim
      real(SZ), allocatable :: FRONT_L(:)
      integer :: nwet_l
      real(sz) :: ze_dg(MNEI)
      real(SZ), allocatable :: ZE_MIN1(:), ZE_MAX1(:), QX_MIN1(:), QX_MAX1(:)
      real(SZ), allocatable :: QY_MIN1(:), QY_MAX1(:)
      integer :: N1, N2, N3, NO_NBORS, NBOR_EL, NP, NE

      NP = MNP
      NE = MNE

      allocate (ZE_MIN1(NP), ZE_MAX1(NP), QX_MIN1(NP))
      allocate (QY_MIN1(NP), QY_MAX1(NP), QX_MAX1(NP))
      allocate (FRONT_L(NP))
      !     FIND THE MAXIMUM AND MINIMUM OF EACH VARIABLE OVER ALL ELEMENTS
      !     SHARING A NODE

      bound = 1.0d-5

      do I = 1, NP
         ZE_MIN1(I) = 99999.d0
         ZE_MAX1(I) = -99999.d0
         QX_MIN1(I) = 99999.d0
         QX_MAX1(I) = -99999.d0
         QY_MIN1(I) = 99999.d0
         QY_MAX1(I) = -99999.d0

         NO_NBORS = EL_COUNT(I)

         ! Front node: belongs to both wet and dry elements (current NOFF)
         nwet_l = 0
         do J = 1, NO_NBORS
            nwet_l = nwet_l + noff(ELETAB(I, 1 + J))
         end do
         FRONT_L(I) = 0.d0
         if (nwet_l > 0 .and. nwet_l < NO_NBORS) FRONT_L(I) = 1.d0

         do J = 1, NO_NBORS
            NBOR_EL = ELETAB(I, 1 + J)

            !IF(noff(NBOR_EL).EQ.0) CYCLE ! DON'T COUNT DRY ELEMENTS  sb 02/26/07

            ZE_DG(J) = ZE(1, NBOR_EL, IRK + 1)

            if (ZE_DG(J) < ZE_MIN1(I)) then
               ZE_MIN1(I) = ZE_DG(J)
            end if
            if (ZE_DG(J) > ZE_MAX1(I)) then
               ZE_MAX1(I) = ZE_DG(J)
            end if
         end do
      end do
      !     LOOP OVER ELEMENTS TO CALCULATE NEW VERTEX VALUES

#ifdef CMPI
      call UPDATER(ZE_MIN1, ZE_MAX1, QX_MIN1, 3)
      call UPDATER(QX_MAX1, QY_MIN1, QY_MAX1, 3)
      call UPDATER(FRONT_L, QX_MIN1, QX_MAX1, 1)
#endif

      bb = 1

      do j = 1, NE, blocksize
         block_start = j
         block_end = min(NE, j + blocksize - 1)

         !$omp simd
         simd1: do i = block_start, block_end
            jj = i - block_start + 1
            if (noff(I) == 0) cycle simd1 ! DON'T COUNT DRY ELEMENTS  sb 02/26/07
            N1 = NM(I, 1)
            N2 = NM(I, 2)
            N3 = NM(I, 3)

            ZEC(jj, 1) = ZE(1, I, IRK + 1)
            ZEC(jj, 2) = ZE(2, I, IRK + 1)
            ZEC(jj, 3) = ZE(3, I, IRK + 1)

            ZEMAX1(jj, 1) = ZE_MAX1(N1)
            ZEMIN1(jj, 1) = ZE_MIN1(N1)
            ZEMAX1(jj, 2) = ZE_MAX1(N2)
            ZEMIN1(jj, 2) = ZE_MIN1(N2)
            ZEMAX1(jj, 3) = ZE_MAX1(N3)
            ZEMIN1(jj, 3) = ZE_MIN1(N3)

            !     COMPUTE THE VERTEX VALUES

            ZEVERTEX(jj, 1) = ZEC(jj, 1)
            ZEVERTEX(jj, 2) = ZEC(jj, 1)
            ZEVERTEX(jj, 3) = ZEC(jj, 1)
            do KK = 2, 3
               ZEVERTEX(jj, 1) = ZEVERTEX(jj, 1) + PHI_CORNER(KK, 1, 1)*ZEC(jj, KK)
               ZEVERTEX(jj, 2) = ZEVERTEX(jj, 2) + PHI_CORNER(KK, 2, 1)*ZEC(jj, KK)
               ZEVERTEX(jj, 3) = ZEVERTEX(jj, 3) + PHI_CORNER(KK, 3, 1)*ZEC(jj, KK)
            end do

            !     RESET THE VERTEX VALUE TO BE LESS THAN OR EQUAL TO THE MAX AND
            !     GREATER THAN OR EQUAL TO THE MIN AT THAT VERTEX
            !
            ZEVERTEX(jj, 1) = DMAX1(DMIN1(ZEVERTEX(jj, 1), ZEMAX1(jj, 1)), ZEMIN1(jj, 1))
            ZEVERTEX(jj, 2) = DMAX1(DMIN1(ZEVERTEX(jj, 2), ZEMAX1(jj, 2)), ZEMIN1(jj, 2))
            ZEVERTEX(jj, 3) = DMAX1(DMIN1(ZEVERTEX(jj, 3), ZEMAX1(jj, 3)), ZEMIN1(jj, 3))
         end do simd1

         !     LOOP OVER THE VERTICES 3 TIMES
         !     IF THE VALUE AT THE VERTEX IS ABOVE (BELOW) THE MAX (MIN) AT THAT
         !     VERTEX THEN SUBTRACT OFF THE DIFFERENCE AND ADD IT TO THE OTHER
         !     VERTICES
         !
         do LL = 1, 3
            !$omp simd
            simd2: do i = block_start, block_end
               jj = i - block_start + 1
               SUMLOC(jj) = (ZEVERTEX(jj, 1) + ZEVERTEX(jj, 2) + ZEVERTEX(jj, 3))/3.0d0
               SUMDIF(jj) = (SUMLOC(jj) - ZEC(jj, 1))*3.0d0
               SIGNDIF(jj) = DSIGN(1.d0, SUMDIF(jj))
               DIF(jj, 1) = (ZEVERTEX(jj, 1) - ZEC(jj, 1))*SIGNDIF(jj)
               DIF(jj, 2) = (ZEVERTEX(jj, 2) - ZEC(jj, 1))*SIGNDIF(jj)
               DIF(jj, 3) = (ZEVERTEX(jj, 3) - ZEC(jj, 1))*SIGNDIF(jj)
               INC1 = 0
               if (DIF(jj, 1) > 0) INC1 = 1
               INC2 = 0
               if (DIF(jj, 2) > 0) INC2 = 1
               INC3 = 0
               if (DIF(jj, 3) > 0) INC3 = 1
               KDP(jj) = INC1 + INC2 + INC3
            end do simd2
            !
            !$omp simd
            simd3: do i = block_start, block_end
               jj = i - block_start + 1
               do K = 1, 3
                  DIV(jj) = DMAX1(1.d0, DFLOAT(KDP(jj)))
                  if (DIF(jj, K) > 0) then
                     REDFAC(jj) = SUMDIF(jj)*SIGNDIF(jj)/DIV(jj)
                     KDP(jj) = KDP(jj) - 1
                  else
                     REDFAC(jj) = 0
                  end if
                  if (SIGNDIF(jj) > 0) then
                     REDMAX(jj) = ZEVERTEX(jj, K) - ZEMIN1(jj, K)
                  else
                     REDMAX(jj) = ZEMAX1(jj, K) - ZEVERTEX(jj, K)
                  end if
                  REDFAC(jj) = DMIN1(REDFAC(jj), REDMAX(jj))
                  SUMDIF(jj) = SUMDIF(jj) - REDFAC(jj)*SIGNDIF(jj)
                  ZEVERTEX(jj, K) = ZEVERTEX(jj, K) - REDFAC(jj)*SIGNDIF(jj)
               end do
            end do simd3
         end do
         !$omp simd
         simd4: do i = block_start, block_end
            jj = i - block_start + 1
            if (noff(I) == 1) then ! DON'T COUNT DRY ELEMENTS  sb 02/26/07
               ! Front elements (a vertex belongs to both wet and dry elements)
               ! that limiting would flatten below a fraction dg_lim_noflat_tol
               ! of their unlimited slope (vertex deviation from the mean) keep
               ! their unlimited slope. A flattened front element has no
               ! pressure gradient, which lets advection run away at draining
               ! nodes. dg_lim_noflat_tol <= 0 turns this off.
               if (dg_lim_noflat_tol > 0.d0) then
                  if (FRONT_L(NM(I, 1)) + FRONT_L(NM(I, 2)) + FRONT_L(NM(I, 3)) > 0.d0) then
                     dev_un = 0.d0
                     do k = 1, 3
                        dev_un = max(dev_un, abs(PHI_CORNER(2, k, 1)*ZEC(jj, 2) + &
                                                 PHI_CORNER(3, k, 1)*ZEC(jj, 3)))
                     end do
                     dev_lim = maxval(abs(ZEVERTEX(jj, :) - ZEC(jj, 1)))
                     if (dev_un > 0.d0 .and. dev_lim < dg_lim_noflat_tol*dev_un) cycle simd4
                  end if
               end if

               ZE(2, I, IRK + 1) = -1.d0/6.d0*(ZEVERTEX(jj, 1) + ZEVERTEX(jj, 2)) &
                                   + 1.d0/3.d0*ZEVERTEX(jj, 3)
               ZE(3, I, IRK + 1) = -.5d0*ZEVERTEX(jj, 1) + .5d0*ZEVERTEX(jj, 2)
            end if
         end do simd4

      end do

   end subroutine SLOPELIMITER

   pure function roe_flux(ze_in, ze_ex, hb_in, hb_ex, ux_in, uy_in, &
                          ux_ex, uy_ex, nx, ny, sfac_in, sfac_ex)

      use dg, only: g2root, nleq
      use ADC_CONSTANTS, only: G

      implicit none

      real(sz), intent(in), value :: ze_in, ze_ex, hb_in, hb_ex, ux_in, uy_in, &
                                     ux_ex, uy_ex, nx, ny, sfac_in, sfac_ex
      real(sz) :: roe_flux

!.....Declare local variables

      real(sz) :: f_hat, qx_in, qx_ex, qy_in, qy_ex
      real(SZ) :: C_ROE, U_ROE, V_ROE, EIGVAL(4), RI(4, 4), LE(4, 4), A_ROE(4, 4), jump(3)
      real(sz) :: u_in, u_ex, v_in, v_ex, ht_in, ht_ex, f_avg, g_avg, h_avg
      real(sz) :: fx_in, fx_ex, fy_in, fy_ex, gx_in, gx_ex, gy_in, gy_ex
      real(sz) :: hx_in, hx_ex, hy_in, hy_ex
      integer :: II
      real(SZ) :: DEN
      real(sz) :: T1, T2, T3, T4
      real(sz) :: nleqg, ifnlfa, ifnlct

      NLEQG = NLEQ*G
      ifnlfa = nleq
      ifnlct = nleq

!.....Compute the total height of the water column

      HT_IN = ZE_IN*IFNLFA + HB_IN
      HT_EX = ZE_EX*IFNLFA + HB_EX

      qx_in = ux_in*ht_in
      qx_ex = ux_ex*ht_ex
      qy_in = uy_in*ht_in
      qy_ex = uy_ex*ht_ex

!.....Compute the velocities in the x and y directions

      U_IN = QX_IN/HT_IN
      U_EX = QX_EX/HT_EX

      V_IN = QY_IN/HT_IN
      V_EX = QY_EX/HT_EX

!.....Compute the Roe averaged variables

      T1 = sqrt(HT_IN)
      T2 = sqrt(HT_EX)
      T3 = sqrt(HT_IN + HT_EX)
      T4 = 1.0d0/(T1 + T2)
      C_ROE = G2ROOT*T3*sqrt(NY**2 + (NX*SFAC_IN)**2) !srb - spherical coordinate correction
      U_ROE = T4*(U_IN*T1 + U_EX*T2)
      V_ROE = T4*(V_IN*T1 + V_EX*T2)

!.....Evaluate the eigenvalues at the Roe averaged variables

      EIGVAL(2) = (U_ROE*NX + V_ROE*NY)*IFNLCT
      EIGVAL(1) = EIGVAL(2) + C_ROE
      EIGVAL(3) = EIGVAL(2) - C_ROE

      !eigmax = max(abs(EIGVAL(1)),abs(EIGVAL(2)),abs(EIGVAL(3)))
      !cfl_max = max(EIGMAX,cfl_max)

!.....Evaluate right eigenvectors at Roe averaged variables

      RI(1, 1) = 1.0d0
      RI(2, 1) = U_ROE*IFNLCT + (IFNLCT*C_ROE + &
                                 (1.0d0 - IFNLCT)*G/C_ROE)*NX*SFAC_IN !srb - spherical coordinate correction
      RI(3, 1) = V_ROE*IFNLCT + (IFNLCT*C_ROE + (1.0d0 - IFNLCT)*G/C_ROE)*NY

      RI(1, 2) = 0.0d0
      RI(2, 2) = -NY
      RI(3, 2) = NX*SFAC_IN

      RI(1, 3) = 1.0d0
      RI(2, 3) = U_ROE*IFNLCT - (IFNLCT*C_ROE + &
                                 (1.0d0 - IFNLCT)*G/C_ROE)*NX*SFAC_IN !srb - spherical coordinate correction
      RI(3, 3) = V_ROE*IFNLCT - (IFNLCT*C_ROE + (1.0d0 - IFNLCT)*G/C_ROE)*NY

!.....Evaluate left eigenvectors at Roe averaged variables

      DEN = 1.0d0/(RI(2, 2)*RI(3, 3) - RI(2, 3)*RI(3, 2) + RI(2, 1)*RI(3, 2) &
                   - RI(3, 1)*RI(2, 2))

      LE(1, 1) = DEN*(RI(2, 2)*RI(3, 3) - RI(2, 3)*RI(3, 2))
      LE(1, 2) = DEN*RI(3, 2)
      LE(1, 3) = -DEN*RI(2, 2)

      LE(2, 1) = -DEN*(RI(2, 1)*RI(3, 3) - RI(2, 3)*RI(3, 1))
      LE(2, 2) = DEN*(RI(3, 3) - RI(3, 1))
      LE(2, 3) = -DEN*(RI(2, 3) - RI(2, 1))

      LE(3, 1) = DEN*(RI(2, 1)*RI(3, 2) - RI(2, 2)*RI(3, 1))
      LE(3, 2) = -DEN*RI(3, 2)
      LE(3, 3) = DEN*RI(2, 2)

!.....Compute the Roe matrix

      do II = 1, 3

         A_ROE(II, 1) = RI(II, 1)*abs(EIGVAL(1))*LE(1, 1) + &
                        RI(II, 2)*abs(EIGVAL(2))*LE(2, 1) + &
                        RI(II, 3)*abs(EIGVAL(3))*LE(3, 1)

         A_ROE(II, 2) = RI(II, 1)*abs(EIGVAL(1))*LE(1, 2) + &
                        RI(II, 2)*abs(EIGVAL(2))*LE(2, 2) + &
                        RI(II, 3)*abs(EIGVAL(3))*LE(3, 2)

         A_ROE(II, 3) = RI(II, 1)*abs(EIGVAL(1))*LE(1, 3) + &
                        RI(II, 2)*abs(EIGVAL(2))*LE(2, 3) + &
                        RI(II, 3)*abs(EIGVAL(3))*LE(3, 3)

      end do

!.....Compute continuity fluxes at exterior state

      FX_EX = (IFNLCT*QX_EX + (1.0d0 - IFNLCT)*QX_EX*HT_EX)*SFAC_EX
      FY_EX = IFNLCT*QY_EX + (1.0d0 - IFNLCT)*QY_EX*HT_EX

!.....Compute x momentum fluxes at exterior state

      GX_EX = IFNLCT*(QX_EX*QX_EX/(HB_EX + ZE_EX) + &
                      0.5d0*G*(ZE_EX*ZE_EX + 2.0d0*ZE_EX*HB_EX)) + (1.0d0 - IFNLCT)*G*ZE_EX
      GX_EX = GX_EX*SFAC_EX
      GY_EX = IFNLCT*QX_EX*QY_EX/(HB_EX + ZE_EX)

!.....Compute y momentum fluxes at exterior state

      HX_EX = (IFNLCT*QX_EX*QY_EX/(HB_EX + ZE_EX))*SFAC_EX
      HY_EX = IFNLCT*(QY_EX*QY_EX/(HB_EX + ZE_EX) + &
                      0.5d0*G*(ZE_EX*ZE_EX + 2.0d0*ZE_EX*HB_EX)) + (1.0d0 - IFNLCT)*G*ZE_EX

!.....Compute continuity fluxes at interior state

      FX_IN = (IFNLCT*QX_IN + (1.0d0 - IFNLCT)*QX_IN*HT_IN)*SFAC_IN
      FY_IN = IFNLCT*QY_IN + (1.0d0 - IFNLCT)*QY_IN*HT_IN

!.....Compute x momentum fluxes at interior state

      GX_IN = IFNLCT*(QX_IN*QX_IN/(HB_IN + ZE_IN) + &
                      0.5d0*G*(ZE_IN*ZE_IN + 2.0d0*ZE_IN*HB_IN)) + (1.0d0 - IFNLCT)*G*ZE_IN

      GX_IN = GX_IN*SFAC_IN
      GY_IN = IFNLCT*QX_IN*QY_IN/(HB_IN + ZE_IN)

!.....Compute y momentum fluxes at interior state

      HX_IN = (IFNLCT*QX_IN*QY_IN/(HB_IN + ZE_IN))*SFAC_IN
      HY_IN = IFNLCT*(QY_IN*QY_IN/(HB_IN + ZE_IN) + &
                      0.5d0*G*(ZE_IN*ZE_IN + 2.0d0*ZE_IN*HB_IN)) + (1.0d0 - IFNLCT)*G*ZE_IN

!.....Compute the average flux in the normal direction

      F_AVG = 0.5d0*((FX_IN + FX_EX)*NX + (FY_IN + FY_EX)*NY)
      G_AVG = 0.5d0*((GX_IN + GX_EX)*NX + (GY_IN + GY_EX)*NY)
      H_AVG = 0.5d0*((HX_IN + HX_EX)*NX + (HY_IN + HY_EX)*NY)

! c$$$      eigmax = max(abs(0.5D0*((FX_IN + FX_EX) + (FY_IN + FY_EX))),
! c$$$     &     abs( 0.5D0*((GX_IN + GX_EX) + (GY_IN + GY_EX))),
! c$$$     &     abs( 0.5D0*((HX_IN + HX_EX) + (HY_IN + HY_EX))) )

! c$$$      cfl_max = max(EIGMAX,cfl_max)

!.....Compute the jump in the variables

      JUMP(1) = ZE_EX - ZE_IN
      JUMP(2) = QX_EX - QX_IN
      JUMP(3) = QY_EX - QY_IN

!.....Compute the Roe flux

      F_HAT = F_AVG - 0.5d0*(A_ROE(1, 1)*JUMP(1) + A_ROE(1, 2)*JUMP(2) + &
                             A_ROE(1, 3)*JUMP(3))

      !cfl_max = max(abs(F_HAT),abs(G_HAT),abs(H_HAT),cfl_max)

      roe_flux = f_hat
   end function roe_flux
end module dg_integration
