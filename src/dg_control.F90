!> @file dg_control.F90
!> @brief DG continuity mode and run-time options (&dgControl namelist)
!>
!> dg_cont is set by read_input (set_dg_mode) when the last digit of IM is 4:
!> the continuity equation is then solved with DG instead of the GWCE.
!>
!> The optional &dgControl namelist in fort.15 is read by read_input (adcirc,
!> padcirc) and by adcprep, which copies it into each subdomain fort.15:
!>
!>   &dgControl massCheck=.true., traceNode=1234, traceStart=3600.0,
!>              limNoFlatTol=0.1 /
!>
!> - massCheck: write the per-step local and global mass residual to
!>   dg_mass_balance.txt (forward Euler only; rank 0 writes it under MPI).
!> - traceNode: full-domain node number whose momentum terms are printed every
!>   step (0 = off). Under MPI only the rank on which it is resident prints.
!> - traceStart: model time (s) at which tracing begins.
!> - limNoFlatTol: slope floor of the slope limiter for wet/dry front elements.
!>   A front element that the limiter would flatten below limNoFlatTol times its
!>   unlimited vertex deviation keeps its unlimited slope; <= 0 turns this off.
!>
!> This module does not depend on the DG module so that adcprep can link it.
module dg_control

   implicit none

   private
   public :: read_dg_control, write_dg_control, set_dg_mode

   real(8), parameter :: default_lim_noflat_tol = 0.1d0
   real(8), parameter :: default_trace_start = -huge(1.d0)

   ! Namelist variables (fort.15 names)
   logical :: massCheck = .false.
   integer :: traceNode = 0
   real(8) :: traceStart = default_trace_start
   real(8) :: limNoFlatTol = default_lim_noflat_tol
   namelist /dgControl/ massCheck, traceNode, traceStart, limNoFlatTol

   logical, public, protected :: dg_cont = .false.
      !! True if the continuity equation is solved with DG (IM ending in 4)
   logical, public, protected :: found_dg_control_nml = .false.
      !! True if &dgControl was found in fort.15
   logical, public, protected :: dg_mass_check = .false.
      !! Copy of massCheck
   integer, public, protected :: dg_trace_node = 0
      !! Copy of traceNode (full-domain node number)
   real(8), public, protected :: dg_trace_start = default_trace_start
      !! Copy of traceStart (s)
   real(8), public, protected :: dg_lim_noflat_tol = default_lim_noflat_tol
      !! Copy of limNoFlatTol

contains

   !> Turn on DG continuity (last digit of IM is 4)
   subroutine set_dg_mode()
      implicit none
      dg_cont = .true.
   end subroutine set_dg_mode

   !> Read the optional &dgControl namelist from an open fort.15, then rewind it
   !> @param[in] iunit unit number of the open fort.15
   subroutine read_dg_control(iunit)
      implicit none
      integer, intent(in) :: iunit
      integer :: ios
      character(len=256) :: msg

      rewind (iunit)
      read (unit=iunit, nml=dgControl, iostat=ios, iomsg=msg)
      if (ios > 0) then
         write (*, '(2a)') 'ERROR: could not read the dgControl namelist: ', trim(msg)
         stop 1
      end if
      ! ios < 0: not found (or namelist at EOF without a newline; then values were set)
      found_dg_control_nml = (ios == 0) .or. massCheck .or. (traceNode /= 0) &
                             .or. (traceStart > default_trace_start) &
                             .or. (abs(limNoFlatTol - default_lim_noflat_tol) > 0.d0)
      if (traceNode < 0) then
         write (*, '(a)') 'ERROR: dgControl traceNode must be >= 0'
         stop 1
      end if
      dg_mass_check = massCheck
      dg_trace_node = traceNode
      dg_trace_start = traceStart
      dg_lim_noflat_tol = limNoFlatTol
      rewind (iunit)
   end subroutine read_dg_control

   !> Write the &dgControl namelist to a subdomain fort.15 (adcprep)
   !> @param[in] iunit unit number of the open subdomain fort.15
   subroutine write_dg_control(iunit)
      implicit none
      integer, intent(in) :: iunit
      if (.not. found_dg_control_nml) return
      write (iunit, '(a)') '! -- Begin DG Control Namelist --'
      write (iunit, '(a,l1,a)') '&dgControl massCheck=', massCheck, ','
      write (iunit, '(a,i0,a)') '    traceNode=', traceNode, ','
      write (iunit, '(a,es25.16e3,a)') '    traceStart=', traceStart, ','
      write (iunit, '(a,es24.16,a)') '    limNoFlatTol=', limNoFlatTol, ' /'
      write (iunit, '(a)') '! -- End DG Control Namelist --'
   end subroutine write_dg_control

end module dg_control
