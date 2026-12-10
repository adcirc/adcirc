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
! but WITHOUT ANY WARRANTY without even the implied warranty of
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
! GNU General Public License for more details.
!
! You should have received a copy of the GNU Lesser General Public License
! along with this program.  If not, see <http://www.gnu.org/licenses/>.
!
!-------------------------------------------------------------------------------!
#include "logging_macros.h"
!-------------------------------------------------------------------------------!
!> @brief Ramp settings and ramp functions for the forcings
!>
!> The ramp settings from the NRAMP and DRAMP lines of the fort.15, the
!> ramp functions at the current time step, and rampsAt, which forms
!> them. The time stepping, the hot start, the cold start met forcing
!> and the sponge layer all take their ramps from rampsAt, so that they
!> agree. Other code reads the ramp option, the ramp functions and the
!> length of the flux settling period here but cannot change them.
!>
!> - NRAMP = 0: every ramp is 1.
!> - NRAMP > 1 with a flux settling period: every forcing but the
!>   external flux is 0 until 10 steps after the period ends, and ramps
!>   from there. The external flux ramps from the start.
!> - NRAMP = 8: the met ramp starts at DUnRampMete (days, measured like
!>   TimeLoc and not offset by the settling period) and is 0 before then.
!> - A ramp of zero length is 1 once its forcing is on.
!-------------------------------------------------------------------------------!
module mod_ramp
   implicit none
   private

   ! Settings, from the fort.15
   integer, public, protected :: NRamp = 0 !< Ramp option (NRAMP)
   real(8), public, protected :: DRamp = 1.d0 !< Ramp length (days) for forcings without their own
   real(8) :: DRampExtFlux = 1.d0 !< Ramp length (days), external flux boundaries
   real(8) :: DRampIntFlux = 1.d0 !< Ramp length (days), internal flux boundaries
   real(8) :: DRampElev = 1.d0 !< Ramp length (days), elevation boundaries
   real(8) :: DRampTip = 1.d0 !< Ramp length (days), tidal potential
   real(8) :: DRampMete = 1.d0 !< Ramp length (days), wind and atmospheric pressure
   real(8) :: DRampWRad = 1.d0 !< Ramp length (days), wave radiation stress
   real(8) :: DUnRampMete = 0.d0 !< Start of the met ramp (days), NRAMP = 8
   real(8) :: FluxSettlingTime = 0.d0 !< Flux settling period (days), NRAMP > 1
   integer, public, protected :: FluxSettlingIT = 0 !< Flux settling period (time steps)

   ! Ramp functions at the current time step
   real(8), public, protected :: Ramp = 0.d0 !< Forcings without their own ramp
   real(8), public, protected :: RampExtFlux = 0.d0 !< External flux boundaries
   real(8), public, protected :: RampIntFlux = 0.d0 !< Internal flux boundaries
   real(8), public, protected :: RampElev = 0.d0 !< Elevation boundaries
   real(8), public, protected :: RampTip = 0.d0 !< Tidal potential
   real(8), public, protected :: RampMete = 0.d0 !< Wind and atmospheric pressure
   real(8), public, protected :: RampWRad = 0.d0 !< Wave radiation stress

   !> The ramp functions at one time
   type, public :: t_ramps
      real(8) :: ramp !< Ramp: forcings without their own ramp
      real(8) :: extFlux !< RampExtFlux: external flux boundaries
      real(8) :: intFlux !< RampIntFlux: internal flux boundaries
      real(8) :: elev !< RampElev: elevation boundaries
      real(8) :: tip !< RampTip: tidal potential
      real(8) :: mete !< RampMete: wind and atmospheric pressure
      real(8) :: wrad !< RampWRad: wave radiation stress
   end type t_ramps

   public :: readRampOption, readRampLengths, setRampSettings, &
             setFluxSettlingSteps, rampsAt, updateRamps

contains

   !----------------------------------------------------------------------------
   !> @brief Read the NRAMP line of the fort.15 and echo it
   !>
   !> @param[in] inUnit   Unit the fort.15 is open on
   !> @param[in] echoUnit Unit of the echo (fort.16)
   !----------------------------------------------------------------------------
   subroutine readRampOption(inUnit, echoUnit)
      use mod_terminate, only: terminate, ADCIRC_EXIT_FAILURE
      use mod_logging, only: t_log_scope, init_log_scope
      implicit none
      integer, intent(in) :: inUnit
      integer, intent(in) :: echoUnit
      LOG_SCOPE_TRACED("readRampOption", RAMP_TRACING)

      ! jgf46.08 Change to the number of ramp functions that will be used.
      read (inUnit, *) NRamp
      if ((NRamp /= 0) .and. (NRamp > 8)) then
         call terminate(exit_code=ADCIRC_EXIT_FAILURE, &
                        message="Your selection of NRAMP (a UNIT 15 input parameter) is not an allowable value.")
      end if
      if (NRamp == 0) then
         write (echoUnit, '(/,5X,"NRAMP = ",I2,/,9X,"NO RAMP FUNCTION IS USED IN THE COMPUTATION")') NRamp
      else
         write (echoUnit, '(/,5X,"NRAMP = ",I2,/,9X,"HYPERBOLIC TANGENT RAMP(S) WILL BE APPLIED TO THE ",' &
                //'"FORCING FUNCTIONS")') NRamp
      end if

   end subroutine readRampOption

   !----------------------------------------------------------------------------
   !> @brief Read the DRAMP line of the fort.15 and echo it
   !>
   !> The fields on the line depend on NRAMP; the ramps it does not give
   !> take the length of DRAMP. Also sets the length of the flux settling
   !> period in time steps of DT.
   !>
   !> @param[in] inUnit   Unit the fort.15 is open on
   !> @param[in] echoUnit Unit of the echo (fort.16)
   !> @param[in] DT       Time step (seconds)
   !> @param[in] STATIM   Start time (days), for the echo of the ramp
   !----------------------------------------------------------------------------
   subroutine readRampLengths(inUnit, echoUnit, DT, STATIM)
      use mod_terminate, only: terminate, ADCIRC_EXIT_FAILURE
      use mod_logging, only: t_log_scope, init_log_scope
      implicit none
      integer, intent(in) :: inUnit
      integer, intent(in) :: echoUnit
      real(8), intent(in) :: DT
      real(8), intent(in) :: STATIM
      real(8) :: day
      real(8) :: rampVal
      LOG_SCOPE_TRACED("readRampLengths", RAMP_TRACING)

      ! jgf46.08 Add fine-grained ramp functions.
      ! jgf46.21 Add FluxSettlingTime for IBTYPE=52 to accomodate
      ! MS river during Katrina, split ramps for flux b.c.s into internal
      ! and external.
      FluxSettlingTime = 0.0d0
      DRamp = 1.0d0
      ! Corbitt 1203022: Added Zach's Fix for Assigning a Start Time to Mete Ramping
      DUnRampMete = 0.d0
      select case (NRamp)
      case (0, 1) ! Either no ramp, or same ramp for all forcings
         read (inUnit, *) DRamp
         DRampIntFlux = DRamp
         DRampExtFlux = DRamp
         DRampElev = DRamp
         DRampTip = DRamp
         DRampMete = DRamp
         DRampWRad = DRamp
      case (2) ! Ramp for external flux boundary conditions.
         read (inUnit, *) DRamp, DRampExtFlux, FluxSettlingTime
         DRampIntFlux = DRamp
         DRampElev = DRamp
         DRampTip = DRamp
         DRampMete = DRamp
         DRampWRad = DRamp
      case (3) ! Ramp for internal flux boundary conditions.
         read (inUnit, *) DRamp, DRampExtFlux, FluxSettlingTime, DRampIntFlux
         DRampElev = DRamp
         DRampTip = DRamp
         DRampMete = DRamp
         DRampWRad = DRamp
      case (4) ! Ramp for surface elevation specified boundary conditions.
         read (inUnit, *) DRamp, DRampExtFlux, FluxSettlingTime, DRampIntFlux, &
            DRampElev
         DRampTip = DRamp
         DRampMete = DRamp
         DRampWRad = DRamp
      case (5) ! Ramp for tidal potential
         read (inUnit, *) DRamp, DRampExtFlux, FluxSettlingTime, DRampIntFlux, &
            DRampElev, DRampTip
         DRampMete = DRamp
         DRampWRad = DRamp
      case (6) ! Ramp for wind and atmospheric pressure
         read (inUnit, *) DRamp, DRampExtFlux, FluxSettlingTime, DRampIntFlux, &
            DRampElev, DRampTip, DRampMete
         DRampWRad = DRamp
      case (7) ! Ramp for wave radiation stress
         read (inUnit, *) DRamp, DRampExtFlux, FluxSettlingTime, DRampIntFlux, &
            DRampElev, DRampTip, DRampMete, DRampWRad
      case (8) ! Start Time for Mete Ramping
         read (inUnit, *) DRamp, DRampExtFlux, FluxSettlingTime, DRampIntFlux, &
            DRampElev, DRampTip, DRampMete, DRampWRad, DUnRampMete
      case default
         call terminate(exit_code=ADCIRC_EXIT_FAILURE, &
                        message="Your selection of NRAMP (a UNIT 15 input parameter) is not a valid value.")
      end select

      if (NRamp /= 0) then
         write (echoUnit, '(/,5X,"VALUE FOR DRAMP USED IN RAMP EVALUATION =",F12.4,5X,"DAYS",/)') DRamp
         if (DRamp < 1.0d-6) then ! jgf49.44: cover the case where DRAMP is zero
            write (echoUnit, *) "WARNING: DRAMP=", DRamp, ". It will be rounded to zero."
            write (echoUnit, *) "All forcing and boundary conditions will be at full"
            write (echoUnit, *) "strength from the start of the simulation."
         else
            write (echoUnit, '(11X," DAYS OF SIMULATION",2X," TIME  ",6X,"  RAMP VALUE",/)')
            day = 0.0d0
            do
               rampVal = tanh(day*2.d0/DRamp)
               write (echoUnit, '(15X,F8.2,6X,F8.2,2X,F15.7)') day, day + STATIM, rampVal
               day = day + 0.5d0
               if (day >= DRamp*1.25d0) exit
            end do
         end if
      end if
      write (echoUnit, '(9X,"DRAMPExtFlux = ",F12.4,' &
             //'/,9X,"FluxSettlingTime = ",F12.4,' &
             //'/,9X,"DRampIntFLux = ",F12.4,' &
             //'/,9X,"DRampElev = ",F12.4,' &
             //'/,9X,"DRampTip = ",F12.4,' &
             //'/,9X,"DRampMete = ",F12.4,' &
             //'/,9X,"DRampWRad = ",F12.4,' &
             //'/,9X,"DUnRampMete = ",F12.4,/)') &
         DRampExtFlux, FluxSettlingTime, DRampIntFlux, &
         DRampElev, DRampTip, DRampMete, DRampWRad, DUnRampMete

      call setFluxSettlingSteps(DT)

   end subroutine readRampLengths

   !----------------------------------------------------------------------------
   !> @brief Set the ramp option and ramp length
   !>
   !> For adcprep, which reads the fort.15 itself and passes these on for
   !> the metadata of the netCDF output files.
   !>
   !> @param[in] NRampIn Ramp option (NRAMP)
   !> @param[in] DRampIn Ramp length (days)
   !----------------------------------------------------------------------------
   subroutine setRampSettings(NRampIn, DRampIn)
      use mod_logging, only: t_log_scope, init_log_scope
      implicit none
      integer, intent(in) :: NRampIn
      real(8), intent(in) :: DRampIn
      LOG_SCOPE_TRACED("setRampSettings", RAMP_TRACING)

      NRamp = NRampIn
      DRamp = DRampIn
   end subroutine setRampSettings

   !----------------------------------------------------------------------------
   !> @brief Set the length of the flux settling period in time steps of DT
   !>
   !> @param[in] DT Time step (seconds)
   !----------------------------------------------------------------------------
   subroutine setFluxSettlingSteps(DT)
      implicit none
      real(8), intent(in) :: DT
      FluxSettlingIT = int(FluxSettlingTime*86400.d0/DT)
   end subroutine setFluxSettlingSteps

   !----------------------------------------------------------------------------
   !> @brief Set the ramp functions of the current time step
   !>
   !> @param[in] IT                  Time step
   !> @param[in] TimeLoc             Time (seconds)
   !> @param[in] TimeLocFluxSettling Time since the flux settling period
   !>                                ended (seconds)
   !----------------------------------------------------------------------------
   subroutine updateRamps(IT, TimeLoc, TimeLocFluxSettling)
      implicit none
      integer, intent(in) :: IT
      real(8), intent(in) :: TimeLoc
      real(8), intent(in) :: TimeLocFluxSettling
      type(t_ramps) :: r

      r = rampsAt(IT, TimeLoc, TimeLocFluxSettling)
      Ramp = r%ramp
      RampExtFlux = r%extFlux
      RampIntFlux = r%intFlux
      RampElev = r%elev
      RampTip = r%tip
      RampMete = r%mete
      RampWRad = r%wrad

   end subroutine updateRamps

   !----------------------------------------------------------------------------
   !> @brief The ramp functions at time step IT and time TimeLoc
   !>
   !> @param[in] IT                  Time step
   !> @param[in] TimeLoc             Time (seconds)
   !> @param[in] TimeLocFluxSettling Time since the flux settling period
   !>                                ended (seconds)
   !> @return The ramp functions
   !----------------------------------------------------------------------------
   pure function rampsAt(IT, TimeLoc, TimeLocFluxSettling) result(r)
      implicit none
      integer, intent(in) :: IT
      real(8), intent(in) :: TimeLoc
      real(8), intent(in) :: TimeLocFluxSettling
      type(t_ramps) :: r
      logical :: settling
      real(8) :: tDays ! days since the ramps began

      if (NRamp == 0) then
         r = t_ramps(1.d0, 1.d0, 1.d0, 1.d0, 1.d0, 1.d0, 1.d0)
         return
      end if

      r%extFlux = rampValue(TimeLoc/86400.d0, DRampExtFlux)

      settling = (NRamp > 1) .and. (FluxSettlingIT > 0)
      if (settling .and. (IT < FluxSettlingIT + 10)) then
         r%ramp = 0.d0
         r%intFlux = 0.d0
         r%elev = 0.d0
         r%tip = 0.d0
         r%mete = 0.d0
         r%wrad = 0.d0
         return
      end if

      if (settling) then
         tDays = TimeLocFluxSettling/86400.d0
      else
         tDays = TimeLoc/86400.d0
      end if
      r%ramp = rampValue(tDays, DRamp)
      r%intFlux = rampValue(tDays, DRampIntFlux)
      r%elev = rampValue(tDays, DRampElev)
      r%tip = rampValue(tDays, DRampTip)
      r%wrad = rampValue(tDays, DRampWRad)
      if (NRamp == 8) then
         if (TimeLoc/86400.d0 < DUnRampMete) then
            r%mete = 0.d0
         else
            r%mete = rampValue(TimeLoc/86400.d0 - DUnRampMete, DRampMete)
         end if
      else
         r%mete = rampValue(tDays, DRampMete)
      end if

   end function rampsAt

   !----------------------------------------------------------------------------
   !> @brief The hyperbolic tangent ramp tDays into a ramp of LengthDays
   !>
   !> A ramp of zero length is 1, which also keeps the division safe.
   !>
   !> @param[in] tDays      Time into the ramp (days)
   !> @param[in] LengthDays Length of the ramp (days)
   !> @return The ramp value
   !----------------------------------------------------------------------------
   pure real(8) function rampValue(tDays, LengthDays)
      implicit none
      real(8), intent(in) :: tDays
      real(8), intent(in) :: LengthDays

      if (LengthDays < 1.0d-6) then
         rampValue = 1.d0
      else
         rampValue = tanh(2.d0*tDays/LengthDays)
      end if

   end function rampValue

end module mod_ramp
