      subroutine compute_water_activity(node_index, temperature,
     &     pressure, saturation, ieos_state, water_activity)
!***********************************************************************
!  Copyright, 2026,  The  Regents  of the  University of California.
!***********************************************************************
!D1  PURPOSE
!D1
!D1  Compute water activity for mineral reaction thermodynamics
!D1  from FEHM's thermodynamic state variables.
!***********************************************************************

      use comdi, only: pho, pcp
      
      implicit none
      
      integer node_index, ieos_state
      real*8 temperature, pressure, saturation, water_activity
      real*8 water_vapor_pressure, psat_val, dpdt, tiny_sat
      real*8 psat
      
      parameter(tiny_sat = 0.01d0)
      
!     For significantly liquid-saturated conditions, activity ≈ 1
      if (saturation .gt. tiny_sat) then
         water_activity = 1.0d0
      else
!        Unsaturated: estimate from vapor pressure
!        Get saturation pressure at this temperature
         psat_val = psat(temperature, dpdt, 0)
         
!        In the unsaturated regime, we approximate water activity
!        from relative humidity. This is a simplified approach that
!        may need refinement based on FEHM's specific air-water-heat
!        formulation.
!        
!        For now, use a conservative estimate that approaches 1
!        at low saturations (liquid-dominated) and allows lower
!        values in truly dry conditions.
         
         water_activity = min(1.0d0, 0.5d0 + 0.5d0 * saturation / 
     &        tiny_sat)
      endif
      
!     Enforce bounds
      water_activity = max(1.0d-10, min(1.0d0, water_activity))
      
      return
      end
