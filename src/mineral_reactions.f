      subroutine mineral_reactions(temperature, water_activity,
     &     mineral_type_id, mineral_mass_total, xi_old_val, dt,
     &     params, xi_new_val, water_source, enthalpy_sink,
     &     dwater_dT, denthalpy_dT)
!***********************************************************************
!  Copyright, 2026,  The  Regents  of the  University of California.
!  This program was prepared by the Regents of the University of 
!  California at Los Alamos National Laboratory (the University) under  
!  contract No. W-7405-ENG-36 with the U.S. Department of Energy (DOE). 
!  All rights in the program are reserved by the DOE and the University. 
!  Permission is granted to the public to copy and use this software 
!  without charge, provided that this Notice and any statement of 
!  authorship are reproduced on all copies. Neither the U.S. Government 
!  nor the University makes any warranty, express or implied, or 
!  assumes any liability or responsibility for the use of this software.
!***********************************************************************
!D1  PURPOSE
!D1
!D1  This subroutine computes the energy/water source/sink terms
!D1  due to mineral hydration/dehydration reactions with explicit
!D1  thermodynamic driving forces and finite-rate kinetics.
!D1
!***********************************************************************
!D3  INTERFACES
!D3
!D3  Identifier         Type     Intent   Description
!D3  temperature        REAL*8   IN       Node temperature (°C)
!D3  water_activity     REAL*8   IN       Water thermodynamic activity
!D3  mineral_type_id    INTEGER  IN       Mineral reaction type (1=epsomite)
!D3  mineral_mass_total REAL*8   IN       Total reactive mineral mass (kg)
!D3  xi_old_val         REAL*8   IN       Previous conversion extent [0,1]
!D3  dt                 REAL*8   IN       Timestep duration (s)
!D3  params(6)          REAL*8   IN       Thermo/kinetic parameters
!D3  xi_new_val         REAL*8   OUT      Updated conversion extent [0,1]
!D3  water_source       REAL*8   OUT      Water mass source rate (kg/s)
!D3  enthalpy_sink      REAL*8   OUT      Energy consumption rate (MJ/s)
!D3  dwater_dT          REAL*8   OUT      Derivative dwater/dT
!D3  denthalpy_dT       REAL*8   OUT      Derivative denthalpy/dT
!***********************************************************************

      implicit none

!     Input arguments
      real*8 temperature, water_activity, mineral_mass_total
      real*8 xi_old_val, dt
      integer mineral_type_id
      real*8 params(6)

!     Output arguments
      real*8 xi_new_val, water_source, enthalpy_sink
      real*8 dwater_dT, denthalpy_dT

!     Local variables
      real*8 T_kelvin, R_gas, T_ref
      real*8 k0, Ea, DGr0_298, DHr0_298, DSr0_298, DCp
      real*8 DGr_T, DHr_T, DGr_total
      real*8 k_T, driving_factor, dxi_dt, dxi
      real*8 moles_mineral, water_per_mole_reaction
      real*8 MW_epsomite, stoich_water
      real*8 dDGr_dT, dDHr_dT, ddriving_dT, dk_dT
      real*8 ddxi_dt_dT, tiny_activity

!     Physical constants
      parameter(R_gas = 8.314d-3)      ! kJ/(mol·K)
      parameter(T_ref = 298.15d0)      ! K
      parameter(MW_epsomite = 0.246475d0)  ! kg/mol
      parameter(stoich_water = 3.0d0)  ! moles H2O per mole reaction
      parameter(tiny_activity = 1.0d-10)

!     Extract parameters
      k0 = params(1)
      Ea = params(2)
      DGr0_298 = params(3)
      DHr0_298 = params(4)
      DSr0_298 = params(5)
      DCp = params(6)

!     Convert temperature to Kelvin
      T_kelvin = temperature + 273.15d0

!     Compute temperature-dependent thermodynamics
      DHr_T = DHr0_298 + DCp * (T_kelvin - T_ref)
      DGr_T = DHr_T - T_kelvin * DSr0_298

!     Include water activity: ΔGr = ΔGr°(T) + 3RT ln(aw)
      water_activity = max(water_activity, tiny_activity)
      DGr_total = DGr_T + stoich_water * R_gas * T_kelvin * 
     &     dlog(water_activity)

!     Arrhenius rate constant: k(T) = k0 * exp(-Ea/RT)
      k_T = k0 * dexp(-Ea / (R_gas * T_kelvin))

!     Thermodynamic driving force (tanh for smooth transition)
      driving_factor = -dtanh(DGr_total / (R_gas * T_kelvin))

!     Reaction rate: dξ/dt = k(T) · (1-ξ) · f(ΔGr)
      dxi_dt = k_T * (1.0d0 - xi_old_val) * driving_factor

!     Update conversion extent
      dxi = dxi_dt * dt
      xi_new_val = xi_old_val + dxi
      xi_new_val = max(0.0d0, min(1.0d0, xi_new_val))
      dxi = xi_new_val - xi_old_val

!     Water source (kg/s): 3 mol H2O per mol epsomite
!     NOTE: Negative sign because FEHM convention is source < 0
      water_per_mole_reaction = stoich_water * 0.018015d0
      moles_mineral = mineral_mass_total / MW_epsomite
      water_source = -water_per_mole_reaction * moles_mineral * dxi / dt

!     Energy sink (MJ/s): ΔHr(T) × moles converted
      enthalpy_sink = DHr_T * moles_mineral * dxi / (dt * 1000.0d0)

!     Derivatives for Jacobian
      dDGr_dT = DCp - DSr0_298 + stoich_water * R_gas * 
     &     dlog(max(water_activity, tiny_activity))
      dDHr_dT = DCp
      ddriving_dT = -(1.0d0 - driving_factor**2) * dDGr_dT / 
     &     (R_gas * T_kelvin)
      dk_dT = k_T * Ea / (R_gas * T_kelvin**2)
      ddxi_dt_dT = dk_dT * (1.0d0 - xi_old_val) * driving_factor +
     &     k_T * (1.0d0 - xi_old_val) * ddriving_dT

      dwater_dT = -water_per_mole_reaction * moles_mineral * ddxi_dt_dT
      denthalpy_dT = (dDHr_dT * moles_mineral * dxi / dt + 
     &     DHr_T * moles_mineral * ddxi_dt_dT) / 1000.0d0

      return
      end
