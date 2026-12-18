      module commhyd
!           commhyd
!***********************************************************************
!  Copyright, 2004, 2026,  The  Regents of the University of California.
!  This program was prepared by the Regents of the University of 
!  California at Los Alamos National Laboratory (the University) under  
!  contract No. W-7405-ENG-36 with the U.S. Department of Energy (DOE). 
!  All rights in the program are reserved by the DOE and the University. 
!  Permission is granted to the public to copy and use this software 
!  without charge, provided that this Notice and any statement of 
!  authorship are reproduced on all copies. Neither the U.S. Government 
!  nor the University makes any warranty, express or implied, or 
!  assumes any liability or responsibility for the use of this software.
!**********************************************************************
!D1
!D1 PURPOSE
!D1
!D1 Include file containing passed parameters and pointers related to
!D1 the option for mineral hydration and dehydration reactions
!D1
!**********************************************************************
!D2
!D2 REVISION HISTORY
!D2
!D2 Initial implementation: 2026-12-18, Programmer: J. Ortiz
!D2
!**********************************************************************
!D4
!D4 GLOBAL OBJECTS
!D4
!D4 Global Variables
!D4
!D4   Identifier           Type     Description
!D4   
!D4   imhyd               INTEGER   Flag for mineral hydration module
!D4                                   0 = disabled, 1 = enabled
!D4   mineral_type(:)     INTEGER   Mineral reaction type per node
!D4                                   1 = epsomite->starkeyite
!D4   mineral_mass_initial(:) REAL*8  Initial reactive mineral mass (kg)
!D4   xi(:)               REAL*8    Conversion extent [0,1], current trial
!D4   xi_old(:)           REAL*8    Conversion extent at last accepted timestep
!D4   mineral_params(:,:) REAL*8    Thermodynamic/kinetic parameters
!D4                                   (1) = k0 (pre-exponential, 1/s)
!D4                                   (2) = Ea (activation energy, kJ/mol)
!D4                                   (3) = DGr0_298 (Gibbs energy, kJ/mol)
!D4                                   (4) = DHr0_298 (enthalpy, kJ/mol)
!D4                                   (5) = DSr0_298 (entropy, kJ/mol/K)
!D4                                   (6) = DCp (heat capacity change, kJ/mol/K)
!D4 
!**********************************************************************

      integer imhyd

!     ***** Mineral state variables *****
      integer, allocatable :: mineral_type(:)
      real*8, allocatable :: mineral_mass_initial(:)
      real*8, allocatable :: xi(:)
      real*8, allocatable :: xi_old(:)

!     ***** Thermodynamic and kinetic parameters *****
!     Allocate as mineral_params(n0, 7) where:
!     params(i,1) = k0 (pre-exponential factor, 1/s)
!     params(i,2) = Ea (activation energy, kJ/mol)
!     params(i,3) = DGr0_298 (standard Gibbs energy at 298K, kJ/mol)
!     params(i,4) = DHr0_298 (standard enthalpy at 298K, kJ/mol)
!     params(i,5) = DSr0_298 (standard entropy at 298K, kJ/mol/K)
!     params(i,6) = DCp (heat capacity change, kJ/mol/K)
!     params(i,7) = mass_fraction (temporary storage during input)
      real*8, allocatable :: mineral_params(:,:)

      end module commhyd
