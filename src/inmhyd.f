      subroutine inmhyd(iz)
!***********************************************************************
!  Copyright, 2026,  The  Regents of the University of California.
!***********************************************************************
!D1  PURPOSE
!D1
!D1  Read mineral hydration/dehydration data.
!D1  Stage 0 (iz=0): Read input parameters
!D1  Stage 1 (iz=1): Initialize mineral inventories and state
!***********************************************************************

      use combi
      use comdi
      use commhyd
      use comdti
      use comai
      use comki
      implicit none

      integer iz, i
      real*8 temp_mass_fraction, solid_volume
      real*8 water_activity_init, psat, dpdt

      write(iout,*) 'INMHYD CALLED WITH iz = ', iz

      if (iz.eq.0) then
         macro = 'mhyd'
         imhyd = 1
c**** read mineral hydration data ****
c     Read: mineral_type, mass_fraction, k0, Ea
c     Use default thermodynamic parameters for epsomite-starkeyite
         narrays = 4
         itype(1) = 4  ! mineral_type (integer)
         itype(2) = 8  ! mass_fraction (real)
         itype(3) = 8  ! k0 (real)
         itype(4) = 8  ! Ea (real)
         default(1) = 1.
         default(2) = 0.
         default(3) = 1.0d-6
         default(4) = 80.0d0
         igroup = 1
         
c        Note: Store mass_fraction in params(:,2) temporarily
c        Store k0 in params(:,1), Ea in params(:,2) will be fixed below
         call initdata2 (inpt, ischk, n0, narrays, itype, 
     *        default, macroread(23), macro, igroup, ireturn,
     2        i4_1=mineral_type(1:n0),
     3        r8_1=mineral_params(1:n0,7),
     4        r8_2=mineral_params(1:n0,1),
     5        r8_3=mineral_params(1:n0,2))

         
         macroread(23) = .TRUE.
      else
c**** Initialize mineral state (iz=1) ****
         xi = 0.0d0
         xi_old = 0.0d0
         mineral_mass_initial = 0.0d0
         
         do i = 1, n0
            if (mineral_type(i) .eq. 1) then
c              Epsomite-starkeyite system
c              Set default thermodynamic parameters
               mineral_params(i,3) = 81.4d0    ! DGr0_298 (kJ/mol)
               mineral_params(i,4) = 202.7d0   ! DHr0_298 (kJ/mol)
               mineral_params(i,5) = 0.407d0   ! DSr0_298 (kJ/mol/K)
               mineral_params(i,6) = 0.15d0    ! DCp (kJ/mol/K)
               
c              Compute initial mineral mass from mass fraction
c              mineral_mass = mass_fraction * solid_volume * rock_density
c              where solid_volume = (1 - porosity) * control_volume
c              Note: mass_fraction stored temporarily in params(i,7)
               temp_mass_fraction = mineral_params(i,7)
               solid_volume = (1.0d0 - ps(i)) * sx1(i)
               
c              For rock properties, use appropriate rock density
c              Assuming rock density is encoded in the rock properties
c              Use a typical value for now - should be from rock macro
               mineral_mass_initial(i) = temp_mass_fraction * 
     &              solid_volume * 2165.0d0  ! typical rock density kg/m^3
            endif
         enddo

c        Initialize reaction state for consistency
         do i = 1, n0
            if (mineral_mass_initial(i) .gt. 0.0d0) then
c              Compute initial water activity
               call compute_water_activity(i, t(i), pho(i), s(i),
     &              ieos(i), water_activity_init)
               
c              Call mineral_reactions to set initial xi
c              Use very small timestep to avoid actual reaction
               call mineral_reactions(t(i), water_activity_init,
     &              mineral_type(i), mineral_mass_initial(i),
     &              xi_old(i), 1.0d-10, mineral_params(i,:),
     &              xi(i), temp_mass_fraction, solid_volume,
     &              dpdt, psat)
               
c              Store as old state
               xi_old(i) = xi(i)
            endif
         enddo

c        Output diagnostic information
         write(iout,*) 'MHYD INITIALIZATION COMPLETE'
         write(iout,*) 'Total reactive mineral inventory (kg): ',
     2         sum(mineral_mass_initial(1:n0))
         write(iout,*) 'Node 1 mineral_mass_initial: ', 
     2         mineral_mass_initial(1)
         write(iout,*) 'Node 1 xi_old: ', xi_old(1)

      endif

      return
      end

