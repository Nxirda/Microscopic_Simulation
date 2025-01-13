module Simulation_Settings
    use Utils
    use Vec3
    use IO_handler
    use Constants
    implicit none 

    ! Number of particles in the system defined at runtime
    integer :: N_particles          ! Number of particles to consider
    integer :: N_df                 ! Numbers of degree of freedom (in periodic)
    
    ! Potential energy error on 1 molecule 
    real(pr) :: rho 
    real(pr) :: delta_U
    
contains
   
!===============================================================================
!                       Utils functions                                        !
!=============================================================================== 
    
    ! Allocate and fill data structure
    subroutine init_particles(filename, size, r, f, p) 
         character(len=*), intent(inout) :: filename
         integer, intent(in) :: size
         type(Soa_Vec3), intent(inout) :: r, f, p 
         integer :: N_particles_global

        N_particles = size

        call init_input_file(filename)
        N_particles_global = count_lines(filename) -1 ! -1 because of header 

        if (N_particles > N_particles_global)  then
            write(stderr, '("Error: Invalid number of particles specified, reset to max particles available : ", i10, "")') N_particles_global
            N_particles = N_particles_global
        else if (N_particles < 0) then ! Handle parser base value
            N_particles = N_particles_global
        endif

        N_df = 3 * N_particles -3
 
        call create_Soa_Vec3(N_particles, r)
        call create_Soa_Vec3(N_particles, f)
        call create_Soa_Vec3(N_particles, p)

        call parse_file(filename, N_particles, r%x, r%y, r%z)
        call init_kinetic(p)
        call energy_error
    end subroutine init_particles

    ! Utility to destroy data structure 
    subroutine destroy_particles(positions, forces, momentums)
        type(Soa_Vec3), intent(inout) :: positions, forces, momentums 
        call destroy_Vec3(positions)
        call destroy_Vec3(forces)
        call destroy_Vec3(momentums)
    end subroutine destroy_particles
   
    ! Recalibrate momentums so they corresponds to base temperature
    subroutine kinetic_recalibration(momentum)
        type(Soa_Vec3), intent(inout) :: momentum
        real(pr) :: RAPPORT
        real(pr) :: U_K, T !U_K : Kinetic energy, T : temperature 

        call kinetic(momentum, U_K, T)
        
        ! Rapport is computed so the angular momentum corresponds to T0
        RAPPORT = N_df * CONSTANT_R * T0/U_K
        RAPPORT = sqrt(RAPPORT)

        momentum%x = momentum%x * RAPPORT
        momentum%y = momentum%y * RAPPORT
        momentum%z = momentum%z * RAPPORT
    end subroutine kinetic_recalibration
    
    ! Initialize and calibrates the first kinetic momentums
    subroutine init_kinetic(momentum)
        type(Soa_Vec3), intent(inout) :: momentum
        integer :: i
        real(pr) :: a, b, c, s
        real(pr) :: sum_px, sum_py, sum_pz  !Angular momentum of the mass center
        real(pr) :: inv_size 
        
        ! Random number generator seed
        integer, allocatable :: seed(:)
        integer :: n_seed

        ! Initialize random seed
        call random_seed(size = n_seed)
        allocate(seed(n_seed))
        call random_seed(get=seed)

        inv_size = 1.0_pr/momentum%size
        
        a = 1.0_pr; b = 0.5_pr

        ! Assign random angular momentum
        do i = 1, momentum%size
            call random_number(c); call random_number(s)
            momentum%x(i) = sign(a, b - s)*c
            
            call random_number(c); call random_number(s)
            momentum%y(i) = sign(a, b - s)*c
            
            call random_number(c); call random_number(s)
            momentum%z(i) = sign(a, b - s)*c
        end do

        call kinetic_recalibration(momentum)
        
        sum_px = sum(momentum%x) * inv_size
        sum_py = sum(momentum%y) * inv_size
        sum_pz = sum(momentum%z) * inv_size

        ! Correction based on Newton law of motion
        momentum%x = momentum%x - sum_px
        momentum%y = momentum%y - sum_py
        momentum%z = momentum%z - sum_pz 
        
        call kinetic_recalibration(momentum)

        deallocate(seed)
    end subroutine init_kinetic
    
    ! Energy error on one atom :
    ! Formula : delta U(Rc) = 16 * pi * rho * epsilon *(1/(9 * RC ^9) - 2/(3 * RC ^3)
    subroutine energy_error 
        rho = (N_particles * 1.0_pr) / ((L * 1.0_pr) ** 3)
        
        delta_U = 16.0_pr * pi * rho * epsilon  & 
                * (1.0_pr/ (9 * (r_cut ** 9))   &
                -  2.0_pr/ (3 * (r_cut ** 3)))   
    end subroutine energy_error

    ! simple helper function
    subroutine print_results(forces, momentum, U_LJ, U_K, T)
        type(Soa_Vec3), intent(in) :: forces, momentum
        real(pr), intent(in) :: U_LJ, U_K, T
        real(pr) :: sum_fx, sum_fy, sum_fz,     &
                    sum_px, sum_py, sum_pz,     &
                    total_f, total_p
                                            
        sum_fx = sum(forces%x); sum_fy = sum(forces%y); sum_fz = sum(forces%z)
        sum_px = sum(momentum%x); sum_py = sum(momentum%y); sum_pz = sum(momentum%z)

        total_f = sum_fx + sum_fy + sum_fz
        total_p = sum_px + sum_py + sum_pz

        print *, "============================================================="
        print *, "Density in the system      "  , rho
        print *, "Potential energy error     "  , delta_U
        print *
        print *, "Sum of the forces on x axis"  , sum_fx
        print *, "Sum of the forces on y axis"  , sum_fy
        print *, "Sum of the forces on z axis"  , sum_fz
        print *, "Total sum of the forces    "  , total_f
        print *, "Lennard Jones energy       "  , U_LJ
        print * 
        print *, "Kinetic energy sum on x axis  ", sum_px
        print *, "Kinetic energy sum on y axis  ", sum_py
        print *, "Kinetic energy sum on z axis  ", sum_pz
        print *, "Total sum of the kinetic      ", total_p
        print *, "Kinetic energy                ", U_K
        print *
        print *, "Sum of the energies        ", U_LJ + U_K
        print *, "System temperature         ", T
        print *, "============================================================="
    end subroutine print_results

!===============================================================================
!                       Simulation functions                                   !
!===============================================================================
    !Computes Energy and Temperature of the system for the kinetic part 
    subroutine kinetic(momentum, U_K, T) 
        type(Soa_Vec3), intent(in) :: momentum
        real(pr), intent(out) :: U_K, T ! T is the temperature, U_K is in joules
        integer :: i
        real(pr) :: px_2, py_2, pz_2
        real(pr) :: TEMP_CONSTANT
        real(pr), parameter :: KINETIC_CONSTANT = &
                               1.0_pr/(2.0_pr * CONVERSION_FORCE)

        TEMP_CONSTANT = 1.0_pr/(N_df * CONSTANT_R)
        
        U_K = 0.0_pr
        T = 0.0_pr
        
        do i=1, momentum%size
            px_2 = momentum%x(i) * momentum%x(i)
            py_2 = momentum%y(i) * momentum%y(i)
            pz_2 = momentum%z(i) * momentum%z(i)

            U_K = U_K + ((px_2 + py_2 + pz_2) * (1.0_pr/mass))
        end do

        U_K = KINETIC_CONSTANT * U_K
        T = TEMP_CONSTANT * U_K
    end subroutine kinetic
    
    ! Recalibrate temperatures
    subroutine Berendsen_Thermostat(momentum)
        type(Soa_Vec3), intent(inout) :: momentum
        real(pr) :: U_K, T, thermostat
        
        thermostat = gamma
        call kinetic(momentum, U_K, T)
        
        thermostat = thermostat * ((T0 * 1.0_pr/T) -1.0_pr)

        momentum%x = momentum%x + thermostat * momentum%x
        momentum%y = momentum%y + thermostat * momentum%y
        momentum%z = momentum%z + thermostat * momentum%z
    end subroutine Berendsen_Thermostat
    
    ! Function used so LJ term is still continuous & differentiable
    function P5_correction(x) result(P)
        real(pr), intent(in) :: x
        real(pr) :: P
        real(pr) :: tmp_r, tmp_r_2, tmp_r_3, tmp_r_4, tmp_r_5
        
        tmp_r = (x - r_min) * inv_max_min

        tmp_r_2 = tmp_r     * tmp_r
        tmp_r_3 = tmp_r_2   * tmp_r
        tmp_r_4 = tmp_r_2   * tmp_r_2
        tmp_r_5 = tmp_r_4   * tmp_r

        P = 1.0_pr - 10.0_pr * tmp_r_3 + 15.0_pr * tmp_r_4 - 6.0_pr * tmp_r_5
    end function

    ! Analytic Gradient of elementary functions uij
    ! Naive but exhaustive version, made as a reference
    function gradient_translation(positions, forces, off_x, off_y, off_z, cut_off_radius)  &
    result(U_LJ)
        type(Soa_Vec3), intent(in) :: positions
        type(Soa_Vec3), intent(inout) :: forces

        logical, intent(in) :: cut_off_radius
        real(pr), intent(in) :: off_x, off_y, off_z

        integer :: i, j
        real(pr) :: r_2 ! Squared distance

        real(pr) ::  tmp_x,  tmp_y,  tmp_z,     &
                    tmp_fx, tmp_fy, tmp_fz,     &
                    dist_x, dist_y, dist_z,     &
                    grad_x, grad_y, grad_z

        real(pr) :: U_LJ, gradient_potential              
        real(pr) :: potential_12, potential_6,  &   ! Terms for LJ term
                    potential_14, potential_8,  &   ! Terms for Gradient
                    potential_2                     ! Base value (memoize)

        real(pr) :: P5
        
        U_LJ = 0.0_pr
        
        do i = 1, positions%size
           
            tmp_x = positions%x(i)
            tmp_y = positions%y(i)
            tmp_z = positions%z(i)

            tmp_fx = forces%x(i)
            tmp_fy = forces%y(i)
            tmp_fz = forces%z(i)
            
            do j = 1, positions%size

                dist_x = tmp_x - (positions%x(j) + off_x) 
                dist_y = tmp_y - (positions%y(j) + off_y) 
                dist_z = tmp_z - (positions%z(j) + off_z) 

                ! Compute squared distance between 2 particles
                r_2 = dist_x * dist_x   & 
                    + dist_y * dist_y   &
                    + dist_z * dist_z
                
                if((r_2 <= 0.0_pr).OR.( &
                   (r_2 > pow_r_cut_2).AND.(cut_off_radius))) then
                    cycle
                end if

                ! dist / r_2 part for the gradient
                dist_x = dist_x * (1.0_pr / r_2)
                dist_y = dist_y * (1.0_pr / r_2)
                dist_z = dist_z * (1.0_pr / r_2)
                                
                ! (r*/r_ij) to the power precised (might rename)
                potential_2     = pow_r_2       * (1.0_pr/r_2)
                potential_6     = potential_2   * potential_2 * potential_2
                potential_8     = potential_6   * potential_2
                potential_12    = potential_6   * potential_6
                potential_14    = potential_12  * potential_2
              
                ! Ugly, to fix properly
                if((sqrt(r_2) < r_max) .AND. (sqrt(r_2) > r_min)) then 
                    P5 = P5_correction(sqrt(r_2))
                else
                    P5 = 1
                end if 

                ! Lennard Jones term
                U_LJ = U_LJ + ((potential_12 - 2.0_pr * potential_6) * P5)

                ! Gradient terms
                gradient_potential = potential_14 - potential_8 
                gradient_potential = epsilon_forces * gradient_potential
                
                grad_x = gradient_potential * dist_x
                grad_y = gradient_potential * dist_y 
                grad_z = gradient_potential * dist_z 
                    
                ! Accumulate the forces
                tmp_fx = tmp_fx + grad_x
                tmp_fy = tmp_fy + grad_y
                tmp_fz = tmp_fz + grad_z  
            end do
            
            forces%x(i) = tmp_fx
            forces%y(i) = tmp_fy
            forces%z(i) = tmp_fz
        end do
        
    end function gradient_translation
    
    ! Ensure for periodic conditions that the particles dont leave the box
    subroutine fix_coordinates(positions)
        type(Soa_Vec3), intent(inout) :: positions
        integer :: i
        real(pr) :: tmp_x, tmp_y, tmp_z

        do i = 1, N_particles 
            tmp_x = positions%x(i)
            tmp_y = positions%y(i)
            tmp_z = positions%z(i)
        
            positions%x(i) = tmp_x - aint(tmp_x/L) * L
            positions%y(i) = tmp_y - aint(tmp_y/L) * L
            positions%z(i) = tmp_z - aint(tmp_z/L) * L
        end do
    end subroutine fix_coordinates
    
    ! Function to take periodic images in consideration
    subroutine periodic_translate(positions, forces,cut_off_flag, U)
        type(Soa_Vec3), intent(inout) :: positions
        type(Soa_Vec3), intent(inout) :: forces
        real(pr), intent(out) :: U 
        integer :: i                 
        real(pr) :: off_x, off_y, off_z         ! Offsets in each direction
        
        logical :: cut_off_flag
        integer :: images                       ! Number of images to consider
        
        if(cut_off_flag) then
            call fix_coordinates(positions)
            images = N_sym
        else
            images = 1
        end if
        
        ! Set up forces to be 0
        forces%x  = 0.0_pr
        forces%y  = 0.0_pr
        forces%z  = 0.0_pr 
        U   = 0.0_pr

        do i = 1, images 
            off_x = translations(1, i)
            off_y = translations(2, i)
            off_z = translations(3, i)
            
            U = U + gradient_translation(positions, forces, off_x, off_y, &
                                        off_z, cut_off_flag)
        end do
        
        U = LJ_const * U

    end subroutine periodic_translate

    ! Actual simulation progression function (update positions etc)
    subroutine velocity_verlet(positions, forces, momentum, n_steps, m_steps, &
                                output_frequency, cut_off_flag)

        type(Soa_Vec3), intent(inout) :: positions, forces, momentum 
        integer, intent(in) :: n_steps, m_steps, output_frequency
        logical, intent(in) :: cut_off_flag
        
        integer :: steps, i
        real(pr) :: U_K, T, U_LJ,       &
                    tmp_px, tmp_py, tmp_pz

        real(pr), parameter :: half_dt = (1.0_pr/2.0_pr) * dt

        steps = 0
        do while (steps < n_steps)
            ! Compute the forces F(t)
            call periodic_translate(positions, forces, cut_off_flag, U_LJ)
            
            do i = 1, N_particles
                tmp_px = momentum%x(i) 
                tmp_py = momentum%y(i)
                tmp_pz = momentum%z(i) 

                ! Update kinetic momentum for half the time step dt
                tmp_px = tmp_px - half_dt * forces%x(i)
                tmp_py = tmp_py - half_dt * forces%y(i)
                tmp_pz = tmp_pz - half_dt * forces%z(i)

                ! Update of the positions
                positions%x(i) = positions%x(i) + tmp_px/mass * dt
                positions%y(i) = positions%y(i) + tmp_py/mass * dt
                positions%z(i) = positions%z(i) + tmp_pz/mass * dt

                momentum%x(i) = tmp_px 
                momentum%y(i) = tmp_px
                momentum%z(i) = tmp_pz
            end do
            
            ! Update the forces (F(t+dt))
            call periodic_translate(positions, forces, cut_off_flag, U_LJ)

            do i = 1, N_particles
                tmp_px = momentum%x(i) 
                tmp_py = momentum%y(i)
                tmp_pz = momentum%z(i)

                ! Re update of the angular momentum
                tmp_px = tmp_px - half_dt * forces%x(i)
                tmp_py = tmp_py - half_dt * forces%y(i)
                tmp_pz = tmp_pz - half_dt * forces%z(i)
                
                momentum%x(i) = tmp_px 
                momentum%y(i) = tmp_px 
                momentum%z(i) = tmp_pz 
            end do
            
            if(modulo(steps, m_steps) == 0) then
                call Berendsen_Thermostat(momentum)
            end if

            ! Total angular momentum and temperature
            call kinetic(momentum, U_K, T)
            
            if(modulo(steps, output_frequency) == 0) then 
                call output_pdb(positions%size, L, L, L, steps, &
                                positions%x, positions%y, positions%z)
            end if

            steps = steps +1
        end do

        call print_results(forces, momentum, U_LJ, U_K, T)
    end subroutine velocity_verlet

end module Simulation_Settings

! Main program
program Simulation
    use CL_Parser
    use IO_Handler
    use Simulation_Settings
    implicit none
         
    integer :: t_1, t_2, t_elapsed
    
    type(Soa_Vec3) :: positions, forces, momentums
    call parse_cl
    
    call init_particles(input_file, nb_particles, positions, forces, momentums)

    call init_output_file(output_file)
    
    if (verbose) then
        call print_infos(N_particles, input_file, output_file)
    end if
    
    call system_clock(count=t_1)

    call velocity_verlet(positions, forces, momentums, simulation_steps, thermostat_steps, output_frequency, cut_off_flag)
    
    call system_clock(count=t_2)
    t_elapsed = t_2 - t_1
    
    print *, t_elapsed, 'microseconds for sequential version'
    print *
    
    call destroy_particles(positions, forces, momentums)
    call close_output
end program Simulation
