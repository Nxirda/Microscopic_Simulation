module Simulation_Settings
    use Utils
    use IO_handler
    use Constants
    implicit none  

    ! Random number generator seed
    integer, allocatable :: seed(:)
    integer :: n_seed

    ! Number of particles in the system defined at runtime
    integer :: N_particles          ! Number of particles to consider
    integer :: N_df                 ! Numbers of degree of freedom (in periodic)
    
    ! Potential energy error on 1 molecule :
    real(pr) :: rho 
    real(pr) :: delta_U
    
    ! Arrays for the data (could probably be wrapped in a type)
    real(pr), allocatable, dimension(:) ::  x, y, z     ! positions
    real(pr), allocatable, dimension(:) :: fx,fy,fz     ! forces
    real(pr), allocatable, dimension(:) :: px,py,pz     ! angular momentum
     
contains
   
!===============================================================================
!                       Utils functions                                        !
!===============================================================================
    ! Allocate and fill data structure
    subroutine init_particles(filename, size) 
         character(len=*), intent(inout) :: filename
         integer, intent(in) :: size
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

        ! Initialize random seed
        call random_seed(size = n_seed)
        allocate(seed(n_seed))
        call random_seed(get=seed)

        allocate(x(N_particles)); allocate(fx(N_particles)); allocate(px(N_particles))
        allocate(y(N_particles)); allocate(fy(N_particles)); allocate(py(N_particles))
        allocate(z(N_particles)); allocate(fz(N_particles)); allocate(pz(N_particles))
        
        call parse_file(filename, N_particles, x, y, z)
        call init_kinetic
        call energy_error
    end subroutine init_particles

    ! Free allocated arrays 
    subroutine destroy_particles
        deallocate(x); deallocate(fx); deallocate(px)
        deallocate(y); deallocate(fy); deallocate(py)
        deallocate(z); deallocate(fz); deallocate(pz)
    end subroutine destroy_particles
   
    !
    subroutine kinetic_recalibration
        real(pr) :: RAPPORT
        real(pr) :: U_K, T !U_K : Kinetic energy, T : temperature 

        call kinetic(U_K, T)
        
        ! Rapport is computed so the angular momentum corresponds to T0
        RAPPORT = N_df * CONSTANT_R * T0/U_K
        RAPPORT = sqrt(RAPPORT)

        px = px * RAPPORT
        py = py * RAPPORT
        pz = pz * RAPPORT
    end subroutine kinetic_recalibration
    
    !
    subroutine init_kinetic
        integer :: i
        real(pr) :: c, s
        real(pr) :: sum_px, sum_py, sum_pz  !Angular momentum of the mass center
        real(pr) :: inv_size 
        real(pr) :: a, b

        inv_size = 1.0_pr/N_particles
        
        a = 1.0_pr; b = 0.5_pr

        ! Assign random angular momentum
        do i = 1, N_particles
            call random_number(c); call random_number(s)
            px(i) = sign(a, b - s)*c
            
            call random_number(c); call random_number(s)
            py(i) = sign(a, b - s)*c
            
            call random_number(c); call random_number(s)
            pz(i) = sign(a, b - s)*c
        end do

        call kinetic_recalibration
        
        sum_px = sum(px) * inv_size
        sum_py = sum(py) * inv_size
        sum_pz = sum(pz) * inv_size

        ! Correction based on Newton law of motion
        px = px - sum_px
        py = py - sum_py
        pz = pz - sum_pz 
        
        call kinetic_recalibration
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
    subroutine print_results(U_LJ, U_K, T)
        real(pr), intent(in) :: U_LJ, U_K, T
        real(pr) :: sum_fx, sum_fy, sum_fz,     &
                    sum_px, sum_py, sum_pz,     &
                    total_f, total_p
                                            
        sum_fx = sum(fx); sum_fy = sum(fy); sum_fz = sum(fz)
        sum_px = sum(px); sum_py = sum(py); sum_pz = sum(pz)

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
    ! 
    subroutine kinetic(U_K, T) 
        real(pr), intent(inout) :: U_K, T ! T is the temperature, U_K is in joules
        integer :: i
        real(pr) :: px_2, py_2, pz_2
        real(pr) :: TEMP_CONSTANT
        real(pr), parameter :: KINETIC_CONSTANT = &
                               1.0_pr/(2.0_pr * CONVERSION_FORCE)

        TEMP_CONSTANT = 1.0_pr/(N_df * CONSTANT_R)
        
        U_K = 0.0_pr
        T = 0.0_pr
        
        do i=1, N_particles
            px_2 = px(i) * px(i)
            py_2 = py(i) * py(i)
            pz_2 = pz(i) * pz(i)

            U_K = U_K + ((px_2 + py_2 + pz_2) * (1.0_pr/mass))
        end do

        U_K = KINETIC_CONSTANT * U_K
        T = TEMP_CONSTANT * U_K
    end subroutine kinetic
    
    !
    subroutine Berendsen_Thermostat
        real(pr) :: U_K, T, thermostat
        
        thermostat = gamma
        call kinetic(U_K, T)
        
        thermostat = thermostat * ((T0 * 1.0_pr/T) -1.0_pr)

        px = px + thermostat * px
        py = py + thermostat * py
        pz = pz + thermostat * pz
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
    function gradient_translation(off_x, off_y, off_z, cut_off_radius)  &
    result(U_LJ)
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
        
        U_LJ                = 0.0_pr
        
        do i = 1, N_particles
           
            tmp_x = x(i)
            tmp_y = y(i)
            tmp_z = z(i)

            tmp_fx = fx(i)
            tmp_fy = fy(i)
            tmp_fz = fz(i)
            
            do j = 1, N_particles

                dist_x = tmp_x - (x(j) + off_x) 
                dist_y = tmp_y - (y(j) + off_y) 
                dist_z = tmp_z - (z(j) + off_z) 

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
            
            fx(i) = tmp_fx
            fy(i) = tmp_fy
            fz(i) = tmp_fz
        end do
        
    end function gradient_translation
    
    ! Ensure for periodic conditions that the particles dont leave the box
    subroutine fix_coordinates
        integer :: i
        real(pr) :: tmp_x, tmp_y, tmp_z

        do i = 1, N_particles 
            tmp_x = x(i)
            tmp_y = y(i)
            tmp_z = z(i)
        
            x(i) = tmp_x - aint(tmp_x/L) * L
            y(i) = tmp_y - aint(tmp_y/L) * L
            z(i) = tmp_z - aint(tmp_z/L) * L
        end do
    end subroutine fix_coordinates
    
    !
    subroutine periodic_translate(cut_off_flag, U)
        real(pr), intent(out) :: U 
        integer :: i                 
        real(pr) :: off_x, off_y, off_z         ! Offsets in each direction
        
        logical :: cut_off_flag
        integer :: images                       ! Number of images to consider
        
        if(cut_off_flag) then
            call fix_coordinates
            images = N_sym
        else
            images = 1
        end if
        
        ! Set up forces to be 0
        fx  = 0.0_pr
        fy  = 0.0_pr
        fz  = 0.0_pr 
        U   = 0.0_pr

        do i = 1, images 
            off_x = translations(1, i)
            off_y = translations(2, i)
            off_z = translations(3, i)
            
            U = U + gradient_translation(off_x, off_y, off_z, cut_off_flag)
        end do
        
        U = LJ_const * U

    end subroutine periodic_translate

    !
    subroutine velocity_verlet(n_steps, m_steps, output_frequency, cut_off_flag)
        integer, intent(in) :: n_steps, m_steps, output_frequency
        logical, intent(in) :: cut_off_flag
        
        integer :: steps, i
        real(pr) :: U_K, T, U_LJ,       &
                    tmp_px, tmp_fx,     &
                    tmp_py, tmp_fy,     &
                    tmp_pz, tmp_fz

        steps = 0
        do while (steps < n_steps)
            
            ! Compute the forces F(t)
            call periodic_translate(cut_off_flag, U_LJ)
            
            do i = 1, N_particles
                tmp_px = px(i) !; tmp_fx = fx(i)
                tmp_py = py(i) !; tmp_fy = fy(i)
                tmp_pz = pz(i) !; tmp_fz = fz(i)

                ! Update for half the time step dt
                tmp_px = tmp_px - (1.0_pr/2.0_pr) * fx(i) * dt
                tmp_py = tmp_py - (1.0_pr/2.0_pr) * fy(i) * dt
                tmp_pz = tmp_pz - (1.0_pr/2.0_pr) * fz(i) * dt

                ! Update of the positions
                !tmp_fx = tmp_fx + tmp_px/mass * dt
                !tmp_fy = tmp_fy + tmp_py/mass * dt 
                !tmp_fz = tmp_fz + tmp_pz/mass * dt
                x(i) = x(i) + tmp_px/mass * dt
                y(i) = y(i) + tmp_py/mass * dt
                z(i) = z(i) + tmp_pz/mass * dt

                px(i) = tmp_px !; fx(i) = tmp_fx
                py(i) = tmp_px !; fy(i) = tmp_fy
                pz(i) = tmp_pz !; fz(i) = tmp_fz

            end do
            
            ! Constraints equations

            ! Update the forces (F(t+dt))
            call periodic_translate(cut_off_flag, U_LJ)

            do i = 1, N_particles
                tmp_px = px(i) !; tmp_fx = fx(i)
                tmp_py = py(i) !; tmp_fy = fy(i)
                tmp_pz = pz(i) !; tmp_fz = fz(i)

                ! Re update of the angular momentum
                tmp_px = tmp_px - (1.0_pr/2.0_pr) * fx(i) * dt
                tmp_py = tmp_py - (1.0_pr/2.0_pr) * fy(i) * dt
                tmp_pz = tmp_pz - (1.0_pr/2.0_pr) * fz(i) * dt
                
                px(i) = tmp_px; 
                py(i) = tmp_px; 
                pz(i) = tmp_pz; 
            end do
            
            ! Speed correction to take constraints into consideration

            if(modulo(steps, m_steps) == 0) then
                call Berendsen_Thermostat
            end if

            ! Total angular momentum and temperature
            call kinetic(U_K, T)
            
            if(modulo(steps, output_frequency) == 0) then 
                call output_pdb(N_particles, L, L, L, steps, x, y, z)
            end if

            steps = steps +1
        end do

        call print_results(U_LJ, U_K, T)
    end subroutine velocity_verlet

end module Simulation_Settings

! Main program
program Simulation
    use CL_Parser
    use IO_Handler
    use Simulation_Settings
    implicit none
         
    integer :: t_1, t_2, t_elapsed
    
    call parse_cl
        
    call init_particles(input_file, nb_particles)
    call init_output_file(output_file)
    
    if (verbose) then
        call print_infos(N_particles, input_file, output_file)
    end if
    
    call system_clock(count=t_1)

    call velocity_verlet(simulation_steps, thermostat_steps, output_frequency, cut_off_flag)
    
    call system_clock(count=t_2)
    t_elapsed = t_2 - t_1
    
    print *, t_elapsed, 'microseconds for sequential version'
    print *
    
    call destroy_particles
    call close_output
    
end program Simulation
