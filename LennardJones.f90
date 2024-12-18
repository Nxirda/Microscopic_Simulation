module precision
  use, intrinsic :: iso_fortran_env, only: pr => REAL64
end module precision

module LennardJones_settings
    use precision
    implicit none  

    ! Constants for Lennard Jones & forces
    real(pr), parameter :: r  = 3.0_pr
    real(pr), parameter :: pow_r_2  = r * r
    real(pr), parameter :: epsilon = 0.2_pr
    real(pr), parameter :: epsilon_forces = -48.0_pr * epsilon
    real(pr), parameter :: LJ_const = 4.0_pr
    
    ! Cut off radius
    real(pr), parameter :: r_cut = 10.0_pr
    real(pr), parameter :: pow_r_cut_2 = r_cut * r_cut
    
    ! Potential energy error on 1 molecule :
    ! Formula : delta U(Rc) = 16 * pi * rho * epsilon *(1/(9 * RC ^9) - 2/(3 * RC ^3)
    real(pr), parameter :: pi = acos(-1.0_pr) ! 2.0_pr*asin(1.0_pr) also works
    real(pr), parameter :: rho = 1.0_pr
    real(pr), parameter :: delta_U = 16.0_pr * pi * rho * epsilon   & 
                                    * (1.0_pr/ (9 * (r_cut ** 9))   &
                                    -  2.0_pr/ (3 * (r_cut ** 3)))   
    ! powers are ok here, computed at compile time normally
    
    ! Periodic conditions
    real(pr), parameter :: L = 42.0_pr  ! Size of the box for periodic cond
    integer, parameter :: N_sym = 27 ! Number of translation vectors (3D grid)
    integer, parameter :: dims = 3
    
    ! Translation vectors 
    ! See how to generate that at compile time without hard writing it because
    ! what a pain lol
    real(pr), parameter, dimension(dims, N_sym) :: translations &
    = reshape([ real(pr) ::     &
            0,  0,  0,          &
            0,  0,  1,          &
            0,  0, -1,          &   
            0,  1,  0,          &
            0, -1,  0,          &
            0,  1,  1,          &
            0,  1, -1,          &
            0, -1, -1,          &
            0, -1,  1,          &
            1,  0,  0,          &
            1,  0,  1,          &
            1,  0, -1,          &
            1,  1,  1,          &
            1,  1, -1,          &
            1, -1, -1,          &
            1, -1,  1,          &
            1, -1,  0,          &
            1,  1,  0,          &
           -1,  0,  0,          & 
           -1,  0,  1,          &
           -1,  0, -1,          &
           -1,  1,  1,          &
           -1,  1, -1,          &
           -1, -1, -1,          &
           -1, -1,  1,          &
           -1, -1,  0,          &
           -1,  1,  0           ], [dims, N_sym]) * L

    ! Angular momentum & molecular dynamics
    real(pr), parameter :: dt = 1.0e-15_pr      ! 1 femto seconds
    real(pr), parameter :: mass = 18.0_pr       ! 
    real(pr), parameter :: CONSTANT_R = 0.00199_pr
    real(pr), parameter :: CONVERSION_FORCE = 0.0001_pr * 4.186_pr
    real(pr), parameter :: T0 = 300.0_pr    ! Initial temp in kelvin 26.85°C
    real(pr), parameter :: gamma = 0.01_pr  ! Berendsen thermostat value
    
    ! Runtime parameters 
    ! Random number generator seed
    integer, allocatable :: seed(:)
    integer :: n_seed

    ! Number of particles in the system defined at runtime
    integer :: N_particles          ! Number of particles to consider
    integer :: N_df                 ! Numbers of degree of freedom (in periodic)

    ! Arrays for the data (could probably be wrapped in a type)
    real(pr), allocatable, dimension(:) ::  x, y, z     ! positions
    real(pr), allocatable, dimension(:) :: fx,fy,fz     ! forces
    real(pr), allocatable, dimension(:) :: px,py,pz     ! angular momentum
     
contains
    ! 
    subroutine parse_file(filename, size, x, y, z)
         use, intrinsic :: iso_fortran_env, only: stderr => error_unit, &
                                                  stdout => output_unit
        implicit none
        
        integer, intent(in) :: size 
        real(pr), dimension(size), intent(inout) :: x,y,z
        character(len=*), intent(in) :: filename
        integer :: type
        real(pr) :: t1, t2, t3
        ! File infos related
        integer :: fd, i, io_stat

        inquire (file=filename, iostat=io_stat)
        if (io_stat /= 0) then
            write (stderr, '("Error: input file ", a, " does not exist")') filename
            stop
        end if

        open(newunit=fd, file=filename, status="old", iostat=io_stat, action="read")
        if (io_stat /= 0) then
            write (stderr, '("Error: Could not open input file ", a, " permission denied")') filename
            stop
        end if

        ! Skip metadata
        read(fd, *, iostat=io_stat)
        if(io_stat /= 0) then
            print *, "Error : File didnt have metadata header"
            stop
        end if

        ! Parse actual content of the file
        do i = 1, size
            read(fd, *, iostat=io_stat) type, t1, t2, t3
            if(io_stat /= 0) then
                print *, "Error : Could not read requested number of lines from file."
                stop
            end if

            x(i) = t1
            y(i) = t2
            z(i) = t3
        end do 
        close(fd)
    end subroutine parse_file
    
    ! Allocate and fill data structure
    subroutine init_particles(filename, size) 
         character(len=*), intent(in) :: filename
         integer, intent(in) :: size

        ! Init the number of particles
        N_particles = size
        N_df = 3 * N_particles -3
        
        ! Initialize random seed
        call random_seed(size = n_seed)
        allocate(seed(n_seed))
        call random_seed(get=seed)

        allocate(x(size)); allocate(fx(size)); allocate(px(size))
        allocate(y(size)); allocate(fy(size)); allocate(py(size))
        allocate(z(size)); allocate(fz(size)); allocate(pz(size))
        
        call parse_file(filename, N_particles, x, y, z)
        call init_kinetic
    end subroutine init_particles

    ! Free allocated arrays 
    subroutine destroy_particles
        deallocate(x); deallocate(fx); deallocate(px)
        deallocate(y); deallocate(fy); deallocate(py)
        deallocate(z); deallocate(fz); deallocate(pz)
    end subroutine destroy_particles
    
    ! simple helper function
    subroutine print_results(U_LJ, U_K, T)
        implicit none
        
        real(pr), intent(in) :: U_LJ, U_K, T
        integer :: i
        real(pr) :: sum_fx, sum_fy, sum_fz,     &
                    sum_px, sum_py, sum_pz,     &
                    total_f, total_p
                                            
        sum_fx = 0.0_pr; sum_px = 0.0_pr
        sum_fy = 0.0_pr; sum_py = 0.0_pr
        sum_fz = 0.0_pr; sum_pz = 0.0_pr

        do i = 1, N_particles
            sum_fx = sum_fx + fx(i)
            sum_px = sum_px + px(i)

            sum_fy = sum_fy + fy(i)
            sum_py = sum_py + py(i)

            sum_fz = sum_fz + fz(i)
            sum_pz = sum_pz + pz(i)
        end do

        total_f = sum_fx + sum_fy + sum_fz
        total_p = sum_px + sum_py + sum_pz

        print *, "============================================================="
        print *, "Sum of the forces on x axis"  , sum_fx
        print *, "Sum of the forces on y axis"  , sum_fy
        print *, "Sum of the forces on z axis"  , sum_fz
        print *, "Total sum of the forces    "  , total_f
        print *, "Potential energy error     "  , delta_U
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

    ! Weird things are happening there 
    subroutine kinetic(U_K, T) 
        real(pr), intent(out) :: U_K, T ! T is the temperature, U_K is in joules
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
        real(pr) :: U_K, T
        
        call kinetic(U_K, T)

        T = (T0 * 1.0_pr/T) -1

        px = px + gamma * T
        py = py + gamma * T
        pz = pz + gamma * T
    end subroutine Berendsen_Thermostat
    
    !
    subroutine init_kinetic
        implicit none
        
        integer :: i
        real(pr) :: c, s
        real(pr) :: sum_px, sum_py, sum_pz  !Angular momentum of the mass center
        real(pr) :: RAPPORT
        real(pr) :: inv_size 
        real(pr) :: a, b
        real(pr) :: U_K, T  !U_K : Kinetic energy, T : temperature 

        inv_size = 1.0_pr/N_particles
        
        px = 0.0_pr
        py = 0.0_pr
        pz = 0.0_pr

        a = 1.0_pr
        b = 0.5_pr

        sum_px = 0.0_pr
        sum_py = 0.0_pr
        sum_pz = 0.0_pr

        ! Assign random angular momentum
        do i = 1, N_particles
            call random_number(c); call random_number(s)
            px(i) = sign(a, b -s)*c
            
            call random_number(c); call random_number(s)
            py(i) = sign(a, b -s)*c
            
            call random_number(c); call random_number(s)
            pz(i) = sign(a, b -s)*c
        end do

        call kinetic(U_K, T)
        ! Correction term to correspond to T0
        RAPPORT = N_df * CONSTANT_R * T0/U_K  
 
        do i=1, N_particles
            px(i) = RAPPORT * px(i)
            sum_px = sum_px + px(i)

            py(i) = RAPPORT * py(i)
            sum_py = sum_py + py(i)

            pz(i) = RAPPORT * pz(i)
            sum_pz = sum_pz + pz(i)
        end do
      
        sum_px = sum_px * inv_size
        sum_py = sum_py * inv_size
        sum_pz = sum_pz * inv_size
        
        ! Correction based on Newton law of motion
        do i = 1, N_particles
            px(i) = px(i) - sum_px
            py(i) = py(i) - sum_py
            pz(i) = pz(i) - sum_pz 
        end do
            
        call kinetic(U_K, T)
        ! Re iteration so the angular momentum corresponds to T0
        RAPPORT = N_df * CONSTANT_R * T0/U_K

        do i=1, N_particles
            px(i) = RAPPORT * px(i)
            py(i) = RAPPORT * py(i)
            pz(i) = RAPPORT * pz(i)
        end do      

        call kinetic(U_K, T)
    end subroutine init_kinetic 

    
    ! Analytic Gradient of elementary functions uij
    ! Naive but exhaustive version, made as a reference
    function gradient_translation(off_x, off_y, off_z, cut_off_radius)  &
    result(U_LJ)
        logical, intent(in) :: cut_off_radius
        ! 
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
        
        ! Set up forces to be 0
        fx                  = 0.0_pr
        fy                  = 0.0_pr
        fz                  = 0.0_pr 
        U_LJ                = 0.0_pr
        gradient_potential  = 0.0_pr
        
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
             
                ! dist / r_2 part for the gradient
                dist_x = dist_x * (1.0_pr / r_2)
                dist_y = dist_y * (1.0_pr / r_2)
                dist_z = dist_z * (1.0_pr / r_2)
                
                !print *, r_2, pow_r_cut_2
                if((r_2 <= 0.0_pr).OR.( &
                   (r_2 > pow_r_cut_2).AND.(cut_off_radius))) then
                    cycle
                end if
                
                ! (r*/r_ij) to the power precised (might rename)
                potential_2     = pow_r_2       * (1.0_pr/r_2)
                potential_6     = potential_2   * potential_2 * potential_2
                potential_8     = potential_6   * potential_2
                potential_12    = potential_6   * potential_6
                potential_14    = potential_12  * potential_2

                ! Lennard Jones term
                U_LJ = U_LJ + (potential_12 - 2.0_pr * potential_6)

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

    !
    subroutine periodic_translate(cut_off_flag, U)
        real(pr), intent(out) :: U 
        integer :: i_sym
        real(pr) :: off_x, off_y, off_z
        
        logical :: cut_off_flag
        integer :: images
        

        if(cut_off_flag) then
            images = N_sym
        else
            images = 1
        end if

        U = 0.0_pr

        do i_sym = 1, images 
            off_x = translations(1, i_sym)
            off_y = translations(2, i_sym)
            off_z = translations(3, i_sym)
            
            U = U + gradient_translation(off_x, off_y, off_z, cut_off_flag)
        end do
        
        U = ((LJ_const * epsilon)/2.0_pr) * U
    end subroutine periodic_translate

    !
    subroutine velocity_verlet
        real(pr) :: tmp_px, tmp_fx,     &
                    tmp_py, tmp_fy,     &
                    tmp_pz, tmp_fz
        real(pr) :: U_K, T, U_LJ
        integer :: i
        integer :: steps, n_steps, m_steps

        logical :: cut_off_flag
        cut_off_flag = .true.

        m_steps = 5
        n_steps = 10
        steps = 0
        do while (steps < n_steps)
            
            ! Compute the forces F(t)
            call periodic_translate(cut_off_flag, U_LJ)
            
            do i = 1, N_particles
                tmp_px = px(i); tmp_fx = fx(i)
                tmp_py = py(i); tmp_fy = fy(i)
                tmp_pz = pz(i); tmp_fz = fz(i)

                ! Update for half the time step dt
                tmp_px = tmp_px - (1.0_pr/2.0_pr) * tmp_fx * dt
                tmp_py = tmp_py - (1.0_pr/2.0_pr) * tmp_fy * dt
                tmp_pz = tmp_pz - (1.0_pr/2.0_pr) * tmp_fz * dt

                ! Update of the positions
                tmp_fx = tmp_fx + tmp_px/mass * dt
                tmp_fy = tmp_fy + tmp_py/mass * dt 
                tmp_fz = tmp_fz + tmp_pz/mass * dt

                px(i) = tmp_px; fx(i) = tmp_fx
                py(i) = tmp_px; fy(i) = tmp_fy
                pz(i) = tmp_pz; fz(i) = tmp_fz

            end do
            
            ! Update the forces (F(t+dt))
            call periodic_translate(cut_off_flag, U_LJ)

            do i = 1, N_particles
                tmp_px = px(i); tmp_fx = fx(i)
                tmp_py = py(i); tmp_fy = fy(i)
                tmp_pz = pz(i); tmp_fz = fz(i)

                ! Re update of the angular momentum
                tmp_px = tmp_px - (1.0_pr/2.0_pr) * tmp_fx * dt
                tmp_py = tmp_py - (1.0_pr/2.0_pr) * tmp_fy * dt
                tmp_pz = tmp_pz - (1.0_pr/2.0_pr) * tmp_fz * dt
                
                px(i) = tmp_px; 
                py(i) = tmp_px; 
                pz(i) = tmp_pz; 
            end do

            steps = steps +1

            ! Compute total energy U
            call periodic_translate(cut_off_flag, U_LJ)
            
            if(modulo(steps, m_steps) .EQ. 0) then
                call Berendsen_Thermostat
            end if

            ! Total angular momentum and temperature
            call kinetic(U_K, T)

            call print_results(U_LJ, U_K, T)
        end do
    end subroutine velocity_verlet

end module LennardJones_settings

! Main program
program Lennard_Jones
    use LennardJones_settings
    implicit none

    !real(pr) :: res 
    integer :: t_1, t_2, t_elapsed
    
    character(len=100) :: filename
    character(len=100) :: size_str

    integer :: N_particles_local 
    integer :: N_particles_global
    N_particles_global = 1000
    

    if (command_argument_count() /= 2) then
        print *, "Error : Invalid argument size."
        print *, "Usage is ./prog <config file> <n>"
        stop
    end if

    call get_command_argument(1, filename)
    call get_command_argument(2, size_str)

    read(size_str, *)  N_particles_local  
    
    if (N_particles_local > N_particles_global) then
        print *, "Error : to much particles required, <n> set to :", N_particles_global
        N_particles_local = N_particles_global
    endif
    
    call init_particles(trim(filename),  N_particles_local)
    
    call system_clock(count=t_1)

    call velocity_verlet
    
    call system_clock(count=t_2)
    t_elapsed = t_2 - t_1
    
    print *, t_elapsed, 'microseconds for sequential version'
    print *

    call destroy_particles

end program Lennard_Jones
