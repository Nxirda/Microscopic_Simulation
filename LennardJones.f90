module precision
  use, intrinsic :: iso_fortran_env, only: pr => REAL64
end module precision

module LennardJones_settings
    use precision
    implicit none  

    ! Constants
    real(pr), parameter :: r  = 3.0_pr
    real(pr), parameter :: epsilon = 0.2_pr
    real(pr), parameter :: epsilon_forces = -48.0_pr * epsilon
    real(pr), parameter :: LJ_const = 4.0_pr
    real(pr), parameter :: pow_r_2  = r * r
    
    ! Cut off radius
    real(pr), parameter :: r_cut = 10.0_pr
    real(pr), parameter :: pow_r_cut_2 = r_cut * r_cut
    
    ! Potential energy error on 1 atome :
    ! Formula : delta U(Rc) = 16 * pi * rho * epsilon *(1/(9 * RC ^9) - 2/(3 * RC ^3)
    real(pr), parameter :: pi = acos(-1.0_pr) ! 2.0_pr*asin(1.0_pr) also works
    real(pr), parameter :: rho = 1.0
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
           -1,  1,  0           ], [dims, N_sym ]) * L


    ! Angular momentum & molecular dynamics
    real(pr), parameter :: dt = 0.0001_pr ! supposed to be 1 fs ?
    real(pr), parameter :: mass = 18
    real(pr), parameter :: CONSTANT_R = 0.00199
    real(pr), parameter :: CONVERSION_FORCE = 0.0001_pr * 4.186_pr
    real(pr), parameter :: ANGULAR_MOMENTUM_CONSTANT = 1.0_pr/(2.0_pr * CONVERSION_FORCE)
    real(pr), parameter :: T0 = 300.0_pr ! Initial temp in kelvin

    ! Arrays for the data (could probably be wrapped in a type)
    real(pr), allocatable, dimension(:) :: x
    real(pr), allocatable, dimension(:) :: y
    real(pr), allocatable, dimension(:) :: z
 
contains
    
    ! Allocate and fill data structure
    subroutine init_particles(filename, size) 
        use, intrinsic :: iso_fortran_env, only: stderr => error_unit, stdout => output_unit
        
        implicit none
        integer, intent(in) :: size
        character(len=*), intent(in) :: filename
        
        integer :: type
        real(pr) :: t1, t2, t3
       
        ! File infos related
        integer :: fd, i, io_stat

        allocate(x(size))
        allocate(y(size)) 
        allocate(z(size))
        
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
    end subroutine init_particles

    ! Free allocated arrays 
    subroutine destroy_particles
        deallocate(x)
        deallocate(y)
        deallocate(z)
    end subroutine destroy_particles
    
    ! simple helper function
    subroutine print_results(sum_fx, sum_fy, sum_fz, U_LJ)
        implicit none
        real(pr), intent(in) :: sum_fx, sum_fy, sum_fz, U_LJ
        print *, "============================================================="
        print *, "Sum of the forces on x axis", sum_fx
        print *, "Sum of the forces on y axis", sum_fy
        print *, "Sum of the forces on z axis", sum_fz
        print *, "Total sum of the forces    ", sum_fx + sum_fy + sum_fz
        print *, "Lennard Jones potential    ", U_LJ
        print *, "Potential energy error     ", delta_U
        print *, "============================================================="
    end subroutine print_results

    ! Analytic Gradient of elementary functions uij
    function gradient(size, x, y ,z) result(U_LJ)
        integer :: i, j, size
        real(pr) :: r_2                             ! Squared distance
        
        ! Give the size to the function for vecto
        real(pr), dimension(size), intent(in) :: x, y, z
        real(pr), dimension(size) :: fx, fy, fz
        
        real(pr) ::  tmp_x,  tmp_y,  tmp_z,     &
                    tmp_fx, tmp_fy, tmp_fz,     &
                    dist_x, dist_y, dist_z,     &
                    grad_x, grad_y, grad_z

        real(pr) :: U_LJ, gradient_potential              
        real(pr) :: potential_12, potential_6,  &   ! Terms for LJ term
                    potential_14, potential_8,  &   ! Terms for Gradient
                    potential_2                     ! Base value (memoize)
        
        ! Terms to sum the values up, not necessary for the computation
        real(pr) :: sum_fx 
        real(pr) :: sum_fy
        real(pr) :: sum_fz 
        
        ! Set up forces to be 0
        fx                  = 0.0_pr
        fy                  = 0.0_pr
        fz                  = 0.0_pr 
        U_LJ                = 0.0_pr
        gradient_potential  = 0.0_pr
    
        sum_fx = 0.0_pr
        sum_fy = 0.0_pr
        sum_fz = 0.0_pr

        do i = 1, size
           
            tmp_x = x(i)
            tmp_y = y(i)
            tmp_z = z(i)

            tmp_fx = fx(i)
            tmp_fy = fy(i)
            tmp_fz = fz(i)
            
            do j = i+1, size

                dist_x = tmp_x - x(j) 
                dist_y = tmp_y - y(j)
                dist_z = tmp_z - z(j)

                ! Compute squared distance between 2 particles
                r_2 = dist_x * dist_x   & 
                    + dist_y * dist_y   &
                    + dist_z * dist_z
                
                if(r_2 <= 0.0_pr) then 
                    print *, "=============================================================="
                    print *, "Warning: Considered particles are the same, skipping iteration"
                    print *, "It would end on a division by 0"
                    print *, "=============================================================="
                    cycle
                end if
                
                ! (r*/r_ij) to the power precised (might rename)
                potential_2     = pow_r_2 * (1.0_pr/r_2)
                potential_6     = potential_2   * potential_2 * potential_2
                potential_8     = potential_6   * potential_2
                potential_12    = potential_6   * potential_6
                potential_14    = potential_12  * potential_2

                ! Lennard Jones term | (epsilon *) have been factorized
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

                ! The force on j by i is the opposite of i by j
                fx(j) = fx(j) - grad_x
                fy(j) = fy(j) - grad_y
                fz(j) = fz(j) - grad_z
            end do
        
            fx(i) = tmp_fx
            fy(i) = tmp_fy
            fz(i) = tmp_fz

            sum_fx = sum_fx + tmp_fx
            sum_fy = sum_fy + tmp_fy
            sum_fz = sum_fz + tmp_fz
        end do
        
        ! Update by the factor 4 that we need in LJ term (Lab 3 formula)
        U_LJ = (LJ_const*epsilon) * U_LJ
       
        call print_results(sum_fx, sum_fy, sum_fz, U_LJ)
    end function gradient

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    
    !    
    subroutine kinetic(size, px, py, pz) 
        integer, intent(in) :: size
        real(pr),dimension(size), intent(in) :: px, py, pz
        real(pr) :: angular_momentum, T ! T is the temperature
        integer :: i
        integer :: Ndl

        Ndl = 3 * size -3
        angular_momentum = 0.0_pr

        do i=1, size
            angular_momentum = angular_momentum     &
                            + (px(i) * px(i)        &
                            +  py(i) * py(i)        &
                            *  pz(i) * pz(i))       &
                            * (1.0_pr/mass)
        end do

        angular_momentum = ANGULAR_MOMENTUM_CONSTANT * angular_momentum

        T = (1.0_pr/(Ndl * CONSTANT_R)) * angular_momentum
    end subroutine kinetic
    
    !
    subroutine init_kinetic(size, px, py ,pz)
        implicit none
        integer, intent(in) :: size
        real(pr), dimension(size), intent(inout) :: px, py ,pz
        real(pr) :: c, s
        integer :: i
        real(pr) :: sum_px, sum_py, sum_pz  !Angular momentum of the mass center
        real(pr) :: RAPPORT
        integer :: Ndl
        real(pr) :: inv_size 
        real(pr) :: KINETIC_INIT

        KINETIC_INIT = 0.0_pr
        Ndl = 3 * size -3
        inv_size = 1.0_pr/size
        ! random angular momentum
        do i = 1, size
                
        end do

        ! Correction term to correspond to T0
        RAPPORT = (Ndl * CONSTANT_R * T0)/KINETIC_INIT      
        do i=1, size
            px(i) = RAPPORT * px(i)
            sum_px = sum_px + px(i)

            py(i) = RAPPORT * py(i)
            sum_py = sum_py + py(i)

            pz(i) = RAPPORT * pz(i)
            sum_pz = sum_pz + pz(i)
        end do

        ! Correction based on Newton law of motion
        do i = 1, size
            px(i) = px(i) - sum_px * inv_size
            py(i) = py(i) - sum_py * inv_size
            pz(i) = pz(i) - sum_pz * inv_size 
        end do

        ! Re iteration so the angular momentum corresponds to T0
        RAPPORT = (Ndl * CONSTANT_R * T0)/KINETIC_INIT      
        do i=1, size
            px(i) = RAPPORT * px(i)
            sum_px = sum_px + px(i)

            py(i) = RAPPORT * py(i)
            sum_py = sum_py + py(i)

            pz(i) = RAPPORT * pz(i)
            sum_pz = sum_pz + pz(i)
        end do
    end subroutine init_kinetic 

    ! Analytic Gradient of elementary functions uij
    ! This version is using the wrap around method
    function gradient_test(size, x, y ,z) result(U_LJ)
        integer, intent(in) :: size
        integer :: i, j
        real(pr) :: r_2 ! Squared distance
        
        ! Give the size to the function for vecto
        real(pr), dimension(size), intent(in) :: x, y, z
        real(pr), dimension(size) :: fx, fy, fz
        
        real(pr) ::  tmp_x,  tmp_y,  tmp_z,     &
                    tmp_fx, tmp_fy, tmp_fz,     &
                    dist_x, dist_y, dist_z,     &
                    grad_x, grad_y, grad_z

        real(pr) :: U_LJ, gradient_potential              
        real(pr) :: potential_12, potential_6,  &   ! Terms for LJ term
                    potential_14, potential_8,  &   ! Terms for Gradient
                    potential_2                     ! Base value (memoize)
        
        ! Terms to sum the values up, not necessary for the computation
        real(pr) :: sum_fx 
        real(pr) :: sum_fy
        real(pr) :: sum_fz
        
        ! Set up forces to be 0
        fx                  = 0.0_pr
        fy                  = 0.0_pr
        fz                  = 0.0_pr 
        U_LJ                = 0.0_pr
        gradient_potential  = 0.0_pr
        
        ! Set sum to 0 
        sum_fx = 0.0_pr
        sum_fy = 0.0_pr
        sum_fz = 0.0_pr
        
        do i = 1, size
           
            tmp_x = x(i)
            tmp_y = y(i)
            tmp_z = z(i)

            tmp_fx = fx(i)
            tmp_fy = fy(i)
            tmp_fz = fz(i)
            
            do j = 1, size

                dist_x = tmp_x - x(j) ! -> normalize in the box
                dist_y = tmp_y - y(j) ! -> same
                dist_z = tmp_z - z(j) ! -> same

                dist_x = dist_x - nint(dist_x / L) * L
                dist_y = dist_y - nint(dist_y / L) * L
                dist_z = dist_z - nint(dist_z / L) * L
                
                ! Compute squared distance between 2 particles
                r_2 = dist_x * dist_x   & 
                    + dist_y * dist_y   &
                    + dist_z * dist_z
               
                if((r_2 <= 0.0_pr).OR.(r_2 > pow_r_cut_2)) then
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

                ! The force on j by i is the opposite of i by j
                ! We cannot do that here due to the fact we are 
                ! looking at images and not directly the j
                !fx(j) = fx(j) - grad_x
                !fy(j) = fy(j) - grad_y
                !fz(j) = fz(j) - grad_z
            end do
            
            fx(i) = tmp_fx
            fy(i) = tmp_fy
            fz(i) = tmp_fz

            sum_fx = sum_fx + tmp_fx
            sum_fy = sum_fy + tmp_fy
            sum_fz = sum_fz + tmp_fz
        end do
       
        U_LJ = ((LJ_const * epsilon)/2.0_pr) * U_LJ

        call print_results(sum_fx, sum_fy, sum_fz, U_LJ)
    end function gradient_test

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!    
    ! Analytic Gradient of elementary functions uij
    ! Naive but exhaustive version, made as a reference
    function gradient_translation(size, x, y ,z, off_x, off_y, off_z, &
                                  sum_fx, sum_fy, sum_fz, cut_off_radius) & 
    result(U_LJ)
        integer, intent(in) :: size
        logical, intent(in) :: cut_off_radius
        ! 
        real(pr), intent(in) :: off_x, off_y, off_z

        ! Terms to sum the values up, not necessary for the computation
        real(pr), intent(inout) :: sum_fx, sum_fy, sum_fz
        
        ! Give the size to the function for vecto
        real(pr), dimension(size), intent(in) :: x, y, z
        real(pr), dimension(size) :: fx, fy, fz
         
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
        
        do i = 1, size
           
            tmp_x = x(i)
            tmp_y = y(i)
            tmp_z = z(i)

            tmp_fx = fx(i)
            tmp_fy = fy(i)
            tmp_fz = fz(i)
            
            do j = 1, size

                dist_x = tmp_x - (x(j) + off_x) 
                dist_y = tmp_y - (y(j) + off_y) 
                dist_z = tmp_z - (z(j) + off_z) 

                ! Compute squared distance between 2 particles
                r_2 = dist_x * dist_x   & 
                    + dist_y * dist_y   &
                    + dist_z * dist_z
               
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

            sum_fx = sum_fx + tmp_fx
            sum_fy = sum_fy + tmp_fy
            sum_fz = sum_fz + tmp_fz
        end do 
    end function gradient_translation

    !
    subroutine periodic_translate(size, cut_off_flag)
        real(pr) :: U 
        integer, intent(in) :: size
        integer :: i_sym
        real(pr) :: off_x, off_y, off_z
        real(pr) :: sum_fx, sum_fy, sum_fz
        
        logical :: cut_off_flag
        integer :: images
        

        if(cut_off_flag) then
            images = N_sym
        else
            images = 1
        end if

        U = 0.0_pr
        sum_fx = 0.0_pr
        sum_fy = 0.0_pr
        sum_fz = 0.0_pr

        do i_sym = 1, images 
            
            off_x = translations(1, i_sym)
            off_y = translations(2, i_sym)
            off_z = translations(3, i_sym)
            
            U = U + gradient_translation(size,x,y,z, off_x, off_y, off_z, &
                                        sum_fx, sum_fy, sum_fz, cut_off_flag)

        end do
        
        U = ((LJ_const * epsilon)/2.0_pr) * U

        call print_results(sum_fx, sum_fy, sum_fz, U)
    end subroutine periodic_translate

end module LennardJones_settings

! Main program
program Lennard_Jones
    use LennardJones_settings
    implicit none

    real(pr) :: res 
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

    print *, "Naive version :"
    ! Sim step loop ?
    call system_clock(count=t_1)
    res = gradient(N_particles_local, x, y, z)    
    call system_clock(count=t_2)
    t_elapsed = t_2 - t_1
    print *, t_elapsed, 'microseconds for sequential version'
    print *

    print *, "Periodic with translation vectors :"
    print *, "Cut off radius and translation vectors deactivated"
    call system_clock(count=t_1)
    call periodic_translate(N_particles_local, .false.)
    call system_clock(count=t_2)
    t_elapsed = t_2 - t_1
    print *, t_elapsed, 'microseconds for sequential version'
    print *

    print *, "Periodic with translation vectors :"
    print *, "Cut off radius and translation vectors activated"
    call system_clock(count=t_1)
    call periodic_translate(N_particles_local, .true.)
    call system_clock(count=t_2)
    t_elapsed = t_2 - t_1
    print *, t_elapsed, 'microseconds for sequential version'
    print *

    print *, "Periodic with wrap around :"
    call system_clock(count=t_1)
    res =  gradient_test(N_particles_local, x, y, z)
    call system_clock(count=t_2)
    t_elapsed = t_2 - t_1
    print *, t_elapsed, 'microseconds for sequential version'
    print *

    call destroy_particles

end program Lennard_Jones
