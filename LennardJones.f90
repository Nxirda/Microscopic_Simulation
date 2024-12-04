module precision
  use, intrinsic :: iso_fortran_env, only: pr => REAL64
end module precision


module LennardJones_settings
    use precision
    implicit none  

    ! Constants
    real(pr), parameter :: r  = 3.0_pr
    real(pr), parameter :: epsilon = 0.2_pr
    real(pr), parameter :: gradient_epsilon = -48_pr * epsilon

    real(pr), parameter :: pow_r_2     = r * r
    real(pr), parameter :: pow_r_4     = pow_r_2  * pow_r_2
    real(pr), parameter :: pow_r_6     = pow_r_4  * pow_r_2
    real(pr), parameter :: pow_r_8     = pow_r_4  * pow_r_4
    real(pr), parameter :: pow_r_12    = pow_r_6  * pow_r_6
    real(pr), parameter :: pow_r_14    = pow_r_12 * pow_r_2

    ! Arrays for the data (could probably be wrapped in a type)
    real(pr), allocatable, dimension(:) :: x(:)
    real(pr), allocatable, dimension(:) :: y(:)
    real(pr), allocatable, dimension(:) :: z(:)
    
    real(pr), allocatable, dimension(:) :: fx(:)
    real(pr), allocatable, dimension(:) :: fy(:)
    real(pr), allocatable, dimension(:) :: fz(:)

contains
    
    ! Allocate and fill data structure
    subroutine init_particles(filename, size) 
        implicit none
        integer, intent(in) :: size
        character(len=*), intent(in) :: filename
        
        integer :: elem_per_line = 4
        
        integer :: type
        real(pr) :: t1, t2, t3
        
        integer :: fd
        integer :: i
        integer :: io_stat

        allocate(x(size))
        allocate(fx(size))

        allocate(y(size)) 
        allocate(fy(size))

        allocate(z(size))
        allocate(fz(size))

        open(newunit=fd, file=filename, status="old", iostat=io_stat, action="read")
        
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
            fx(i) = 0.0_pr
            fy(i) = 0.0_pr
            fz(i) = 0.0_pr

        end do
        
        close(fd)
    end subroutine init_particles

    ! Free allocated arrays 
    subroutine destroy_particles
        deallocate(x)
        deallocate(fx)

        deallocate(y)
        deallocate(fy)

        deallocate(z)
        deallocate(fz)
    end subroutine destroy_particles

    ! Analytic Gradient of elementary functions uij
    function gradient(size) result(i)
        integer :: i, j
        integer :: size

        real(pr) :: tmp_x, tmp_y, tmp_z,        &
                    tmp_fx, tmp_fy, tmp_fz,     &
                    dist_x, dist_y, dist_z

        real(pr) :: r_2, r_4, r_6, r_8, r_12, r_14

        real(pr) :: potential   = 0.0_pr
        real(pr) :: sum_fx      = 0.0_pr
        real(pr) :: sum_fy      = 0.0_pr
        real(pr) :: sum_fz      = 0.0_pr
        
        do i = 1, size
            tmp_x = x(i)
            tmp_y = y(i)
            tmp_z = z(i)

            do j = i+1, size

                dist_x = (tmp_x - x(j)) 
                dist_y = (tmp_y - y(j))
                dist_z = (tmp_z - z(j))

                r_2 = dist_x*dist_x & 
                    + dist_y*dist_y &
                    + dist_z*dist_z
                
                if(r_2 == 0.0_pr) then 
                    print *, "=============================================================="
                    print *, "Warning: Considered particles are the same, skipping iteration"
                    print *, "It would end on a division by 0"
                    print *, "=============================================================="
                    cycle
                end if

                r_4     = r_2 * r_2
                r_6     = r_4 * r_2         
                r_8     = r_4 * r_4
                r_12    = r_6 * r_6
                r_14    = r_12 * r_2
                
                potential = (pow_r_14 * (1.0_pr/r_14)) - (pow_r_8  * (1.0_pr/ r_8))
                
                ! Gradient on X axis
                tmp_fx = (gradient_epsilon * potential * dist_x)
                
                ! Gradient on Y axis
                tmp_fy = (gradient_epsilon * potential * dist_y)
                
                ! Gradient on Z axis
                tmp_fz = (gradient_epsilon * potential * dist_z)
                
                ! The force on j by i is the opposite of i by j
                fx(i) = fx(i) + tmp_fx
                fx(j) = fx(j) - tmp_fx

                fy(i) = fy(i) + tmp_fy
                fy(j) = fy(j) - tmp_fy

                fz(i) = fz(i) + tmp_fz
                fz(j) = fz(j) - tmp_fz
                
            end do
            
            sum_fx = sum_fx + fx(i) 
            sum_fy = sum_fy + fy(i) 
            sum_fz = sum_fz + fz(i) 
        end do
        
        print *, "Sum of the forces on x axis", sum_fx
        print *, "Sum of the forces on y axis", sum_fy
        print *, "Sum of the forces on z axis", sum_fz
        print *, "Total sum of the forces    ", sum_fx + sum_fy + sum_fz
    end function gradient

end module LennardJones_settings

!
program Lennard_Jones
    use LennardJones_settings
    implicit none

    integer :: size
    
    character(len=100) :: filename
    character(len=100) :: size_str

    integer :: N_particles_local 
    integer :: N_particles_global = 1000

    if (command_argument_count() /= 2) then
        print *, "Error : Invalid argument size."
        print *, "Usage is ./prog <n>"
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
        
    ! Sim step loop ?
    size = gradient(N_particles_local)    

    call destroy_particles

end program Lennard_Jones
