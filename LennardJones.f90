module precision
  use, intrinsic :: iso_fortran_env, only: pr => REAL64
end module precision


module LennardJones_settings
    use precision
    implicit none  

    ! Constants
    real(pr), parameter :: r  = 3.0_pr
    real(pr), parameter :: epsilon = 0.2_pr
    real(pr), parameter :: gradient_epsilon = -48.0_pr * epsilon

    real(pr), parameter :: pow_r_2     = r * r
    real(pr), parameter :: pow_r_4     = pow_r_2  * pow_r_2
    real(pr), parameter :: pow_r_6     = pow_r_4  * pow_r_2
    real(pr), parameter :: pow_r_8     = pow_r_4  * pow_r_4
    real(pr), parameter :: pow_r_12    = pow_r_6  * pow_r_6
    real(pr), parameter :: pow_r_14    = pow_r_12 * pow_r_2

    ! Arrays for the data (could probably be wrapped in a type)
    real(pr), allocatable, dimension(:) :: x
    real(pr), allocatable, dimension(:) :: y
    real(pr), allocatable, dimension(:) :: z

contains
    
    ! Allocate and fill data structure
    subroutine init_particles(filename, size) 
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

        end do
        
        close(fd)
    end subroutine init_particles

    ! Free allocated arrays 
    subroutine destroy_particles
        deallocate(x)
        deallocate(y)
        deallocate(z)
    end subroutine destroy_particles

    ! Analytic Gradient of elementary functions uij
    function gradient(size, x, y ,z) result(U_LJ)
        integer :: i, j, size
        
        real(pr), dimension(size), intent(in) :: x
        real(pr), dimension(size), intent(in) :: y
        real(pr), dimension(size), intent(in) :: z

        real(pr), dimension(size) :: fx
        real(pr), dimension(size) :: fy
        real(pr), dimension(size) :: fz
        
        real(pr) :: tmp_x,  tmp_y,  tmp_z,  &
                    tmp_fx, tmp_fy, tmp_fz, &
                    dist_x, dist_y, dist_z, &
                    grad_x, grad_y, grad_z

        real(pr) :: r_2, r_4,   &   ! Usefull computation terms 
                    r_8, r_14,  &   ! Analytical Gradient terms
                    r_6, r_12       ! Lennard Jones potential terms 

        real(pr) :: gradient_potential 
        real(pr) :: LJ_potential      
        real(pr) :: U_LJ             

        real(pr) :: sum_fx      = 0.0_pr
        real(pr) :: sum_fy      = 0.0_pr
        real(pr) :: sum_fz      = 0.0_pr
       
        fx = 0.0_pr
        fy = 0.0_pr
        fz = 0.0_pr

        grad_x = 0.0_pr
        grad_y = 0.0_pr
        grad_z = 0.0_pr
        
        gradient_potential = 0.0_pr
        LJ_potential = 0.0_pr
        U_LJ = 0.0_pr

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
                
                !if(r_2 == 0.0_pr) then 
                !    print *, "=============================================================="
                !    print *, "Warning: Considered particles are the same, skipping iteration"
                !    print *, "It would end on a division by 0"
                !    print *, "=============================================================="
                !    cycle
                !end if
                
                ! Distances to the power precised (might rename)
                
                r_4     = r_2   * r_2
                r_6     = r_4   * r_2         
                r_8     = r_4   * r_4
                r_12    = r_6   * r_6
                r_14    = r_12  * r_2
                 
                ! Lennard Jones term
                LJ_potential    = (pow_r_12 * (1.0_pr/r_12))  & 
                                - 2 * (pow_r_6  * (1.0_pr/ r_6))
              
                LJ_potential = epsilon * LJ_potential
                
                U_LJ = U_LJ + LJ_potential

                ! Gradient terms
                 gradient_potential  = (pow_r_14 * (1.0_pr/r_14))  & 
                                     - (pow_r_8  * (1.0_pr/ r_8))
                
                gradient_potential = gradient_epsilon * gradient_potential
                
                grad_x = gradient_potential * dist_x
                grad_y = gradient_potential * dist_y
                grad_z = gradient_potential * dist_z
                
                ! We could accumulate res here and in this case
                ! we would have 0.000000 every time
                ! if we do it as I did at the end of the loop
                ! as we are using floats operations are not 
                ! commutative so it doesnt work ^^

                ! accumulate the forces
                tmp_fx = tmp_fx + grad_x
                tmp_fy = tmp_fy + grad_y
                tmp_fz = tmp_fz + grad_z
              
                ! The force on j by i is the opposite of i by j
                ! Necessary stores I think
                fx(j) = fx(j) - grad_x
                fy(j) = fy(j) - grad_y
                fz(j) = fz(j) - grad_z
                
            end do
             
            sum_fx = sum_fx + tmp_fx
            sum_fy = sum_fy + tmp_fy
            sum_fz = sum_fz + tmp_fz
            
            fx(i) = fx(i) + tmp_fx
            fy(i) = fy(i) + tmp_fy
            fz(i) = fz(i) + tmp_fz
        end do

        U_LJ = 4 * U_LJ
        print *, "Sum of the forces on x axis", sum_fx
        print *, "Sum of the forces on y axis", sum_fy
        print *, "Sum of the forces on z axis", sum_fz
        print *, "Total sum of the forces    ", sum_fx + sum_fy + sum_fz
        print *, "Lennard Jones potential    ", U_LJ
    end function gradient

end module LennardJones_settings

!
program Lennard_Jones
    use LennardJones_settings
    implicit none

    real(pr) :: res
    
    character(len=100) :: filename
    character(len=100) :: size_str

    integer :: N_particles_local 
    integer :: N_particles_global = 1000
    
    integer :: t_1, t_2, t_elapsed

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
     
    ! Sim step loop ?
    call system_clock(count=t_1)
    res = gradient(N_particles_local, x, y, z)    
    call system_clock(count=t_2)
    t_elapsed = t_2 - t_1

    print *, t_elapsed, 'microseconds for sequential version'

    call destroy_particles

end program Lennard_Jones
