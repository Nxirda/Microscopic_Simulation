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

    ! params : neighbor, forces, positions, momentums
    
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
    
    ! Energy error on one atom : that s constant and it shall be added to each atom
    ! it denotes the interactions with the particles outside the cut off radius
    ! as we know they are constant we can compute them once for all
    ! Formula : delta U(Rc) = 16 * pi * rho * epsilon *(1/(9 * RC ^9) - 2/(3 * RC ^3)
    subroutine energy_error 
        rho = N_particles / (Lx * Ly * Lz) 
        
        delta_U = 16.0_pr * pi * rho * epsilon  & 
                * (1.0_pr/ (9 * (r_max ** 9))   &
                -  2.0_pr/ (3 * (r_max ** 3)))   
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
        real(pr) :: r, r_2, r_3, r_4, r_5
        
        r = (x - r_min) * inv_max_min

        r_2 = r     * r
        r_3 = r_2   * r
        r_4 = r_2   * r_2
        r_5 = r_4   * r

        P = 1.0_pr - 10.0_pr * r_3 + 15.0_pr * r_4 - 6.0_pr * r_5
    end function

    
    ! Ensure for periodic conditions that the particles dont leave the box
    subroutine fix_coordinates(positions)
        type(Soa_Vec3), intent(inout) :: positions
        integer :: i
        real(pr) :: x, y, z

        do i = 1, N_particles 
            x = positions%x(i)
            y = positions%y(i)
            z = positions%z(i)
        
            positions%x(i) = x - aint(x/L) * L
            positions%y(i) = y - aint(y/L) * L
            positions%z(i) = z - aint(z/L) * L
        end do
    end subroutine fix_coordinates
    

    ! When we enter, r_cut shall be defined as r_cut + delta_r to build
    ! the right lists. R_cut is therefore r_long
    function verlet_lists_naive(positions) result(neighbor)
        type(Soa_Vec3), intent(in) :: positions
        real(pr) :: density 
        integer, allocatable, dimension(:,:) :: neighbor

        integer :: n_max_density
        real(pr) :: xj_loc, yj_loc, zj_loc, pos_x, pos_y, pos_z, rij_2, &
                    x_ij, y_ij, z_ij
        
        integer :: i, j, i_sym, mi, ni

        density = (N_particles) / (Lx  * Ly * Lz) 
        n_max_density = int(density * (4.0_pr) * pi * (r_cut ** 3)) * 2

        if(n_max_density < 1) then
            print *, "No particles in cut off radius"
            stop 1
        end if
        ! Globally this is density withing a sphere  

        allocate(neighbor(1:N_particles, 0:3*n_max_density))
        neighbor = 0

        do i=1, N_particles 
            ni = neighbor(i, 0)
            pos_x = positions%x(i)
            pos_y = positions%y(i)
            pos_z = positions%z(i)

            do j=i+1, N_particles
                do i_sym=1, N_sym 
                    xj_loc = positions%x(j) + translations(1, i_sym)
                    yj_loc = positions%y(j) + translations(2, i_sym)
                    zj_loc = positions%z(j) + translations(3, i_sym)
                    
                    x_ij = pos_x - xj_loc
                    y_ij = pos_y - yj_loc
                    z_ij = pos_z - zj_loc

                    rij_2 = (x_ij * x_ij) + &
                            (y_ij * y_ij) + &
                            (z_ij * z_ij)

                    if (rij_2 < pow_r_max_2 .AND. rij_2 > 0.0_pr) then
                        ni = ni+1; mi = 2*ni-1
                        neighbor(i, mi) = j
                        neighbor(i, mi+1) = i_sym
                    end if
                end do
            end do
            neighbor(i, 0) = ni ! Save actual number of neighbor for particle i
        end do
    end function verlet_lists_naive
    
    !
    recursive subroutine quick_sort_verlet_lists(distances, neighbor, first, last) 
        integer, intent(in) :: first,last
        real(pr), dimension(:), intent(inout) :: distances
        integer, dimension(:), intent(inout)  :: neighbor
        real(pr) :: tmp, x
        integer :: i, j, neigh_i, neigh_j, tmp_neigh

        x = distances((first + last) / 2)
        i = first; j = last
        do
            do while (distances(i) < x)
                i = i + 1
            end do

            do while (distances(j) > x)
                j = j - 1
            end do

            if(i >= j) exit
            ! swap distances
            tmp = distances(i); distances(i) = distances(j); distances(j) = tmp
            ! swap indexes
            neigh_i = 2*i-1; neigh_j = 2*j-1
            tmp_neigh = neighbor(neigh_i) 
            neighbor(neigh_i) = neighbor(neigh_j) 
            neighbor(neigh_j) = tmp_neigh

            ! swap symetric image index
            neigh_i = neigh_i + 1; neigh_j = neigh_j + 1
            tmp_neigh = neighbor(neigh_i) 
            neighbor(neigh_i) = neighbor(neigh_j) 
            neighbor(neigh_j) = tmp_neigh
            
            i = i + 1
            j = j - 1
        end do

        if(first < i-1) call quick_sort_verlet_lists(distances, neighbor, first, i-1)
        if(last > j+1)  call quick_sort_verlet_lists(distances, neighbor, j+1, last)
    end subroutine quick_sort_verlet_lists

    !
    subroutine sort_verlet_lists(positions, neighbor, limit_idx)
        type(Soa_Vec3), intent(in) :: positions
        integer, intent(inout), dimension(:,:) :: neighbor
        integer, intent(inout), dimension(:) :: limit_idx
 
        integer :: i, j,mi, ni, nj, i_sym, tmp_lim
        real(pr) :: tmp_x, tmp_y, tmp_z, &
                    dist_x, dist_y, dist_z

        real(pr), dimension(size(neighbor, 2))  :: x_loc, y_loc, z_loc
        real(pr), dimension(size(neighbor, 2)) :: dist_sq_sorted
        
        limit_idx = 0
        do i=1, N_particles
            ni = neighbor(i,1)
            mi = 2
            
            tmp_x = positions%x(i)
            tmp_y = positions%y(i)
            tmp_z = positions%z(i)
            tmp_lim = limit_idx(i)
            ! Load non contiguous part into contiguous arrays
            do j=1, ni
                nj      = neighbor(i, mi)
                i_sym   = neighbor(i, mi+1)
                mi = mi+2                
                dist_x = tmp_x - positions%x(nj) + translations(1, i_sym)
                dist_y = tmp_y - positions%y(nj) + translations(2, i_sym)
                dist_z = tmp_z - positions%z(nj) + translations(3, i_sym)
 
                dist_sq_sorted(j) = dist_x * dist_x &
                                    + dist_y * dist_y &
                                    + dist_z * dist_z

                if(dist_sq_sorted(j) < pow_r_min_2 ) then
                    tmp_lim = tmp_lim + 1
                end if
            end do
            limit_idx(i) = tmp_lim
            call quick_sort_verlet_lists(dist_sq_sorted, neighbor(i, 2:ni), 1, ni)
        end do
    end subroutine sort_verlet_lists
    
    !
    subroutine destroy_verlet_lists(neighbor)
        integer, allocatable, dimension(:,:) :: neighbor
        deallocate(neighbor)
    end subroutine destroy_verlet_lists
    
    !
    function lennard_jones(positions, forces, neighbor)  &
    result(U_LJ)
        type(Soa_Vec3), intent(in) :: positions
        type(Soa_Vec3), intent(inout) :: forces
        integer, dimension(:,:), intent(in) :: neighbor
        
        integer :: i, j, ni, nj, mi, i_sym
        real(pr) :: r_ij2, inv_rij2 ! Squared distance

        real(pr) ::  tmp_x,  tmp_y,  tmp_z,     &
                    tmp_fx, tmp_fy, tmp_fz,     &
                    dist_x, dist_y, dist_z,     &
                    grad_x, grad_y, grad_z

        real(pr) :: U_LJ, gradient_potential              
        real(pr) :: potential_12, potential_6,  &   ! Terms for LJ term
                    potential_14, potential_8,  &   ! Terms for Gradient
                    potential_2                     ! Base value (memoize)
        
        ! size of x_loc is then the max_neighbor we got previously
        real(pr), dimension(size(neighbor, 2)) :: x_loc, y_loc, z_loc
        real(pr), dimension(size(neighbor, 2)) :: fx_loc, fy_loc, fz_loc 
        
        ! Reset the forces
        forces%x  = 0.0_pr
        forces%y  = 0.0_pr
        forces%z  = 0.0_pr 
        
        ! Reset LJ term
        U_LJ = 0.0_pr
        
        ! we need thread_private x,y,z,fx,fy,fz
        !!$ OMP DO REDUCTION(+:U_LJ) 
        do i = 1, positions%size
            ni = neighbor(i,1)
            mi = 2

            ! Load non contiguous part into contiguous arrays
            do j=1, ni
                nj      = neighbor(i, mi)
                i_sym   = neighbor(i, mi+1)
                mi = mi+2 
                
                x_loc(j) = positions%x(nj) + translations(1, i_sym)
                y_loc(j) = positions%y(nj) + translations(2, i_sym)
                z_loc(j) = positions%z(nj) + translations(3, i_sym)
            end do
            
            ! Extract loop invariant
            tmp_x = positions%x(i); tmp_fx = forces%x(i)
            tmp_y = positions%y(i); tmp_fy = forces%y(i)
            tmp_z = positions%z(i); tmp_fz = forces%z(i)

            ! Computation loop on the contiguous arrays
            do j = 1, ni
                dist_x = tmp_x - x_loc(j) 
                dist_y = tmp_y - y_loc(j) 
                dist_z = tmp_z - z_loc(j) 
 
                r_ij2 = dist_x * dist_x &
                    + dist_y * dist_y &
                    + dist_z * dist_z

                inv_rij2 = 1.0_pr/r_ij2
                
                ! (r*/r_ij) to the power precised (might rename)
                potential_2     = pow_r_2       * inv_rij2
                potential_6     = potential_2   * potential_2 * potential_2
                potential_8     = potential_6   * potential_2
                potential_12    = potential_6   * potential_6
                potential_14    = potential_12  * potential_2 
                
                ! ULJ compute
                U_LJ = U_LJ + ((potential_12 - 2.0_pr * potential_6) + delta_U) 
                
                ! Gradient compute
                gradient_potential = potential_14 - potential_8 
                gradient_potential = epsilon_forces * gradient_potential
            
                grad_x = gradient_potential * (dist_x * inv_rij2)
                grad_y = gradient_potential * (dist_y * inv_rij2)
                grad_z = gradient_potential * (dist_z * inv_rij2)
                
                ! This is storing fx(i) and fx(j)
                tmp_fx = tmp_fx + grad_x;   fx_loc(j) = grad_x
                tmp_fy = tmp_fy + grad_y;   fy_loc(j) = grad_y
                tmp_fz = tmp_fz + grad_z;   fz_loc(j) = grad_z

            end do
            
            ! In order to make the above loop vectorize correctly
            mi=2
            do j=1, ni
                nj      = neighbor(i, mi)
                i_sym   = neighbor(i, mi+1)
                mi      = mi+2 
                
                forces%x(nj) = forces%x(nj) - fx_loc(j)
                forces%y(nj) = forces%y(nj) - fy_loc(j)
                forces%z(nj) = forces%z(nj) - fz_loc(j)
            end do

            ! stores of forces
            forces%x(i) = tmp_fx
            forces%y(i) = tmp_fy
            forces%z(i) = tmp_fz
        end do
        !!$ OMP END DO
        ! compute final LJ term for the current iteration
        ! the factor 2 is because we dont compute U_LJ (i -> j) and (j -> i)
        U_LJ = 2 * (LJ_const * U_LJ)
    end function lennard_jones
    
    ! This replica of the previous LJ function actually takes the P5 term into
    ! consideration for the point included between r_cut - delta_r and r_cut
    ! + delta_r
    function lennard_jones_sigmoid(positions, forces, neighbor)  &
    result(U_LJ)
        type(Soa_Vec3), intent(in) :: positions
        type(Soa_Vec3), intent(inout) :: forces
        integer, dimension(:,:), intent(in) :: neighbor
        
        integer :: i, j, ni, nj, mi, i_sym
        real(pr) :: r_ij2, inv_rij2, P5 ! Squared distance

        real(pr) ::  tmp_x,  tmp_y,  tmp_z,     &
                    tmp_fx, tmp_fy, tmp_fz,     &
                    dist_x, dist_y, dist_z,     &
                    grad_x, grad_y, grad_z

        real(pr) :: U_LJ, gradient_potential              
        real(pr) :: potential_12, potential_6,  &   ! Terms for LJ term
                    potential_14, potential_8,  &   ! Terms for Gradient
                    potential_2                     ! Base value (memoize)
        
        ! size of x_loc is then the max_neighbor we got previously
        real(pr), dimension(size(neighbor, 2)) :: x_loc, y_loc, z_loc
        real(pr), dimension(size(neighbor, 2)) :: fx_loc, fy_loc, fz_loc 
        
        ! Reset the forces
        forces%x  = 0.0_pr
        forces%y  = 0.0_pr
        forces%z  = 0.0_pr 
        
        ! Reset LJ term
        U_LJ = 0.0_pr

        ! we need thread_private x,y,z,fx,fy,fz
        do i = 1, positions%size
            ni = neighbor(i,1)
            mi = 2

            ! Load non contiguous part into contiguous arrays
            do j=1, ni
                nj      = neighbor(i, mi)
                i_sym   = neighbor(i, mi+1)
                mi = mi+2 
                
                x_loc(j) = positions%x(nj) + translations(1, i_sym)
                y_loc(j) = positions%y(nj) + translations(2, i_sym)
                z_loc(j) = positions%z(nj) + translations(3, i_sym)
            end do
            
            ! Extract loop invariant
            tmp_x = positions%x(i); tmp_fx = forces%x(i)
            tmp_y = positions%y(i); tmp_fy = forces%y(i)
            tmp_z = positions%z(i); tmp_fz = forces%z(i)

            ! Computation loop on the contiguous arrays
            do j = 1, ni
                dist_x = tmp_x - x_loc(j) 
                dist_y = tmp_y - y_loc(j) 
                dist_z = tmp_z - z_loc(j) 
 
                r_ij2 = dist_x * dist_x &
                    + dist_y * dist_y &
                    + dist_z * dist_z

                inv_rij2 = 1.0_pr/r_ij2
                
                ! (r*/r_ij) to the power precised (might rename)
                potential_2     = pow_r_2       * inv_rij2
                potential_6     = potential_2   * potential_2 * potential_2
                potential_8     = potential_6   * potential_2
                potential_12    = potential_6   * potential_6
                potential_14    = potential_12  * potential_2
                
                ! Maybe do two loops instead of branching ^^
                if((r_ij2 > pow_r_min_2) .AND. (r_ij2 < pow_r_max_2)) then
                    P5 = P5_correction(sqrt(r_ij2))
                else 
                    P5 = 1.0_pr;
                end if

                ! ULJ compute
                U_LJ = U_LJ + ((potential_12 - 2.0_pr * potential_6) * P5 + delta_U) 
                
                ! Gradient compute
                gradient_potential = potential_14 - potential_8 
                gradient_potential = epsilon_forces * gradient_potential
            
                grad_x = gradient_potential * (dist_x * inv_rij2)
                grad_y = gradient_potential * (dist_y * inv_rij2)
                grad_z = gradient_potential * (dist_z * inv_rij2)
                
                ! This is storing fx(i) and fx(j)
                tmp_fx = tmp_fx + grad_x;   fx_loc(j) = grad_x
                tmp_fy = tmp_fy + grad_y;   fy_loc(j) = grad_y
                tmp_fz = tmp_fz + grad_z;   fz_loc(j) = grad_z

            end do
            
            ! In order to make the above loop vectorize correctly
            mi=2
            do j=1, ni
                nj      = neighbor(i, mi)
                i_sym   = neighbor(i, mi+1)
                mi      = mi+2 
                
                forces%x(nj) = forces%x(nj) - fx_loc(j)
                forces%y(nj) = forces%y(nj) - fy_loc(j)
                forces%z(nj) = forces%z(nj) - fz_loc(j)
            end do

            ! stores of forces
            forces%x(i) = tmp_fx
            forces%y(i) = tmp_fy
            forces%z(i) = tmp_fz
        end do
        ! compute final LJ term for the current iteration
        ! the factor 2 is because we dont compute U_LJ (i -> j) and (j -> i)
        U_LJ = 2 * (LJ_const * U_LJ)
    end function lennard_jones_sigmoid
    
    ! This replica of the previous LJ function actually takes the P5 term into
    ! consideration for the point included between r_cut - delta_r and r_cut
    ! + delta_r and takes a sorted array as a param in order to avoid branching
    function lennard_jones_sorted(positions, forces, neighbor, limit_idx)  &
    result(U_LJ)
        type(Soa_Vec3), intent(in) :: positions
        type(Soa_Vec3), intent(inout) :: forces
        integer, dimension(:,:), intent(in) :: neighbor
        integer, dimension(:), intent(in) :: limit_idx
        
        integer :: i, j, ni, nj, mi, i_sym, lim_i
        real(pr) :: r_ij2, inv_rij2, P5 ! Squared distance

        real(pr) ::  tmp_x,  tmp_y,  tmp_z,     &
                    tmp_fx, tmp_fy, tmp_fz,     &
                    dist_x, dist_y, dist_z,     &
                    grad_x, grad_y, grad_z

        real(pr) :: U_LJ, gradient_potential              
        real(pr) :: potential_12, potential_6,  &   ! Terms for LJ term
                    potential_14, potential_8,  &   ! Terms for Gradient
                    potential_2                     ! Base value (memoize)
        
        ! size of x_loc is then the max_neighbor we got previously
        ! ie neighbor dim / 2 to take the space for sym images into
        ! account
        real(pr), dimension(size(neighbor, 2)/2) :: x_loc, y_loc, z_loc
        real(pr), dimension(size(neighbor, 2)/2) :: fx_loc, fy_loc, fz_loc 
        
        ! Reset the forces
        forces%x  = 0.0_pr
        forces%y  = 0.0_pr
        forces%z  = 0.0_pr 
        
        ! Reset LJ term
        U_LJ = 0.0_pr

        ! we need thread_private x,y,z,fx,fy,fz
        do i = 1, positions%size
            ni = neighbor(i,1)
            lim_i = limit_idx(i)
            mi = 2

            ! Load non contiguous part into contiguous arrays for points
            ! withing rc - dr
            do j=1, ni
                nj      = neighbor(i, mi)
                i_sym   = neighbor(i, mi+1)
                mi = mi+2 
                
                x_loc(j) = positions%x(nj) + translations(1, i_sym)
                y_loc(j) = positions%y(nj) + translations(2, i_sym)
                z_loc(j) = positions%z(nj) + translations(3, i_sym)
            end do
            
            ! Extract loop invariant
            tmp_x = positions%x(i); tmp_fx = forces%x(i)
            tmp_y = positions%y(i); tmp_fy = forces%y(i)
            tmp_z = positions%z(i); tmp_fz = forces%z(i)

            ! Computation loop on the contiguous arrays
            do j = 1, lim_i
                
                dist_x = tmp_x - x_loc(j)
                dist_y = tmp_y - y_loc(j)
                dist_z = tmp_z - z_loc(j)
                
                r_ij2 = dist_x * dist_x &
                        + dist_y * dist_y &
                        + dist_z * dist_z


                inv_rij2 = 1.0_pr/r_ij2
                
                ! (r*/r_ij) to the power precised (might rename)
                potential_2     = pow_r_2       * inv_rij2
                potential_6     = potential_2   * potential_2 * potential_2
                potential_8     = potential_6   * potential_2
                potential_12    = potential_6   * potential_6
                potential_14    = potential_12  * potential_2
                 
                ! ULJ compute
                U_LJ = U_LJ + ((potential_12 - 2.0_pr * potential_6) + delta_U) 
                
                ! Gradient compute
                gradient_potential = potential_14 - potential_8 
                gradient_potential = epsilon_forces * gradient_potential
            
                grad_x = gradient_potential * (dist_x * inv_rij2)
                grad_y = gradient_potential * (dist_y * inv_rij2)
                grad_z = gradient_potential * (dist_z * inv_rij2)
                
                ! This is storing fx(i) and fx(j)
                tmp_fx = tmp_fx + grad_x;   fx_loc(j) = grad_x
                tmp_fy = tmp_fy + grad_y;   fy_loc(j) = grad_y
                tmp_fz = tmp_fz + grad_z;   fz_loc(j) = grad_z

            end do

            ! Computation loop for the points between rc - dr and rc + dr
            do j = lim_i, ni

                dist_x = tmp_x - x_loc(j)
                dist_y = tmp_y - y_loc(j)
                dist_z = tmp_z - z_loc(j)
              
                r_ij2 = dist_x * dist_x &
                        + dist_y * dist_y &
                        + dist_z * dist_z
               
                inv_rij2 = 1.0_pr/r_ij2
                
                ! (r*/r_ij) to the power precised (might rename)
                potential_2     = pow_r_2       * inv_rij2
                potential_6     = potential_2   * potential_2 * potential_2
                potential_8     = potential_6   * potential_2
                potential_12    = potential_6   * potential_6
                potential_14    = potential_12  * potential_2
                
                P5 = P5_correction(sqrt(r_ij2))

                ! ULJ compute
                U_LJ = U_LJ + ((potential_12 - 2.0_pr * potential_6) * P5 + delta_U) 
                
                ! Gradient compute
                gradient_potential = potential_14 - potential_8 
                gradient_potential = epsilon_forces * gradient_potential
            
                grad_x = gradient_potential * (dist_x * inv_rij2)
                grad_y = gradient_potential * (dist_y * inv_rij2)
                grad_z = gradient_potential * (dist_z * inv_rij2)
                
                ! This is storing fx(i) and fx(j)
                tmp_fx = tmp_fx + grad_x;   fx_loc(j) = grad_x
                tmp_fy = tmp_fy + grad_y;   fy_loc(j) = grad_y
                tmp_fz = tmp_fz + grad_z;   fz_loc(j) = grad_z
            end do
            
            ! In order to make the above loop vectorize correctly
            mi=2
            do j=1, ni
                nj      = neighbor(i, mi)
                i_sym   = neighbor(i, mi+1)
                mi      = mi+2 
                
                forces%x(nj) = forces%x(nj) - fx_loc(j)
                forces%y(nj) = forces%y(nj) - fy_loc(j)
                forces%z(nj) = forces%z(nj) - fz_loc(j)
            end do

            ! stores of forces
            forces%x(i) = tmp_fx
            forces%y(i) = tmp_fy
            forces%z(i) = tmp_fz
        end do
        ! compute final LJ term for the current iteration
        ! the factor 2 is because we dont compute U_LJ (i -> j) and (j -> i)
        U_LJ = 2 * (LJ_const * U_LJ)
    end function lennard_jones_sorted

    ! Actual simulation progression function (update positions etc)
    ! we can do multiple time steps algorithm with strong interactions beeing
    ! the ones for lennard jones at cur_off_radius - delta_t and the weak ones
    ! beeing in the transition zone of the rc (between rc - delta_r and rc + delta_r)
    subroutine velocity_verlet(positions, forces, momentum, n_steps, m_steps, &
                                output_frequency)

        type(Soa_Vec3), intent(inout) :: positions, forces, momentum 
        integer, intent(in) :: n_steps, m_steps, output_frequency
        integer, allocatable, dimension(:,:) :: neighbor
        
        integer :: steps, i
        real(pr) :: U_K, T, U_LJ, tmp_px, tmp_py, tmp_pz

        real(pr), parameter :: half_dt = (1.0_pr/2.0_pr) * dt
        
        neighbor = verlet_lists_naive(positions)

        !call sort_verlet_lists(positions, neighbor)
        !stop

        steps = 0
        do while (steps < n_steps)
            ! Compute the forces F(t)
            U_LJ = lennard_jones(positions, forces, neighbor)
            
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
            U_LJ = lennard_jones(positions, forces, neighbor)
            
            do i = 1, N_particles
                ! Re update of the angular momentum
                momentum%x(i) = momentum%x(i) - half_dt * forces%x(i)
                momentum%y(i) = momentum%y(i) - half_dt * forces%y(i)
                momentum%z(i) = momentum%z(i) - half_dt * forces%z(i)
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

        call destroy_verlet_lists(neighbor)
    end subroutine velocity_verlet

    ! Actual simulation progression function (update positions etc)
    ! we can do multiple time steps algorithm with strong interactions beeing
    ! the ones for lennard jones at cur_off_radius - delta_t and the weak ones
    ! beeing in the transition zone of the rc (between rc - delta_r and rc + delta_r)
    subroutine velocity_verlet_sorted(positions, forces, momentum, n_steps, m_steps, &
                                output_frequency)

        type(Soa_Vec3), intent(inout) :: positions, forces, momentum 
        integer, intent(in) :: n_steps, m_steps, output_frequency
        integer, allocatable, dimension(:,:) :: neighbor
        integer, dimension(N_particles) :: limit_idx
        integer :: steps, i
        real(pr) :: U_K, T, U_LJ, tmp_px, tmp_py, tmp_pz

        real(pr), parameter :: half_dt = (1.0_pr/2.0_pr) * dt
        
        neighbor = verlet_lists_naive(positions)

        call sort_verlet_lists(positions, neighbor, limit_idx)
        
        steps = 0
        do while (steps < n_steps)
            ! Compute the forces F(t)
            !U_LJ = lennard_jones_sorted(positions, forces, neighbor, limit_idx)
            U_LJ = lennard_jones(positions, forces, neighbor)
            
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
            !U_LJ = lennard_jones_sorted(positions, forces, neighbor, limit_idx)
            U_LJ = lennard_jones(positions, forces, neighbor)
            do i = 1, N_particles
                ! Re update of the angular momentum
                momentum%x(i) = momentum%x(i) - half_dt * forces%x(i)
                momentum%y(i) = momentum%y(i) - half_dt * forces%y(i)
                momentum%z(i) = momentum%z(i) - half_dt * forces%z(i)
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

        call destroy_verlet_lists(neighbor)
    end subroutine velocity_verlet_sorted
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

    call velocity_verlet(positions, forces, momentums, simulation_steps, thermostat_steps, output_frequency)
    
    call system_clock(count=t_2)
    t_elapsed = t_2 - t_1
    
    print *, t_elapsed, 'microseconds for sequential version'
    print *

    call system_clock(count=t_1)

    call velocity_verlet_sorted(positions, forces, momentums, simulation_steps, thermostat_steps, output_frequency)
    
    call system_clock(count=t_2)
    t_elapsed = t_2 - t_1
    
    print *, t_elapsed, 'microseconds for sequential version'
    print *
    
    call destroy_particles(positions, forces, momentums)
    call close_output
end program Simulation
