module Simulation_Settings
    use Utils
    use Vec3
    use IO_handler
    use Constants
    use omp_lib

    implicit none 

    ! Number of particles in the system defined at runtime
    integer :: N_particles          ! Number of particles to consider
    integer :: N_df                 ! Numbers of degree of freedom (in periodic)
    
    ! Potential energy error on 1 molecule 
    real(pr) :: rho
    real(pr) :: delta_U

    private
    public :: N_particles, init_particles, destroy_particles, simulation_iterations

contains
   
!==============================================================================!
!                       Utils functions                                        !
!==============================================================================! 
    
    !> @brief Initializes the simulation system.
    !> 
    !> Takes the different structures, the number of particles
    !> and the .xyz file used to store particles and initializes the system
    !> by allocating the structures and setting the initial conditions
    !>
    !> @param[inout] filename The .xyz file where particles positions are, set to default path if none given
    !> @param[in] size The number of particles the system shall contain
    !> @param[inout] r The structure that will hold the positions (an SoA_Vec3)
    !> @param[inout] f The structure that will hold the forces (an SoA_Vec3)
    !> @param[inout] p The structure that will hold the kinetic momentums (an SoA_Vec3)
    !>
    !> @warning This is not production code, all input cases might not be handled
    !>
    subroutine init_particles(filename, size, r, f, p) 
         character(len=*), intent(inout) :: filename
         integer, intent(in) :: size
         type(Soa_Vec3), intent(inout) :: r, f, p 
         integer :: N_particles_global

        N_particles = size

        call init_input_file(filename)
        N_particles_global = count_lines(filename) -1 ! -1 because of header 

        if (N_particles_global < 1) then
            write(stderr, '("Error: input file ", a, " contains no particle records")') trim(filename)
            error stop 1
        end if

        if (N_particles > N_particles_global)  then
            write(stderr, '("Error: Invalid number of particles specified, reset to max particles available : ", i10, "")') &
                N_particles_global
            N_particles = N_particles_global
        else if (N_particles < 0) then ! Handle parser base value
            N_particles = N_particles_global
        endif

        N_df = 3 * N_particles -3
 
        call r%create(N_particles)
        call f%create(N_particles)
        call p%create(N_particles)

        call parse_file(filename, N_particles, r%x, r%y, r%z)
        call init_kinetic(p)
        call energy_error
    end subroutine init_particles
    
    !> @brief Deallocate and destroy the simulation system.
    !> 
    !> Takes the allocated struct and ensure they are correctly 
    !> destroyed at the end of the program if it has been called 
    !>
    !> @param[inout] r The structure that holds the positions (an SoA_Vec3)
    !> @param[inout] f The structure that holds the forces (an SoA_Vec3)
    !> @param[inout] p The structure that holds the kinetic momentums (an SoA_Vec3) 
    !>
    subroutine destroy_particles(r, f, p)
        type(Soa_Vec3), intent(inout) :: r, f, p
        call r%destroy()
        call f%destroy()
        call p%destroy()
    end subroutine destroy_particles
   
    !> @brief Recalibrates the system momentums and temperature
    !> 
    !> Takes the momentums struct and recalibrates them 
    !> in order to make them correspond to the desired target temperature
    !>
    !> @param[inout] momentum The structure that holds the kinetic momentums
    !>
    subroutine kinetic_recalibration(momentum)
        type(Soa_Vec3), intent(inout) :: momentum
        real(pr) :: scale_factor
        real(pr) :: U_K, T !U_K : Kinetic energy, T : temperature
        integer :: i
        call kinetic(momentum, U_K, T)

        ! Scale factor computed so the kinetic energy corresponds to T0
        scale_factor = N_df * CONSTANT_R * T0/U_K
        scale_factor = sqrt(scale_factor)

        !$omp parallel do
        do i=1, N_particles
            momentum%x(i) = momentum%x(i) * scale_factor
            momentum%y(i) = momentum%y(i) * scale_factor
            momentum%z(i) = momentum%z(i) * scale_factor
        end do
        !$omp end parallel do

    end subroutine kinetic_recalibration
    
    !> @brief Recalibrates the system momentums and temperature
    !> 
    !> Takes the momentums struct and recalibrates them 
    !> in order to make them correspond to the desired target temperature,
    !> this correction is based on the Newton law of motion
    !>
    !> @param[inout] momentum The structure that holds the kinetic momentums
    !>
    subroutine kinetic_recalibration_2(momentum)
        type(Soa_Vec3), intent(inout) :: momentum
        real(pr) :: sum_px, sum_py, sum_pz  !Angular momentum of the mass center
        integer :: i
        real(pr) :: inv_size 
        inv_size = 1.0_pr/N_particles 
        
        sum_px = 0.0_pr; sum_py = 0.0_pr; sum_pz = 0.0_pr
        
        !$omp parallel 

        !$omp do reduction(+:sum_px, sum_py, sum_pz) 
        do i=1, N_particles
            sum_px = sum_px + momentum%x(i) 
            sum_py = sum_py + momentum%y(i) 
            sum_pz = sum_pz + momentum%z(i) 
        end do
        !$omp end do
        
        !$omp single
            sum_px = sum_px * inv_size
            sum_py = sum_py * inv_size
            sum_pz = sum_pz * inv_size
        !$omp end single
        
        !$omp do
        do i=1, N_particles
            momentum%x(i) = momentum%x(i) - sum_px 
            momentum%y(i) = momentum%y(i) - sum_py
            momentum%z(i) = momentum%z(i) - sum_pz
        end do
        !$omp end do

        !$omp end parallel

    end subroutine kinetic_recalibration_2
     
    !> @brief Initializes the kinetic momentum of the system
    !> 
    !> Given a target temperature, this functions initializes the kinetic momentum
    !> accordingly so they correspond to the initial state
    !>
    !> @param[inout] momentum The structure that holds the kinetic momentums
    !>
    subroutine init_kinetic(momentum)
        type(Soa_Vec3), intent(inout) :: momentum
        real(pr), parameter :: a = 1.0_pr, b = 0.5_pr 
        
        integer :: i
        real(pr) :: c, s
        
        ! Random number generator seed
        integer, allocatable :: seed(:)
        integer :: n_seed
  
        !$omp parallel private(seed, n_seed, c, s)
        ! Initialize random seed
        call random_seed(size = n_seed)
        allocate(seed(n_seed))
        call random_seed(get=seed)
        
        ! Assign random angular momentum
        !$omp do
        do i = 1, size(momentum%x)
            call random_number(c); call random_number(s)
            momentum%x(i) = sign(a, b - s)*c
            
            call random_number(c); call random_number(s)
            momentum%y(i) = sign(a, b - s)*c
            
            call random_number(c); call random_number(s)
            momentum%z(i) = sign(a, b - s)*c
        end do
        !$omp end do
        
        deallocate(seed)
        !$omp end parallel
   
        call kinetic_recalibration(momentum)
        call kinetic_recalibration_2(momentum)
        call kinetic_recalibration(momentum)

    end subroutine init_kinetic 

    !> @brief Computes the energy error on one atom 
    !> 
    !> Denotes the interactions with the particles outside of the cut off
    !> radius. The formula to compute it is 
    !> delta U(Rc) = 16 * pi * rho * epsilon * (1/(9 * RC ^9) - 2/(3 * RC ^3) 
    !> As this term is constant for each particle it's possible to compute it 
    !> once and use it as a constant
    !>
    !> @note rho global variable is set to the density in the system
    !> @note delta_U global variable is set to the error computed
    !>
    subroutine energy_error 
        rho = N_particles / (Lx * Ly * Lz) 
        
        delta_U = 16.0_pr * pi * rho * epsilon  & 
                * (1.0_pr/ (9 * (r_max ** 9))   &
                -  2.0_pr/ (3 * (r_max ** 3)))   
    end subroutine energy_error

    !> @brief Simple print function to display informations 
    !> 
    !> Computes the sum of the forces and momentum and displays some 
    !> informations on the system
    !>
    subroutine print_results(forces, momentum, U_LJ, U_K, T)
        type(Soa_Vec3), intent(in) :: forces, momentum
        real(pr), intent(in) :: U_LJ, U_K, T

        real(pr) :: sum_fx, sum_fy, sum_fz,     &
                    sum_px, sum_py, sum_pz,     &
                    total_f, total_p, total_U
                                            
        sum_fx = sum(forces%x);   sum_fy = sum(forces%y);   sum_fz = sum(forces%z)
        sum_px = sum(momentum%x); sum_py = sum(momentum%y); sum_pz = sum(momentum%z)

        total_f = sum_fx + sum_fy + sum_fz
        total_p = sum_px + sum_py + sum_pz
        total_U = U_LJ + U_K
        
        write(stdout, '("=============================================================")')
        write(stdout, '("                  SIMULATION RESULTS                         ")')
        write(stdout, '("=============================================================")')
        write(stdout, '(A, I10)') "Number of particles           ", N_particles
        write(stdout, '(A, I10)') "Number of freedom degrees     ", N_df
        write(stdout, '(A, G0.10)') "Density of the system         ", rho
        write(stdout, '(A, G0.10)') "Potential energy error        ", delta_U
        write(stdout, '()')
        write(stdout, '(A, G0.10)') "Sum of the forces on x axis   ", sum_fx
        write(stdout, '(A, G0.10)') "Sum of the forces on y axis   ", sum_fy
        write(stdout, '(A, G0.10)') "Sum of the forces on z axis   ", sum_fz
        write(stdout, '(A, G0.10)') "Total sum of the forces       ", total_f
        write(stdout, '(A, G0.10)') "Lennard Jones energy          ", U_LJ
        write(stdout, '()')
        write(stdout, '(A, G0.10)') "Kinetic energy sum on x axis  ", sum_px
        write(stdout, '(A, G0.10)') "Kinetic energy sum on y axis  ", sum_py
        write(stdout, '(A, G0.10)') "Kinetic energy sum on z axis  ", sum_pz
        write(stdout, '(A, G0.10)') "Total sum of the kinetic      ", total_p
        write(stdout, '(A, G0.10)') "Kinetic energy                ", U_K
        write(stdout, '()')
        write(stdout, '(A, G0.10)') "Sum of the energies           ", total_U
        write(stdout, '(A, G0.10)') "System temperature            ", T
        write(stdout, '("=============================================================")')
    end subroutine print_results

!==============================================================================!
!                       Simulation functions                                   !
!==============================================================================!
    
    !> @brief Computes the temperature and kinetic energy of the system
    !> 
    !> Computes the temperature and kinetic energy based on the 
    !> kinetic momentums of the system
    !>
    !> @param[in] momentum Thme kinetic momentum of the system (a SoA_Vec3)
    !> @param[out] U_K The kinetic energy of the system at a given instant
    !> @param[out] T   The temperature of the system at a given instant
    !> 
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
        T   = 0.0_pr
        
        !$omp parallel do reduction(+:U_K) private(px_2, py_2, pz_2)
        do i=1, size(momentum%x)
            px_2 = momentum%x(i) * momentum%x(i)
            py_2 = momentum%y(i) * momentum%y(i)
            pz_2 = momentum%z(i) * momentum%z(i)
            U_K = U_K + (px_2 + py_2 + pz_2)
        end do
        !$omp end parallel do

        U_K = KINETIC_CONSTANT * U_K * (1.0_pr / mass)
        T = TEMP_CONSTANT * U_K
    end subroutine kinetic
    
    !> @brief Recalibrates the temperature 
    !> 
    !> This recalibrates the kinetic momentums based on the Berendsen 
    !> thermostat equation
    !>
    !> @param[in] momentum The kinetic momentum of the system (a SoA_Vec3)
    !> 
    subroutine Berendsen_Thermostat(momentum)
        type(Soa_Vec3), intent(inout) :: momentum
        real(pr) :: U_K, T, thermostat
        integer :: i 
        call kinetic(momentum, U_K, T)
        
        thermostat = gamma * ((T0 * (1.0_pr/T)) -1.0_pr)
        
        !$omp parallel do
        do i=1, N_particles
            momentum%x(i) = momentum%x(i) + thermostat * momentum%x(i)
            momentum%y(i) = momentum%y(i) + thermostat * momentum%y(i)
            momentum%z(i) = momentum%z(i) + thermostat * momentum%z(i) 
        end do
        !$omp end parallel do

    end subroutine Berendsen_Thermostat
     
    !> @brief Sigmoid function of the Lennard Jones term
    !> 
    !> Used to make the Lennard Jones term still continuous
    !> and differentiable even after applying the cut off radius
    !>
    !> @param[in] x The value on which to apply the sigmoid correction
    !> @param[out] P, P_deriv Reals that represents the sigmoid correction for a given distance
    !>
    pure subroutine P5_correction(r, P, P_deriv)
        real(pr), intent(in) :: r
        real(pr), intent(out) :: P, P_deriv
        real(pr) :: r_1, r_2, r_3, r_4, r_5
        
        r_1 = (r - r_min) * inv_max_min
        r_2 = r_1   * r_1
        r_3 = r_2   * r_1
        r_4 = r_2   * r_2
        r_5 = r_4   * r_1

        P       = 1.0_pr - 10.0_pr * r_3 + 15.0_pr * r_4 - 6.0_pr * r_5
        P_deriv = - (30.0_pr * inv_max_min) * r_2 + (60.0_pr * inv_max_min) * r_3 &
                  - (30.0_pr * inv_max_min) * r_4 
    end subroutine 

    !> @brief Corrects the positions in the PBC box
    !> 
    !> Used to fix the coordinates of the points in the simulation
    !> so they never leave the main box that will be replicated via the Periodic
    !> Boundary Conditions (still physically correct)
    !>
    !> @param[inout] positions The positions of the particles of the system (a Soa_Vec3)
    !> 
    subroutine fix_coordinates(positions)
        type(Soa_Vec3), intent(inout) :: positions
        integer :: i
        
        real(pr), parameter :: half_Lx = Lx/2.0_pr 
        real(pr), parameter :: half_Ly = Ly/2.0_pr 
        real(pr), parameter :: half_Lz = Lz/2.0_pr 
        
        !$omp parallel do  
        do i = 1, N_particles 
            positions%x(i) = positions%x(i) - aint(positions%x(i)/half_Lx) * Lx
            positions%y(i) = positions%y(i) - aint(positions%y(i)/half_Ly) * Ly
            positions%z(i) = positions%z(i) - aint(positions%z(i)/half_Lz) * Lz 
        end do
        !$omp end parallel do
    end subroutine fix_coordinates

    !> @brief Build the verlet lists of the system
    !> 
    !> Used to construct the verlet lists of the current system,
    !> ie for each particles, build a list of it's neighbors that lies inside the 
    !> cut off radius in order to  diminish the overall computation complexity by
    !> considering fewer points that the naive approach. It also sorts the list in
    !> order to simplify the work of the BTB.
    !>
    !> @param[in] positions The positions of the particles of the system (a Soa_Vec3)
    !> @param[inout] nb_elems The number of neighbors for each particles
    !> @param[inout] limit_idx The index of the moment where particles are superior to r_cut - dr
    !> @param[inout] neighbor A 2D array that contains for each particles it's neighbors inside the cut off radius
    !>
    subroutine build_verlet_lists(positions, neighbor, nb_elems, limit_idx) 
        type(Soa_Vec3), intent(in) :: positions
        integer, intent(inout), dimension(N_particles) :: nb_elems
        integer, intent(inout), dimension(N_particles) :: limit_idx
        integer, intent(inout), allocatable, dimension(:,:) :: neighbor
       
        integer :: n_max_density, lim, i, j, sym, mi, ni
        real(pr) :: pos_x, pos_y, pos_z, rij_2, x_ij, y_ij, z_ij, density 
        real(pr), dimension(N_particles) :: dist_sq

        density = (N_particles) / (Lx  * Ly * Lz)
        n_max_density = int(density * 4.0_pr * pi * (r_max ** 3)) * 2

        if(n_max_density < 1) then
            write(stderr, '("Error: No particles in cut off radius")')
            error stop 1
        end if

        if(allocated(neighbor) .eqv. .false.) then
            allocate(neighbor(1:N_particles, 1:2*n_max_density))
        end if
        
        nb_elems = 0

        !$omp parallel do                                       &
        !$omp private(dist_sq, pos_x, pos_y, pos_z, rij_2)      &
        !$omp private(x_ij, y_ij, z_ij, ni, mi, lim, sym, j)
        do i=1, N_particles 
            ni = nb_elems(i)
            lim = 0 

            pos_x = positions%x(i)
            pos_y = positions%y(i)
            pos_z = positions%z(i)

            do j=i+1, N_particles
                do sym=1, N_sym
                    
                    x_ij = pos_x - (positions%x(j) + translations(1, sym))
                    y_ij = pos_y - (positions%y(j) + translations(2, sym))
                    z_ij = pos_z - (positions%z(j) + translations(3, sym))

                    rij_2 = (x_ij * x_ij) + (y_ij * y_ij) + (z_ij * z_ij)

                    if ((rij_2 < pow_r_max_2) .AND. (rij_2 >= 0.0_pr)) then
                        ni = ni+1; mi = 2*ni-1

                        dist_sq(ni)         = rij_2
                        neighbor(i, mi)     = j
                        neighbor(i, mi+1)   = sym
                       
                        ! care leq here because otherwise we will have 0
                        if(rij_2 <= pow_r_min_2) then
                            lim = lim + 1
                        end if
                    end if
                end do
            end do
            limit_idx(i) = lim
            nb_elems(i)  = ni ! Save actual number of neighbor for particle i
            call quick_sort_verlet_lists(dist_sq(1:ni), neighbor(i, 1:2*ni), 1, ni)
        end do
        !$omp end parallel do 

    end subroutine build_verlet_lists
    
    !> @brief Quick sort helper for the verlet lists
    !> 
    !> Quick sort applied on the verlet lists that are 
    !> beeing built
    !>
    !> @param[in] first The index of the first element to consider
    !> @param[in] last The index of the last element to consider
    !> @param[inout] distances of the consider point to each of it's neighbors as an array
    !> @param[inout] neighbor A 1D array that contains the neighbors inside the cut off radius of the current point
    !>
    recursive subroutine quick_sort_verlet_lists(distances, neighbor, first, last)
        integer, intent(in) :: first,last
        real(pr), dimension(:), intent(inout) :: distances
        integer, dimension(:), intent(inout)  :: neighbor
        real(pr) :: tmp, x
        integer :: i, j, neigh_i, neigh_j, tmp_neigh
        
        if (last .EQ. 0) then
            return
        end if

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
    
    !> @brief Destroy the verlet lists
    !> 
    !> Destroying and freeing the memory of the verlet lists 
    !>
    !> @param[inout] neighbor A 2D array containing every neighbors inside the cut off
    !>               radius for each point (particle/atom)
    !>
    subroutine destroy_verlet_lists(neighbor)
        integer, allocatable, dimension(:,:) :: neighbor
        deallocate(neighbor)
    end subroutine destroy_verlet_lists

    !> @brief Compute the potential energy and updates the forces
    !>
    !> Given the verlet lists, computes the LJ potential energy,
    !> this version takes the P5 term into consideration for the points included 
    !> between r_cut - delta_r and r_cut+ delta_r and takes a sorted array as a 
    !> param in order to avoid branching
    !> 
    !> @param[in] positions A Soa_Vec3 containing the positions of each molecule
    !> @param[inout] forces A Soa_Vec3 containing the forces applied on each molecule
    !> @param[inout] neighbor A 2D array containing every neighbors inside the cut off radius for each point (particle/atom)
    !> @param[in] nb_elems An array containing the number of molecules inside the cut off radius for each molecule
    !> @param[in] limit_idx An array containing the index where the molecules are in [r_cut - dr, r_cut+ dr] 
    !> @param[in] U_LJ A real that represents the current potential energy
    !>
    subroutine lennard_jones_sorted(positions, forces, neighbor, nb_elems, limit_idx, U_LJ)
        type(Soa_Vec3), intent(in) :: positions
        type(Soa_Vec3), intent(inout) :: forces
        integer, dimension(:), intent(in) :: nb_elems
        integer, dimension(:), intent(in) :: limit_idx
        integer, dimension(:,:), intent(in) :: neighbor
        real(pr), intent(inout) :: U_LJ 
        integer :: i, j, ni, nj, mi, i_sym, lim_i
        real(pr) :: r_ij, r_ij2, inv_rij2, P5, P_deriv ! Squared distance

        ! grad_* hold the x/y/z components of the pair-potential gradient
        ! dU/dx_ij : the `forces` arrays therefore store grad(U) = -F
        real(pr) :: tmp_x,  tmp_y,  tmp_z, tmp_fx, tmp_fy, tmp_fz,      &
                    dist_x, dist_y, dist_z, grad_x, grad_y, grad_z,     &
                    U_LJ_loc

        real(pr) :: tmp_U
        ! Scalar part of the pair-potential gradient: grad_x = grad_scalar * dist_x
        real(pr) :: grad_scalar
        real(pr) :: potential_12, potential_6, potential_2
        
        ! size of x_loc is then the max_neighbor we got previously
        ! ie neighbor dim / 2 to take the space for sym images into
        ! account
        integer :: n_threads, tid
        real(pr), dimension(size(neighbor, 2)) :: x_loc, y_loc, z_loc
        real(pr), dimension(size(neighbor, 2)) :: fx_loc, fy_loc, fz_loc
        real(pr), allocatable, dimension(:, :) :: fx, fy, fz
        ! Gave me a bit of headeach why the F is it not omp_get_num_thread
        ! like in C ????
        n_threads = omp_get_max_threads()

        allocate(fx(N_particles, n_threads))
        allocate(fy(N_particles, n_threads))
        allocate(fz(N_particles, n_threads))

        ! Reset the forces && LJ_term
        fx = 0.0_pr; fy = 0.0_pr; fz = 0.0_pr; U_LJ = 0.0_pr

        !$omp parallel private(x_loc, y_loc, z_loc, fx_loc, fy_loc, fz_loc)     &
        !$omp private(ni, lim_i, mi, j, nj, i_sym, tid, U_LJ_loc)               &  
        !$omp private(tmp_fx, tmp_fy, tmp_fz, tmp_x, tmp_y, tmp_z)              &
        !$omp private(grad_x, grad_y, grad_z, grad_scalar, P5, P_deriv)         &
        !$omp private(r_ij, potential_2, potential_6,  potential_12)            &
        !$omp private(dist_x, dist_y, dist_z, r_ij2, inv_rij2, tmp_U)

        tid = omp_get_thread_num() + 1 

        !$omp do reduction(+:U_LJ) 
        do i = 1, N_particles 
            ni = nb_elems(i)
            lim_i = limit_idx(i)
            mi = 1
            U_LJ_loc = 0.0_pr

            ! Load non contiguous part into contiguous arrays for points
            ! withing rc + dr
            do j=1, ni
                nj      = neighbor(i, mi)
                i_sym   = neighbor(i, mi+1) 
                mi = mi + 2
                
                x_loc(j) = positions%x(nj) + translations(1, i_sym)
                y_loc(j) = positions%y(nj) + translations(2, i_sym)
                z_loc(j) = positions%z(nj) + translations(3, i_sym)
            end do

            ! Extract loop invariant
            tmp_x = positions%x(i); tmp_fx = 0.0_pr 
            tmp_y = positions%y(i); tmp_fy = 0.0_pr 
            tmp_z = positions%z(i); tmp_fz = 0.0_pr 
           
            !mi = 1.0_pr
            ! Computation loop on the contiguous arrays
            !$omp simd reduction(+:U_LJ_loc)
            do j = 1, lim_i
                dist_x = tmp_x - x_loc(j)
                dist_y = tmp_y - y_loc(j)
                dist_z = tmp_z - z_loc(j)

                r_ij2 = dist_x * dist_x &
                      + dist_y * dist_y &
                      + dist_z * dist_z
                
                inv_rij2 = 1.0_pr/r_ij2
                
                ! (sigma/r_ij) to the power precised 
                potential_2     = sigma_squared * inv_rij2
                potential_6     = potential_2   * potential_2 * potential_2
                potential_12    = potential_6   * potential_6
                
                ! ULJ compute
                U_LJ_loc = U_LJ_loc + ((potential_12 - 2.0_pr * potential_6) + delta_U) 
                
                ! Gradient compute
                grad_scalar = potential_12 - potential_6
                grad_scalar = epsilon_forces * grad_scalar * inv_rij2
            
                grad_x = grad_scalar * dist_x
                grad_y = grad_scalar * dist_y
                grad_z = grad_scalar * dist_z
                
                ! This is storing fx(i) and fx(j)
                tmp_fx = tmp_fx + grad_x;   fx_loc(j) = grad_x  
                tmp_fy = tmp_fy + grad_y;   fy_loc(j) = grad_y 
                tmp_fz = tmp_fz + grad_z;   fz_loc(j) = grad_z
            end do

            ! Computation loop for the points between rc - dr and rc + dr
            !$omp simd reduction(+:U_LJ_loc)
            do j = lim_i+1, ni
                dist_x = tmp_x - x_loc(j)
                dist_y = tmp_y - y_loc(j)
                dist_z = tmp_z - z_loc(j)
              
                r_ij2 = dist_x * dist_x &
                      + dist_y * dist_y &
                      + dist_z * dist_z
               
                inv_rij2 = 1.0_pr/r_ij2
                
                ! (sigma/r_ij) to the power precised 
                potential_2     = sigma_squared * inv_rij2
                potential_6     = potential_2   * potential_2 * potential_2
                potential_12    = potential_6   * potential_6
               
                r_ij = sqrt(r_ij2)
                call P5_correction(r_ij, P5, P_deriv)
                
                ! ULJ compute | factor two is due to carbon carbon iteractions
                tmp_U = (potential_12 - 2.0_pr * potential_6) + delta_U
                U_LJ_loc = U_LJ_loc + (tmp_U * P5) 

                ! Gradient compute
                grad_scalar = potential_12 - potential_6 
                grad_scalar = epsilon_forces * grad_scalar * inv_rij2
                ! New part of the derivative 
                grad_scalar = grad_scalar * P5
                
                ! Take into account the P5 correction term
                grad_x = grad_scalar * dist_x + (P_deriv * (dist_x / r_ij)) * tmp_U
                grad_y = grad_scalar * dist_y + (P_deriv * (dist_y / r_ij)) * tmp_U
                grad_z = grad_scalar * dist_z + (P_deriv * (dist_z / r_ij)) * tmp_U
                
                ! This is storing fx(i) and fx(j)
                tmp_fx = tmp_fx + grad_x;   fx_loc(j) = grad_x   
                tmp_fy = tmp_fy + grad_y;   fy_loc(j) = grad_y  
                tmp_fz = tmp_fz + grad_z;   fz_loc(j) = grad_z 
            end do

            ! Store contiguous forces to non contiguous forces arrays in order to 
            ! vectorize above loops, effectively stores fx(j) in the right place
            mi = 1
            do j=1, ni
                nj  = neighbor(i, mi); mi = mi + 2
                fx(nj, tid) = fx(nj, tid) + fx_loc(j)
                fy(nj, tid) = fy(nj, tid) + fy_loc(j)
                fz(nj, tid) = fz(nj, tid) + fz_loc(j)
            end do
            
            ! stores of forces
            forces%x(i) = tmp_fx
            forces%y(i) = tmp_fy
            forces%z(i) = tmp_fz

            U_LJ = U_LJ + U_LJ_loc
        end do
        !$omp end do

        ! Store thre reciprocal forces here to avoid race condition
        !$omp do
        do i=1, N_particles
            tmp_fx = 0.0_pr; tmp_fy = 0.0_pr; tmp_fz = 0.0_pr
            do j=1, n_threads
                tmp_fx = tmp_fx + fx(i,j)
                tmp_fy = tmp_fy + fy(i,j)
                tmp_fz = tmp_fz + fz(i,j)
            end do
            forces%x(i) = forces%x(i) - tmp_fx
            forces%y(i) = forces%y(i) - tmp_fy
            forces%z(i) = forces%z(i) - tmp_fz
        end do
        !$omp end do 
        
        !$omp end parallel  
        ! compute final LJ term for the current iteration
        ! times 2 due to only considering the part from i to j 
        U_LJ = LJ_const * U_LJ
         
        deallocate(fx)
        deallocate(fy)
        deallocate(fz)
    end subroutine lennard_jones_sorted
   
    !> @brief Advance one step of the velocity verlet algorithm
    !>
    !> @param[inout] positions A Soa_Vec3 that contains the position of each molecule
    !> @param[inout] forces   A Soa_Vec3 that contains the forces applied on each molecule
    !> @param[inout] momentum A Soa_Vec3 that contains the kinetic momentums of each molecule
    !> @param[inout] neighbor A 1D array that contains the neighbors inside the cut off radius of the current point
    !> @param[in] nb_elems A 1D array that contains the number of neighbor inside the cut off radius 
    !> @param[in] limit_idx A 1D array that contains index of the first element that goes in [r_cut - dr, r_cut + dr]
    !> @param[out] U_LJ the Lennard Jones potential energy
    !>
    subroutine velocity_verlet(positions, forces, momentum, neighbor, nb_elems &
                                , limit_idx, U_LJ)
        real(pr), intent(out) :: U_LJ
        integer, intent(in), dimension(:,:) :: neighbor
        integer, intent(in), dimension(N_particles) :: nb_elems
        integer, intent(in), dimension(N_particles) :: limit_idx
        type(Soa_Vec3), intent(inout) :: positions, forces, momentum
        
        integer :: i
        real(pr), parameter :: update_factor    = 0.5_pr * dt * CONVERSION_FORCE
        real(pr), parameter :: inv_mass_dt      = (1.0_pr / mass) * dt  
        
        !$omp parallel do
        do i = 1, N_particles
            ! Update kinetic momentum for half the time step dt
            momentum%x(i) = momentum%x(i) - update_factor * forces%x(i)
            momentum%y(i) = momentum%y(i) - update_factor * forces%y(i)
            momentum%z(i) = momentum%z(i) - update_factor * forces%z(i)
            
            ! Update of the positions
            positions%x(i) = positions%x(i) + momentum%x(i) * inv_mass_dt 
            positions%y(i) = positions%y(i) + momentum%y(i) * inv_mass_dt 
            positions%z(i) = positions%z(i) + momentum%z(i) * inv_mass_dt 
        end do
        !$omp end parallel do

        ! Update the forces (F(t+dt))
        call lennard_jones_sorted(positions, forces, neighbor, nb_elems, limit_idx, U_LJ)
       
        !$omp parallel do
        do i = 1, N_particles
            ! Re update of the angular momentum
            momentum%x(i) = momentum%x(i) - update_factor * forces%x(i)
            momentum%y(i) = momentum%y(i) - update_factor * forces%y(i)
            momentum%z(i) = momentum%z(i) - update_factor * forces%z(i)
        end do
        !$omp end parallel do

    end subroutine velocity_verlet

    !> @brief Main simulation, prepare data and runs the simulation
    !> 
    !> Actual simulation progression function that updates positions, forces
    !> and momentums and output results as needed. It is responsible for building
    !> the verlet lists.
    !>
    !> @param[inout] positions A Soa_Vec3 that contains the position of each molecule
    !> @param[inout] forces   A Soa_Vec3 that contains the forces applied on each molecule
    !> @param[inout] momentum A Soa_Vec3 that contains the kinetic momentums of each molecule
    !> @param[in] n_steps An integer that represents the number of steps to run
    !> @param[in] m_steps An integer that represents the number of iterations to run before recalibrating the system
    !> @param[in] output_frequency An integer that represents the number of iterations to run before outputing in the CSV/PDB
    !>
    subroutine simulation_iterations(positions, forces, momentum, n_steps, m_steps, &
                                    output_frequency)

        type(Soa_Vec3), intent(inout) :: positions, forces, momentum 
        integer, intent(in) :: n_steps, m_steps, output_frequency
        
        integer :: steps
        real(pr) :: U_K, T, U_LJ 
        integer, dimension(N_particles) :: nb_elems
        integer, dimension(N_particles) :: limit_idx
        integer, allocatable, dimension(:,:) :: neighbor

        call build_verlet_lists(positions, neighbor, nb_elems, limit_idx)
       
        ! Compute the forces and temp for the current time step
        call lennard_jones_sorted(positions, forces, neighbor, nb_elems, limit_idx, U_LJ)   
        call kinetic(momentum, U_K, T)

        steps = 0
        do while (steps < n_steps)
            
            call velocity_verlet(positions, forces, momentum,neighbor, nb_elems, limit_idx, U_LJ)
             
            ! Total angular momentum and temperature
            call kinetic(momentum, U_K, T)
            
            ! Recalibration step
            if(mod(steps, m_steps) == 0) then
                call Berendsen_Thermostat(momentum)
                call fix_coordinates(positions)
                call build_verlet_lists(positions, neighbor, nb_elems, limit_idx)
            end if
           
            if(mod(steps, output_frequency) == 0) then
                call output_pdb(size(positions%x), Lx, Ly, Lz, steps, &
                                positions%x, positions%y, positions%z)

                call output_csv(steps, forces%x, forces%y, forces%z, &
                                momentum%x, momentum%y, momentum%z, &
                                U_LJ, U_K, T)
            end if

            steps = steps +1
        end do

        call print_results(forces, momentum, U_LJ, U_K, T)
        call destroy_verlet_lists(neighbor)
    end subroutine simulation_iterations

end module Simulation_Settings

! Main program
program Simulation
    use CL_Parser
    use IO_Handler
    use Simulation_Settings
    use Utils, only: pr, stdout
    use Vec3, only: Soa_Vec3

    implicit none
         
    integer :: t_1, t_2, t_elapsed, count_rate
    real(pr) :: elapsed
    ! `forces` holds grad(U) = -F for each particle
    type(Soa_Vec3) :: positions, forces, momentums
    
    call parse_cl
    
    call init_output_pdb_file(pdb_file)
    call init_output_csv_file(csv_file)
   
    call init_particles(input_file, nb_particles, positions, forces, momentums)

    if (verbose) then
        call print_infos(N_particles, input_file, pdb_file, csv_file)
    end if

    call system_clock(count=t_1, count_rate=count_rate)
    call simulation_iterations(positions, forces, momentums, simulation_steps, &
                               recalibration_steps, output_frequency)
    call system_clock(count=t_2)
    t_elapsed = t_2 - t_1

    if (count_rate > 0) then
        elapsed = real(t_elapsed, pr) / real(count_rate, pr)
        write(stdout, '(F8.3, " seconds for the simulation")') elapsed
    else
        write(stdout, '(I0, " clock ticks for the simulation")') t_elapsed
    end if
    write(stdout, '()')
    
    call destroy_particles(positions, forces, momentums)
    call close_pdb_output
    call close_csv_output
end program Simulation
