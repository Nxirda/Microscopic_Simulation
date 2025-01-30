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
