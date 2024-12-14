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
