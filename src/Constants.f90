module Constants
    use Utils
    implicit none

    ! Constants for Lennard Jones & forces
    real(pr), parameter :: sigma            = 3.0_pr
    real(pr), parameter :: sigma_squared    = sigma * sigma
    real(pr), parameter :: epsilon          = 0.2_pr
    real(pr), parameter :: epsilon_forces   = -48.0_pr * epsilon
    real(pr), parameter :: LJ_const         = 4.0_pr * epsilon
    ! 4.0 because we are considering the interactions only from i on j and 
    ! not the opposite

    ! Periodic conditions
    real(pr), parameter :: L    = 42.0_pr   ! Size of the box for periodic cond
    integer, parameter :: N_sym = 27        ! Number of translation vectors (3D grid)
    integer, parameter :: dims  = 3         ! Number of dimensions to consider
    real(pr), parameter :: Lx = L, Ly = L, Lz = L 

    ! Translation vectors for the periodic boundary conditions 
    real(pr), parameter, dimension(dims, N_sym) :: translations &
    = reshape([ real(pr) ::     &
            0,  0,  0,          &
            0,  0,  1,          &
            0,  0, -1,          &   
            0,  1,  0,          &
            0,  1,  1,          &
            0,  1, -1,          &
            0, -1,  0,          &
            0, -1,  1,          &
            0, -1, -1,          &
            1,  0,  0,          &
            1,  0,  1,          &
            1,  0, -1,          &
            1,  1,  0,          &
            1,  1,  1,          &
            1,  1, -1,          &
            1, -1,  0,          &
            1, -1,  1,          &
            1, -1, -1,          &
           -1,  0,  0,          & 
           -1,  0,  1,          &
           -1,  0, -1,          &
           -1,  1,  0,          &
           -1,  1,  1,          &
           -1,  1, -1,          &
           -1, -1,  0,          &
           -1, -1,  1,          &
           -1, -1, -1           ], [dims, N_sym]) * L

    ! Cut off radius
    real(pr), parameter :: r_cut        = 10.0_pr
    real(pr), parameter :: pow_r_cut_2  = r_cut * r_cut

    ! Correction term : P5(x), sigmoid applied to keep Lennard Jones
    ! term continuous and differentiable. It is applied only on points
    ! in [rcut - dr, rcut + dr]
    real(pr), parameter :: dr           = 0.3_pr * r_cut!3.0_pr 
    real(pr), parameter :: r_min        = r_cut - dr    ! Lower limit of distances
    real(pr), parameter :: r_max        = r_cut + dr    ! Upper limit of distances
    real(pr), parameter :: inv_max_min  = 1.0_pr/(r_max - r_min)
    real(pr), parameter :: pow_r_max_2  = r_max * r_max
    real(pr), parameter :: pow_r_min_2  = r_min * r_min
    real(pr), parameter :: pi           = acos(-1.0_pr) ! 2.0_pr*asin(1.0_pr) also works 

    ! Angular momentum & molecular dynamics
    real(pr), parameter :: dt               = 1.0_pr    !1.0e-15_pr !1 femto seconds 
    real(pr), parameter :: mass             = 18.0_pr        
    real(pr), parameter :: CONSTANT_R       = 0.00199_pr
    real(pr), parameter :: CONVERSION_FORCE = 0.0001_pr * 4.186_pr ! Something like Boltzman constant
    real(pr), parameter :: T0               = 300.0_pr ! Initial temp in kelvin 26.85°C
    real(pr), parameter :: gamma            = 0.01_pr  ! Berendsen thermostat value
 
end module Constants
