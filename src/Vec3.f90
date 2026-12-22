module Vec3
    use Utils
    implicit none 
    
    type :: Soa_Vec3
        integer :: size 
        real(pr), allocatable, dimension(:) :: x
        real(pr), allocatable, dimension(:) :: y
        real(pr), allocatable, dimension(:) :: z
    end type
    private
    public :: Soa_Vec3, create_Soa_Vec3, destroy_Vec3

contains
    !
    subroutine create_Soa_Vec3(size, vector)
        integer, intent(in) :: size
        type(Soa_Vec3), intent(inout) :: vector

        vector%size = size
        allocate(vector%x(size))
        allocate(vector%y(size))
        allocate(vector%z(size))
    end subroutine create_Soa_Vec3

    ! Free allocated arrays 
    subroutine destroy_Vec3(vector)
        type(Soa_Vec3), intent(inout) :: vector 
        deallocate(vector%x)
        deallocate(vector%y)
        deallocate(vector%z)
    end subroutine destroy_Vec3

end module Vec3
