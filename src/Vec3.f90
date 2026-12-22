module Vec3
    use Utils
    implicit none

    private
    public :: Soa_Vec3

    !> A structure-of-arrays 3D vector container.
    !>
    !> Holds one component array per axis. The number of elements is
    !> derived from the arrays themselves (no redundant size field).
    !>
    !> @note Data layout: x(:), y(:), z(:) are allocated together by %create.
    type :: Soa_Vec3
        real(pr), allocatable, dimension(:) :: x
        real(pr), allocatable, dimension(:) :: y
        real(pr), allocatable, dimension(:) :: z
    contains
        procedure :: create
        procedure :: destroy
    end type

contains

    !> @brief Allocates the three component arrays.
    !>
    !> @param[in] n The number of elements per component array
    !>
    subroutine create(self, n)
        class(Soa_Vec3), intent(inout) :: self
        integer, intent(in) :: n

        allocate(self%x(n))
        allocate(self%y(n))
        allocate(self%z(n))
    end subroutine create

    !> @brief Frees the allocated component arrays.
    !>
    subroutine destroy(self)
        class(Soa_Vec3), intent(inout) :: self
        if (allocated(self%x)) deallocate(self%x)
        if (allocated(self%y)) deallocate(self%y)
        if (allocated(self%z)) deallocate(self%z)
    end subroutine destroy

end module Vec3
