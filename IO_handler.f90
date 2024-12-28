module IO_handler
    use, intrinsic :: iso_fortran_env, only: stderr => error_unit,  &
                                             stdout => output_unit, &
                                             pr     => REAL64
    implicit none
    
    ! Default values
    character(len=*), parameter :: default_input_file = "files/particules.xyz"
    character(len=*), parameter :: default_output_file = "files/result.pdb"
    integer :: output_fd

contains
    !
    subroutine parse_file(filename, size, x, y, z)
        implicit none
        
        integer, intent(in) :: size 
        real(pr), dimension(size), intent(inout) :: x, y, z
        character(len=*), intent(in) :: filename
        integer :: type
        real(pr) :: t1, t2, t3

        ! File infos related
        integer :: fd, i, io_stat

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
            print *, "Error : File did not contain metadata header"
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
    end subroutine parse_file

    ! Output file handler
    subroutine init_output_file(filename)        
        character(len=*), intent(inout) :: filename
        integer :: io_stat, fd
        character(len=10) :: file_status

        file_status = "replace"

        if(len_trim(filename) .EQ. 0) then
            filename = default_output_file
        end if

        inquire(file=filename, iostat=io_stat)
        if(io_stat /= 0) then
            file_status = "new" 
        end if
        
        file_status = trim(file_status)

        open(newunit=fd, file=filename, status=file_status, iostat=io_stat, &
             action="write")
        
        output_fd = fd
    end subroutine init_output_file

    ! 
    subroutine output_pdb(size, XDIM, YDIM, ZDIM, ITERATION, x, y, z)
        integer, intent(in) :: size 
        integer, intent(in) :: ITERATION

        real(pr), intent(in) :: XDIM, YDIM, ZDIM 
        real(pr), dimension(size), intent(in) :: x, y, z

        ! Bunch of constant required by pdb format
        ! Ugly but that s just easier if needed to change
        character(len=*), parameter ::  CRYST       = "CRYST1",     &
                                        MODEL       = "MODEL" ,     &
                                        TER         = "TER"   ,     &
                                        ENDMDL      = "ENDMDL",     &
                                        MRES        = "MRES"  ,     &
                                        mol_type    = "C"     ,     &
                                        ATOM        = "ATOM"  ,     &
                                        P           = "P"

        integer, parameter :: CONST_1 = 1,  & 
                              CONST_0 = 0  

        real(pr), parameter :: h_val = 90.0_pr
        
        integer :: i
        
        ! Header
        write(output_fd, '(A6,3F9.3,3F7.2,1X,A1X,15X,I1)') CRYST, XDIM, YDIM, ZDIM, &
                                       h_val, h_val, h_val,P, CONST_1 
        
        write(output_fd, '(A,I5)')  MODEL, ITERATION
        
        do i=1, size
            write(output_fd, '(A,I5,A,I1,3F10.3X,A)') ATOM, i, mol_type, CONST_0, &
                    x(i), y(i), z(i), MRES
        end do

        write(output_fd, '(A)') TER
        write(output_fd, '(A)') ENDMDL
        flush(output_fd)
    end subroutine output_pdb

    !
    subroutine print_infos(nb_particles, input_file, output_file)
        character(len=*), intent(in) :: input_file, output_file
        integer :: nb_particles
        character(len=10) :: buffer

        write(buffer, '(i10)') nb_particles

        write (stdout, '("Microscopic simulation")')
        write (stdout, '("Version : 1.0.0")')
        write (stdout, *)
        write (stdout, '("Number of particles : ",a,"")')   trim(buffer)
        write (stdout, '("Input  file : ",a,"")')           trim(input_file)
        write (stdout, '("Output file : ",a,"")')           trim(output_file)
        write (stdout, *)
        write (stdout, '("=== Algorithms ===")')
        write (stdout, '("Potential Energy      : Lennard Jones")')
        write (stdout, '("Thermostat correction : Berendsen")')
        write (stdout, '("Time step             : Velocity-Verlet")')
        write (stdout, *)
    end subroutine print_infos

end module IO_handler
