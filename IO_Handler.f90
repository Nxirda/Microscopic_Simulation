module IO_Handler
    use, intrinsic :: iso_fortran_env, only: stderr => error_unit,  &
                                             stdout => output_unit, &
                                             pr     => REAL64
    implicit none
    
    ! Default values
    character(len=*), parameter :: default_input_file   = "../files/particule.xyz"
    character(len=*), parameter :: default_output_file  = "../files/result.pdb"
    integer :: output_fd, nb_lines

contains
    !
    subroutine init_input_file(filename)
        character(len=*), intent(inout) :: filename

        if(len_trim(filename) == 0) then
            filename = default_input_file
        end if
        
    end subroutine init_input_file

    ! 
    function count_lines(filename) result(num_lines)
        implicit none 
        character(len=*), intent(in) :: filename
        integer :: num_lines, fd, io_stat
        num_lines = 0 
        
        inquire (file=filename, iostat=io_stat)
        if (io_stat /= 0) then
            write (stderr, '("Error: Input file ", a, " does not exist")') trim(filename)
            stop
        end if


        open(newunit=fd, file=filename, status="old", action="read", iostat=io_stat)
        if(io_stat /= 0) then
            write (stderr, '("Error: Could not open file ", a, " permission denied")') trim(filename)
            stop
         end if

        do
            read(fd,* , iostat=io_stat)
            if(io_stat /= 0) then
                ! Basically EOF reached
                if(io_stat == -1) then
                    exit
                else
                    write(stderr, '("Error: Reading file ", a, " failed")') trim(filename)
                    stop
                end if
            end if
        
        num_lines = num_lines + 1
        end do
    end function count_lines

    ! Read .xyz file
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
            write (stderr, '("Error: input file ", a, " does not exist")') trim(filename)
            stop
        end if

        open(newunit=fd, file=filename, status="old", iostat=io_stat, action="read")
        if (io_stat /= 0) then
            write (stderr, '("Error: Could not open input file ", a, " permission denied")') trim(filename)
            stop
        end if

        ! Skip metadata
        read(fd, *, iostat=io_stat)
        if(io_stat /= 0) then
            write(stderr, '("Error: file ", a, " did not contain metadata header")') trim(filename)
            stop
        end if

        ! Parse actual content of the file
        do i=1, size
            read(fd, *, iostat=io_stat) type, t1, t2, t3
            if(io_stat /= 0) then
                 write(stderr, '("Error: Reading file", a, "")') trim(filename)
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

        if(len_trim(filename) == 0) then
            filename = default_output_file
        end if

        inquire(file=filename, iostat=io_stat)
        if(io_stat /= 0) then
            file_status = "new" 
        end if
        
        file_status = trim(file_status)

        open(newunit=fd, file=filename, status=file_status, iostat=io_stat, &
             action="write")
         if(io_stat /= 0) then
            write (stderr, '("Error: Could not open output file ", a, " permission denied")') trim(filename)
            stop
         end if
        
        output_fd = fd
    end subroutine init_output_file

    ! https://www.biostat.jhsph.edu/~iruczins/teaching/260.655/links/pdbformat.pdf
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
                                        P           = "P"     

        character(len=6), parameter ::  ATOM        = "ATOM" 
        character(len=4), parameter ::  Segment_id  = "MRES"
        character(len=4), parameter ::  Atom_name   = "C"     

        character(len=1), parameter ::  Alternate_location  = "",   &
                                        Chain_identifier    = "",   &
                                        Insertion_Code      = ""
        
        character(len=3), parameter ::  Residue_name = ""   

        character(len=2), parameter ::  Element_symbol = "",    &
                                        Charge         = ""

        real(pr), parameter :: Occupancy            = 0.0_pr,   & 
                               Temperature_factor   = 0.0_pr,   &
                               h_val                = 90.0_pr 

        integer, parameter :: CONST_1 = 1,  & 
                              CONST_0 = 0  

        integer :: i
        
        ! Header
        write(output_fd, '(A6,3F9.3,3F7.2,1X,A1X,15X,I1)') CRYST, XDIM, YDIM, ZDIM, &
                                       h_val, h_val, h_val, P, CONST_1 
        
        write(output_fd, '(A,I5)')  MODEL, ITERATION
        
        do i=1, size
            write(output_fd, '(A6,I5,1X,A4,A1,A3,1X,A1,I4,A1,3X,3F8.3,2F6.2,6X,A4,A2,A2)') &
                ATOM, i, Atom_name, Alternate_location, Residue_name, Chain_identifier, CONST_0, Insertion_Code,    &
                x(i), y(i), z(i), Occupancy, Temperature_factor, Segment_id, Element_symbol, Charge
        end do

        write(output_fd, '(A)') TER
        write(output_fd, '(A)') ENDMDL
        flush(output_fd)
    end subroutine output_pdb

    subroutine close_output
        close(output_fd)
    end subroutine close_output

    !
    subroutine print_infos(nb_particles, input_file, output_file)
        character(len=*), intent(in) :: input_file, output_file
        integer :: nb_particles

        write (stdout, '("Microscopic simulation")')
        write (stdout, '("Version : 1.0.0")')
        write (stdout, *)
        write (stdout, '("Number of particles : ",i10,"")') nb_particles
        write (stdout, '("Input  file : ",a,"")')           trim(input_file)
        write (stdout, '("Output file : ",a,"")')           trim(output_file)
        write (stdout, *)
        write (stdout, '("=== Algorithms ===")')
        write (stdout, '("Potential Energy      : Lennard Jones")')
        write (stdout, '("Thermostat correction : Berendsen")')
        write (stdout, '("Time step             : Velocity-Verlet")')
        write (stdout, *)
    end subroutine print_infos

end module IO_Handler
