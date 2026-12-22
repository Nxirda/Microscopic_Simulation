module IO_Handler
    use Utils
    implicit none
    
    ! Default values
    character(len=*), parameter :: default_input_file   = "../files/particule.xyz"
    character(len=*), parameter :: default_pdb_file     = "../files/result.pdb"
    character(len=*), parameter :: default_csv_file     = "../files/result.csv"
    integer :: pdb_fd, csv_fd

    private
    public :: init_input_file, count_lines, parse_file,           &
              init_output_pdb_file, output_pdb, close_pdb_output, &
              init_output_csv_file, output_csv, close_csv_output, &
              print_infos

contains
    !> @brief takes the input file and opens a file descriptor to it
    !>
    !> @param filename A string that contains the path to the file
    !>
    subroutine init_input_file(filename)
        character(len=*), intent(inout) :: filename
        
        if(len_trim(filename) == 0) then
            filename = default_input_file
        end if
    end subroutine init_input_file

    !> @brief Simpler helper function that counts the number of lines in a file
    !>
    !> @param filename A string that contains the path to the file
    !>
    !> @return num_lines An integer that contains the number of lines in the file ...
    !>
    function count_lines(filename) result(num_lines)
        character(len=*), intent(in) :: filename
        integer :: num_lines, fd, io_stat
        num_lines = 0 
        
        inquire (file=filename, iostat=io_stat)
        if (io_stat /= 0) then
            write (stderr, '("Error: Input file ", a, " does not exist")') trim(filename)
            error stop 1
        end if

        open(newunit=fd, file=filename, status="old", action="read", iostat=io_stat)
        if(io_stat /= 0) then
            write (stderr, '("Error: Could not open file ", a, " permission denied")') trim(filename)
            error stop 1
         end if

        do
            read(fd,* , iostat=io_stat)
            if(io_stat /= 0) then
                ! Basically EOF reached
                if(io_stat == -1) then
                    exit
                else
                    write(stderr, '("Error: Reading file ", a, " failed")') trim(filename)
                    error stop 1
                end if
            end if
        
        num_lines = num_lines + 1
        end do
    end function count_lines

    !> @brief Reads and parse a .xyz into simulation structure for paticles
    !>
    !> @param[in] filename A string that represents the path to the .xyz file
    !> @param[in] size An integer that represents the number of particles to read
    !> @param[inout] x,y,z 1D arrays that will contain the position of the particles after parsing
    !>
    subroutine parse_file(filename, size, x, y, z)
        integer, intent(in) :: size
        character(len=*), intent(in) :: filename
        real(pr), dimension(size), intent(inout) :: x, y, z
        
        integer :: type
        real(pr) :: t1, t2, t3
        integer :: fd, i, io_stat ! File infos related

        inquire (file=filename, iostat=io_stat)
        if (io_stat /= 0) then
            write (stderr, '("Error: input file ", a, " does not exist")') trim(filename)
            error stop 1
        end if

        open(newunit=fd, file=filename, status="old", iostat=io_stat, action="read")
        if (io_stat /= 0) then
            write (stderr, '("Error: Could not open input file ", a, " permission denied")') trim(filename)
            error stop 1
        end if

        ! Skip metadata
        read(fd, *, iostat=io_stat)
        if(io_stat /= 0) then
            write(stderr, '("Error: file ", a, " did not contain metadata header")') trim(filename)
            error stop 1
        end if

        ! Parse actual content of the file
        do i=1, size
            read(fd, *, iostat=io_stat) type, t1, t2, t3
            if(io_stat /= 0) then
                 write(stderr, '("Error: Reading file", a, "")') trim(filename)
                error stop 1
            end if

            x(i) = t1; y(i) = t2; z(i) = t3
        end do 
        close(fd)
    end subroutine parse_file

    ! @brief Opens a file descriptor to a pdb or creates a new one if none
    !>
    !> @param[inout] filename A string that contains the path to the pdb or will have it if none
    !>
    subroutine init_output_pdb_file(filename)        
        character(len=*), intent(inout) :: filename
        integer :: io_stat, fd
        character(len=10) :: file_status

        file_status = "replace"

        if(len_trim(filename) == 0) then
            filename = default_pdb_file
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
            error stop 1
         end if
        
        pdb_fd = fd
    end subroutine init_output_pdb_file



    !> @brief Outputs the data in the pdb file
    !>
    !> https://www.biostat.jhsph.edu/~iruczins/teaching/260.655/links/pdbformat.pdf
    !>
    !> @param[in] size An integer that represents the number of particles in the system
    !> @param[in] XDIM, YDIM, ZDIM Reals that represntes the size of the periodic boxes on each dim
    !> @param[in] ITERATION An integer that represents the current iteration of the simulation
    !> @param[in] x,y,z 1D arrays that contains the positions on each direction for each particle
    !>
    subroutine output_pdb(size, XDIM, YDIM, ZDIM, ITERATION, x, y, z)
        integer, intent(in) :: size 
        integer, intent(in) :: ITERATION

        real(pr), intent(in) :: XDIM, YDIM, ZDIM 
        real(pr), dimension(size), intent(in) :: x, y, z

        ! Bunch of constant required by pdb format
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
        write(pdb_fd, '(A6,3F9.3,3F7.2,1X,A1,13X,I1)') CRYST, XDIM, YDIM, ZDIM, &
                                       h_val, h_val, h_val, P, CONST_1 
        
        write(pdb_fd, '(A,I5)')  MODEL, ITERATION
        
        do i=1, size
            write(pdb_fd, '(A6,I5,1X,A4,A1,A3,1X,A1,I4,A1,3X,3F8.3,2F6.2,6X,A4,A2,A2)') &
                ATOM, i, Atom_name, Alternate_location, Residue_name, Chain_identifier, CONST_0, Insertion_Code,    &
                x(i), y(i), z(i), Occupancy, Temperature_factor, Segment_id, Element_symbol, Charge
        end do

        write(pdb_fd, '(A)') TER
        write(pdb_fd, '(A)') ENDMDL
        flush(pdb_fd)
    end subroutine output_pdb

    !> @brief closes the file descriptor to the csv 
    subroutine close_pdb_output
        close(pdb_fd)
    end subroutine close_pdb_output

    ! @brief Opens a file descriptor to a csv or creates a new one if none
    !>
    !> @param[inout] filename A string that contains the path to the csv or will have it if none
    !>
    subroutine init_output_csv_file(filename)        
        character(len=*), intent(inout) :: filename
        integer :: io_stat, fd
        character(len=10) :: file_status

        file_status = "replace"

        if(len_trim(filename) == 0) then
            filename = default_csv_file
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
            error stop 1
         end if
 
        csv_fd = fd
        
        ! Write CSV header  
        write(csv_fd, '(A)') "Step,SumForces,SumMomentum,U_LJ,U_K,SumEnergy,T"
    end subroutine init_output_csv_file

    !> @brief Outputs the data in the csv file
    !>
    !> @param[in] iter An integer that represents the current iteration of the simulation
    !> @param[in] fx,fy,fz 1D arrays that contains the forces applied on each direction for each particle
    !> @param[in] px,py,pz 1D array that contains the momentums on each direction for each particle
    !> @param[in] U_LJ A real that contains the current potential energy of the system
    !> @param[in] U_K A real that contains the current kinetic energy of the system
    !> @param[in] T A real that contains the current temprature of the system
    !>
    subroutine output_csv(iter,fx, fy, fz, px, py, pz, U_LJ, U_K, T)
        integer, intent(in) :: iter 
        real(pr), dimension(:), intent(in) :: fx, fy, fz, px, py, pz
        real(pr), intent(in) :: U_LJ, U_K, T

        real(pr) :: sum_f, sum_p, sum_u

        sum_f = sum(fx) + sum(fy) + sum(fz)
        sum_p = sum(px) + sum(py) + sum(pz)
        sum_u = U_LJ + U_K

         write(csv_fd, '(I0,",",G0.6,",",G0.6,",",G0.6,",",G0.6,",",G0.6,",",G0.6)') &
           iter, sum_f, sum_p, U_LJ, U_K, sum_u, T

        flush(csv_fd)
    end subroutine output_csv
    
    !> @brief closes the file descriptor to the csv 
    subroutine close_csv_output
        close(csv_fd)
    end subroutine close_csv_output

    !> @brief Prints various infos if the verbose flag is on
    !>
    !> @param[in] input_file The file containing the positions of the particles at initialization
    !> @param[in] nb_particles The number of particles in the system
    !> @param[in] pdb_file The path to the pdb output file given 
    !> @param[in] csv_file The path to the csv output file given
    !>  
    subroutine print_infos(nb_particles, input_file, pdb_file, csv_file)
        character(len=*), intent(in) :: input_file, pdb_file, csv_file
        integer, intent(in) :: nb_particles

        write (stdout, '("Microscopic simulation")')
        write (stdout, '("Version : 1.0.0")')
        write(stdout, '()')
        write (stdout, '("Number of particles : ",i10,"")') nb_particles
        write (stdout, '("Input  file : ",a,"")')           trim(input_file)
        write (stdout, '("Output pdb file : ",a,"")')       trim(pdb_file)
        write (stdout, '("Output csv file : ",a,"")')       trim(csv_file)
        write(stdout, '()')
        write (stdout, '("=== Algorithms ===")')
        write (stdout, '("Potential Energy      : Lennard Jones")')
        write (stdout, '("Thermostat correction : Berendsen")')
        write (stdout, '("Time step             : Velocity-Verlet")')
        write(stdout, '()')
    end subroutine print_infos

end module IO_Handler
