module IO_Handler
    use Utils
    use Constants, only: Lx, Ly, Lz
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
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

    !> @brief Reads and parses a .xyz file into particle positions
    !>
    !> Expected layout (see README):
    !>   - line 1      : header; validated as a particle count if it is a
    !>                   bare integer, otherwise ignored ("0 1" is decorative)
    !>   - lines 2..   : `<type> x y z` records, the type column is ignored
    !>
    !> Malformed input stops the program with a message naming the offending
    !> line or particle: bad records, non-finite coordinates, a header count
    !> inconsistent with the file, and duplicate positions (README forbids two
    !> particles at the same place).
    !>
    !> @param[in] filename A string that represents the path to the .xyz file
    !> @param[in] size     The number of particles to read (first <size> records)
    !> @param[inout] x,y,z 1D arrays that will contain the position of the particles after parsing
    !>
    subroutine parse_file(filename, size, x, y, z)
        integer, intent(in) :: size
        character(len=*), intent(in) :: filename
        real(pr), dimension(size), intent(inout) :: x, y, z

        integer :: type_id
        real(pr) :: t1, t2, t3
        integer :: fd, i, io_stat ! File infos related
        integer :: line_no        ! Current file line, 1-based
        integer :: declared_count ! Particle count declared in the header, if any
        integer :: file_records   ! Number of particle records actually in the file
        logical :: header_is_count
        character(len=255) :: header_line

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

        ! Header line (line 1)
        read(fd, '(A)', iostat=io_stat) header_line
        if (io_stat /= 0) then
            write(stderr, '("Error: file ", a, " is empty (missing header line)")') trim(filename)
            error stop 1
        end if
        line_no = 1

        ! If the header is a bare integer particle count, it must agree with
        ! the number of particles requested and with the file itself.
        call header_declares_count(header_line, declared_count, header_is_count)
        if (header_is_count) then
            file_records = count_lines(filename) - 1
            if (declared_count < size) then
                write(stderr, '("Error: header of ", a, " declares ", i0, " particles but ", i0, &
                               & " were requested")') trim(filename), declared_count, size
                error stop 1
            else if (declared_count /= file_records) then
                write(stderr, '("Error: header of ", a, " declares ", i0, " particles but the file ", &
                               & "contains ", i0, " records")') trim(filename), declared_count, file_records
                error stop 1
            end if
        end if

        ! Parse actual content of the file
        do i=1, size
            line_no = line_no + 1
            read(fd, *, iostat=io_stat) type_id, t1, t2, t3
            if (io_stat /= 0) then
                if (io_stat < 0) then
                    write(stderr, '("Error: file ", a, " ended at line ", i0, " (expected ", i0, &
                                   & " particles)")') trim(filename), line_no, size
                else
                    write(stderr, '("Error: malformed line ", i0, " in ", a, &
                                   & " (expected: <type> x y z)")') line_no, trim(filename)
                end if
                error stop 1
            end if

            if (.not. ieee_is_finite(t1) .or. .not. ieee_is_finite(t2) .or. &
                .not. ieee_is_finite(t3)) then
                write(stderr, '("Error: non-finite coordinate at line ", i0, " of ", a)') &
                       line_no, trim(filename)
                error stop 1
            end if

            x(i) = t1; y(i) = t2; z(i) = t3
        end do
        close(fd)

        call check_duplicate_particles(size, x, y, z)
        call warn_particles_out_of_box(size, x, y, z)
    end subroutine parse_file

    !> @brief Tells whether a header line is a bare integer particle count
    !>
    !> xyz headers are either a particle count ("864") or a free-form comment
    !> (here the placeholder "0 1"). Only the bare-count form is validated:
    !> exactly one integer token and nothing else.
    !>
    !> @param[in] line     The header line content
    !> @param[out] count   The declared particle count if the header is a bare count
    !> @param[out] is_count True if the header is a bare integer count
    !>
    subroutine header_declares_count(line, count, is_count)
        character(len=*), intent(in) :: line
        integer, intent(out) :: count
        logical, intent(out) :: is_count

        integer :: io_stat, dummy

        is_count = .false.
        if (len_trim(line) == 0) return

        read(line, *, iostat=io_stat) count
        if (io_stat /= 0) return           ! not even a single integer

        read(line, *, iostat=io_stat) count, dummy
        if (io_stat == 0) return           ! a second token exists -> not a bare count

        is_count = .true.
    end subroutine header_declares_count

    !> @brief Rejects two particles occupying the same position (README)
    !>
    !> It is physically wrong to have two particles at the same place.
    !> O(N^2) pairwise scan, one-time cost at startup; acceptable for the
    !> input sizes this program targets.
    !>
    !> @param[in] n Number of particles
    !> @param[in] x,y,z Position component arrays
    !>
    subroutine check_duplicate_particles(n, x, y, z)
        integer, intent(in) :: n
        real(pr), dimension(n), intent(in) :: x, y, z

        real(pr), parameter :: tol = 1.0e-10_pr
        integer :: i, j
        real(pr) :: dx, dy, dz

        do i = 1, n
            do j = i + 1, n
                dx = x(i) - x(j)
                dy = y(i) - y(j)
                dz = z(i) - z(j)
                if (dx*dx + dy*dy + dz*dz <= tol*tol) then
                    write(stderr, '("Error: particles ", i0, " and ", i0, &
                                   & " occupy the same position (within ", g0.1, ")")') i, j, tol
                    error stop 1
                end if
            end do
        end do
    end subroutine check_duplicate_particles

    !> @brief Warns when initial positions lie outside the periodic box
    !>
    !> The periodic box spans [-L/2, L/2) on every axis. Positions outside are
    !> folded back by fix_coordinates at the first recalibration step, so this
    !> is informational, not fatal.
    !>
    !> @param[in] n Number of particles
    !> @param[in] x,y,z Position component arrays
    !>
    subroutine warn_particles_out_of_box(n, x, y, z)
        integer, intent(in) :: n
        real(pr), dimension(n), intent(in) :: x, y, z

        real(pr), parameter :: half_Lx = Lx/2.0_pr, half_Ly = Ly/2.0_pr, half_Lz = Lz/2.0_pr
        integer :: i, n_out, n_listed

        n_out = 0
        n_listed = 0
        do i = 1, n
            if (abs(x(i)) > half_Lx .or. abs(y(i)) > half_Ly .or. abs(z(i)) > half_Lz) then
                n_out = n_out + 1
                if (n_listed < 5) then
                    write(stderr, '("  particle ", i0, " at (", g0.4, ", ", g0.4, ", ", g0.4, ")")') &
                           i, x(i), y(i), z(i)
                    n_listed = n_listed + 1
                end if
            end if
        end do
        if (n_out > 0) then
            write(stderr, '("Warning: ", i0, " particle(s) start outside the periodic box [-L/2, L/2)")') n_out
            write(stderr, '("         these positions are folded back at the first recalibration step")')
        end if
    end subroutine warn_particles_out_of_box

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
