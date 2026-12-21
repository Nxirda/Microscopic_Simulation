module CL_Parser
    use Utils
    implicit none
    
    character(len=255) :: pdb_file
    character(len=255) :: csv_file
    character(len=255) :: input_file  
    character(len=255) :: program_name
    
    integer :: nb_particles, simulation_steps, recalibration_steps, output_frequency
    logical :: verbose 

    private
    public :: input_file, pdb_file, csv_file,                     &
              nb_particles, simulation_steps, recalibration_steps, &
              output_frequency, verbose, parse_cl, print_helper

contains

    !> @brief Print the helper in the command line 
    !>
    subroutine print_helper
        write(stderr, '("Usage is : ", a," [-h]")') trim(program_name)
        write(stderr, *)
        write(stderr, '("Options :")')
        write(stderr, '("-h, --help                     | Show this message and exit")')
        write(stderr, '("-v, --verbose                  | Enable verbose output                                 (default : off)")')
        write(stderr, '("-i, --input_file <filename>    | Sets the input file")')
        write(stderr, '("-pf, --pdb_file  <filename>    | Sets the output pdb file")')
        write(stderr, '("-cf, --csv_file  <filename>    | Sets the output csv file")')
        write(stderr, *)
        write(stderr, '("Simulation Parameters :")')
        write(stderr, '("-n, --nb_particles        <int>| Numbers of particles to use in the simulation (default : all in file)")')
        write(stderr, '("-s, --simulation_steps    <int>| Number of simulation steps to run             (default : 300)")')
        write(stderr, '("-r, --recalibration_steps <int>| Number of steps between two recalibration steps (default : 20)")')
        write(stderr, '("-f, --output_frequency    <int>| Number of time steps between two outputs      (default : 10)")')
        write(stderr, *)
        stop 0
    end subroutine print_helper

    !> @brief parses the command line 
    !>
    !> Arguments given by the user are parsed here,
    !> the goal is to provide a way to manipulate the simulation by using 
    !> runtime flags for various parameters
    !> 
    subroutine parse_cl
        integer :: nb_args, i

        character(len=255) :: cmd
        character(len=255) :: arg

        ! Settings default parameters
        verbose         = .false.
        input_file      = ""
        pdb_file        = ""
        csv_file        = ""

        ! Simulation default parameters
        nb_particles        = -1
        simulation_steps    = 300
        recalibration_steps = 20
        output_frequency    = 10

        i = 1 
        
        call get_command_argument(0, program_name)
        program_name = trim(program_name)

        nb_args = command_argument_count() 

        if (nb_args > 0) then
            ! +1 needed for argv[0]
            nb_args = nb_args + 1
        endif

        do while (i < nb_args)
            call get_command_argument(i, cmd)

            i = i+1
            cmd = trim(cmd)
            !===================================================================
            if      ((cmd == "-v") .OR. (cmd == "--verbose")) then
                verbose = .true.
            !===================================================================
            else if ((cmd == "-h") .OR. (cmd == "--help")) then
                call print_helper
            !===================================================================
            else if ((cmd == "-i") .OR. (cmd == "--input_file")) then
                call get_command_argument(i, arg)
                call check_argument_exists(cmd, arg)
                input_file = trim(arg)
                i = i+1
            !===================================================================
            else if ((cmd == "-pf") .OR. (cmd == "--pdb_file")) then
                call get_command_argument(i, arg)
                call check_argument_exists(cmd, arg)
                pdb_file = trim(arg)
                i = i+1
            !===================================================================
            else if ((cmd == "-cf") .OR. (cmd == "--csv_file")) then
                call get_command_argument(i, arg)
                call check_argument_exists(cmd, arg)
                csv_file = trim(arg)
                i = i+1
            !===================================================================
            else if ((cmd == "-n") .OR. (cmd == "--nb_particles")) then
                call get_command_argument(i, arg)
                call parse_int_argument(cmd, arg, nb_particles, 1)
                i = i+1
            !===================================================================
            else if((cmd == "-s") .OR. (cmd == "--simulation_steps")) then
                call get_command_argument(i, arg)
                call parse_int_argument(cmd, arg, simulation_steps, 1)
                i = i+1
            !===================================================================
            else if((cmd == "-f") .OR. (cmd == "--output_frequency")) then
                call get_command_argument(i, arg)
                call parse_int_argument(cmd, arg, output_frequency, 1)
                i = i+1
            !===================================================================
            else if((cmd == "-r") .OR. (cmd == "--recalibration_steps")) then
                call get_command_argument(i, arg)
                call parse_int_argument(cmd, arg, recalibration_steps, 1)
                i = i+1
            !=================================================================== 
            else
                write(stderr, '("Error: Unkown flag : ", a, ", aborting")') cmd
                error stop 1
            end if
        end do
    end subroutine parse_cl

    !> @brief Rejects flags that are not followed by a value
    !>
    !> @param[in] flag The flag as typed, used in the error message
    !> @param[in] arg  The raw argument; an empty string means a missing value
    !>
    subroutine check_argument_exists(flag, arg)
        character(len=*), intent(in) :: flag, arg

        if (len_trim(arg) == 0) then
            write(stderr, '("Error: missing argument for flag ", a)') trim(flag)
            error stop 1
        end if
    end subroutine check_argument_exists

    !> @brief Parses and range-checks an integer command-line argument
    !>
    !> Stops with a clear message when the value is absent, not an integer,
    !> or below the allowed minimum.
    !>
    !> @param[in] flag      The flag as typed, used in error messages
    !> @param[in] arg       The raw argument string
    !> @param[out] value    The parsed integer
    !> @param[in] min_value Smallest accepted value
    !>
    subroutine parse_int_argument(flag, arg, value, min_value)
        character(len=*), intent(in) :: flag, arg
        integer, intent(out) :: value
        integer, intent(in) :: min_value

        integer :: io_stat

        call check_argument_exists(flag, arg)

        read(arg, *, iostat=io_stat) value
        if (io_stat /= 0) then
            write(stderr, '("Error: invalid integer for flag ", a, ": ", a)') &
                   trim(flag), '"' // trim(arg) // '"'
            error stop 1
        end if

        if (value < min_value) then
            write(stderr, '("Error: flag ", a, " must be >= ", i0, " (got ", i0, ")")') &
                   trim(flag), min_value, value
            error stop 1
        end if
    end subroutine parse_int_argument

end module CL_Parser
