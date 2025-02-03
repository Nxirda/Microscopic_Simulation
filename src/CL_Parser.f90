module CL_Parser
    use Utils
    implicit none
    
    character(len=255) :: output_file 
    character(len=255) :: input_file  
    character(len=255) :: program_name
    
    integer :: nb_particles, simulation_steps, thermostat_steps, output_frequency
    logical :: verbose, cut_off_flag      

contains

    subroutine print_helper
        write(stderr, '("Usage is : ", a," [-h]")') trim(program_name)
        write(stderr, *)
        write(stderr, '("Options :")')
        write(stderr, '("-h, --help                     | Show this message and exit")')
        write(stderr, '("-v, --verbose                  | Enable verbose output                                 (default : off)")')
        write(stderr, '("-i, --input_file   <filename>  | Sets the input file")')
        write(stderr, '("-o, --output_file  <filename>  | Sets the output file")')
        write(stderr, *)
        write(stderr, '("Simulation Parameters :")')
        write(stderr, '("-n, --nb_particles     <int>   | Numbers of particles to use in the simulation         (default :  1k)")')
        write(stderr, '("-s, --simulation_steps <int>   | Number of simulation steps to run                     (default : 100)")')
        write(stderr, '("-t, --thermostat_steps <int>   | Number of steps between two themostats application    (default :   5)")')
        write(stderr, '("-f, --output_frequency <int>   | How many time steps between two outputs in pdb file   (default :   5)")')
        write(stderr, '("-c, --cut_off_radius   <bool>  | Whether to activate cutt of radius or not             (default :  on)")')
        stop 
    end subroutine print_helper

    subroutine parse_cl
        integer :: nb_args, i

        character(len=255) :: cmd
        character(len=255) :: arg

        ! Settings default parameters
        verbose         = .false.
        input_file      = ""
        output_file     = ""
       
        ! Simulation default parameters
        nb_particles        = -1
        cut_off_flag        = .true.
        simulation_steps    = 100
        thermostat_steps    = 5
        output_frequency    = 5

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
                input_file = trim(arg)
                i = i+1
            !===================================================================
            else if ((cmd == "-o") .OR. (cmd == "--output_file")) then
                call get_command_argument(i, arg)
                output_file = trim(arg)
                i = i+1
            !===================================================================
            else if ((cmd == "-n") .OR. (cmd == "--nb_particles")) then
                call get_command_argument(i, arg)
                read(arg, *) nb_particles
                i = i+1
            !===================================================================
            else if((cmd == "-s") .OR. (cmd == "--simulation_steps")) then
                call get_command_argument(i, arg)
                read(arg, *) simulation_steps
                i = i+1
            !===================================================================
            else if((cmd == "-f") .OR. (cmd == "--output_frequency")) then
                call get_command_argument(i, arg)
                read(arg, *) output_frequency
                i = i+1
            !===================================================================
            else if ((cmd == "-c") .OR. (cmd == "--cut_off_radius")) then
                call get_command_argument(i, arg)
                if(arg == "on") then
                    cut_off_flag = .true. 
                else if (arg == "off") then
                    cut_off_flag = .false.
                else 
                    write(stderr, '("Error: cut off radius value shall be on/off")')
                end if
            !===================================================================
            else if((cmd == "-t") .OR. (cmd == "--themostat_steps")) then
                call get_command_argument(i, arg)
                read(arg, *) thermostat_steps
                i = i+1
            !=================================================================== 
            else
                write(stderr, '("Error: Unkown flag : ", a, ", aborting")') cmd
                stop 1
            end if
        end do
    end subroutine parse_cl

end module CL_Parser
