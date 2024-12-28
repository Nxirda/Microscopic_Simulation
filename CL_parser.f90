module CL_Parser
    use, intrinsic :: iso_fortran_env, only: stderr => error_unit,  &
                                             stdout => output_unit
    implicit none
    
    character(len=255) :: output_file 
    character(len=255) :: input_file  
    integer :: nb_particles         
    logical :: verbose              
    character(len=255) :: program_name

contains

    subroutine print_helper
        write(stderr, '("Usage is : ", a," [-h] [-v] [-i] [-o] [-n]")') trim(program_name)
        write(stderr, *)
        write(stderr, '("Options :")')
        write(stderr, '("-h, --help           Show this message and exit")')
        write(stderr, '("-v, --verbose        Enable verbose output")')
        write(stderr, '("-i, --input_file     Sets the input file")')
        write(stderr, '("-o, --output_file    Sets the output file")')
        write(stderr, '("-n, --nb_particles   Numbers of particles to use in the simulation")')
        stop 0
    end subroutine print_helper

    subroutine parse_cl
        integer :: nb_args, i

        character(len=255) :: cmd
        character(len=255) :: arg
        verbose = .false.
        
        i = 1 
        
        call get_command_argument(0, program_name)
        program_name = trim(program_name)

        nb_args = command_argument_count() 

        if (nb_args .EQ. 0) then
            nb_particles    = 0
            input_file      = ""
            output_file     = ""
            return 
        else        
            ! +1 needed for argv[0]
            nb_args = nb_args + 1
        endif

        do while (i < nb_args)
            call get_command_argument(i, cmd)

            i = i+1
            cmd = trim(cmd)
            
            if      ((cmd == "-v") .OR. (cmd == "--verbose")) then
                verbose = .true.

            else if ((cmd == "-h") .OR. (cmd == "--help")) then
                call print_helper
            
            else if ((cmd == "-i") .OR. (cmd == "--input_file")) then
                call get_command_argument(i, arg)
                input_file = trim(arg)
                i = i+1
            
            else if ((cmd == "-o") .OR. (cmd == "--output_file")) then
                call get_command_argument(i, arg)
                output_file = trim(arg)
                i = i+1
            
            else if ((cmd == "-n") .OR. (cmd == "--nb_particles")) then
                call get_command_argument(i, arg)
                read(arg, *) nb_particles
                i = i+1
            
            else
                write(stderr, '("Error : Unkown flag : ", a, ", aborting")') cmd
                stop 1

            end if

        end do
    end subroutine parse_cl

end module CL_Parser
