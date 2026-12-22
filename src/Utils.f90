module Utils
  use, intrinsic :: iso_fortran_env, only:  pr      => REAL64,      &
                                            stderr  => error_unit,  &
                                            stdout  => output_unit
  private
  public :: pr, stderr, stdout
end module Utils
