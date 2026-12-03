!!! File    : px11_names.f90
!!! Purpose : what the linker sees for four kinds of Fortran procedure.
!!! Build   : nvfortran -c px11_names.f90 ; nm px11_names.o
subroutine plain_sub(x)            ! external procedure, default naming
  real :: x(*)
  x(1) = 0.0
end subroutine plain_sub

subroutine c_named(x) bind(C, name="c_named")   ! name fixed by the program
  use iso_c_binding
  real(c_float) :: x(*)
  x(1) = 0.0
end subroutine c_named

module px11_m
contains
  subroutine in_module(x)          ! module procedure
    real :: x(:)                   ! assumed shape: passed with a descriptor
    x(1) = 0.0
  end subroutine in_module
  subroutine in_module_c(x, n) bind(C)   ! bind(C) without name=: lower case
    use iso_c_binding
    integer(c_int), value :: n
    real(c_float) :: x(n)
    x(1) = 0.0
  end subroutine in_module_c
end module px11_m
