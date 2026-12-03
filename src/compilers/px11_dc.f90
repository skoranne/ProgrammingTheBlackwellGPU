!!! File    : px11_dc.f90
!!! Purpose : an ISO Fortran routine with DO CONCURRENT, callable from C.
!!! Build   : nvfortran -O3 -stdpar=gpu -Minfo=stdpar,accel -c px11_dc.f90
subroutine dc_axpb(a, n, s, t) bind(C, name="dc_axpb")
  use iso_c_binding
  implicit none
  integer(c_int64_t), value :: n
  real(c_float), value :: s, t
  real(c_float) :: a(n)
  integer(c_int64_t) :: i
  do concurrent (i = 1:n)
     a(i) = s * a(i) + t
  end do
end subroutine dc_axpb
