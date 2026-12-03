!!! File    : px11_f2c.f90
!!! Purpose : CUDA Fortran calls a CUDA C++ kernel (px11_lib.cu) on a device
!!!           array through iso_c_binding, then runs its own kernel on it.
!!! Build   : nvcc -O3 -arch=sm_121 -c px11_lib.cu -o px11_lib.o
!!!           nvfortran -O3 -cuda px11_f2c.f90 px11_lib.o -c++libs -lcuda -o px11_f2c
module px11_k
  use cudafor
  use iso_c_binding
  interface
     ! void px11_scale_f(float *a, const long *n, const float *s)
     subroutine px11_scale_f(a, n, s) bind(C, name="px11_scale_f")
       import :: c_float, c_long
       real(c_float), device :: a(*)
       integer(c_long) :: n
       real(c_float) :: s
     end subroutine px11_scale_f
     ! int px11_scale(float *a, long n, float s, void *stream)
     integer(c_int) function px11_scale(a, n, s, stream) bind(C, name="px11_scale")
       import :: c_float, c_long, c_int, c_ptr
       real(c_float), device :: a(*)
       integer(c_long), value :: n
       real(c_float), value :: s
       type(c_ptr), value :: stream
     end function px11_scale
     type(c_ptr) function px11_context() bind(C, name="px11_context")
       import :: c_ptr
     end function px11_context
     integer(c_int) function px11_pointer_type(a) bind(C, name="px11_pointer_type")
       import :: c_float, c_int
       real(c_float), device :: a(*)
     end function px11_pointer_type
  end interface
contains
  attributes(global) subroutine addone_k(a, n)
    real(4) :: a(*)
    integer(8), value :: n
    integer(8) :: i
    i = (blockidx%x - 1) * blockdim%x + threadidx%x
    if (i <= n) a(i) = a(i) + 1.0
  end subroutine addone_k
end module px11_k

program px11_f2c
  use px11_k
  implicit none
  integer(8), parameter :: n = 2_8**24
  real(4), allocatable, device :: a(:)
  real(4), allocatable :: h(:)
  integer :: istat
  integer(c_long) :: nn
  allocate(a(n), h(n))
  nn = n
  a = 1.0
  print '(a,i0,a)', 'pointer type seen by the C++ library: ', px11_pointer_type(a), ' (2 = device)'
  print '(a,z16)', 'context seen by the C++ library: ', transfer(px11_context(), 0_8)
  call px11_scale_f(a, nn, 3.0)                                   ! C++ kernel:   3
  call addone_k<<<int((n + 255) / 256), 256>>>(a, n)              ! Fortran:      4
  istat = px11_scale(a, nn, 0.5, c_null_ptr)                      ! C++ kernel:   2
  istat = cudaDeviceSynchronize()
  h = a
  print '(a,f6.2,a,f6.2,a,i0)', 'RESULT kernel=f2c min=', minval(h), ' max=', maxval(h), ' launch_error=', istat
end program px11_f2c
