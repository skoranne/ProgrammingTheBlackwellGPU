!!! File    : px08_rayleigh_cublas.f90
!!! Purpose : the iteration of px08_rayleigh.F90 with device arrays and explicit
!!!           cuBLAS calls (DGEMV, DDOT, DSCAL) from CUDA Fortran
!!! Build   : nvfortran -O3 -cuda -cudalib=cublas px08_rayleigh_cublas.f90
program px08_rayleigh_cublas
  use cudafor
  use cublas
  use iso_fortran_env
  implicit none
  integer, parameter :: n = 8192, iters = 50
  real(real64), allocatable, device :: matrix(:,:), v(:), v_new(:)
  real(real64), allocatable :: hm(:,:)
  real(real64) :: lambda, t
  integer :: i, j, iter, istat
  integer(int64) :: c0, c1, rate

  allocate(matrix(n, n), v(n), v_new(n), hm(n, n))
  do j = 1, n
     do i = 1, n
        hm(i, j) = 1.0_real64 / real(i + j - 1, real64)
     end do
  end do
  matrix = hm
  v = 1.0_real64 / sqrt(real(n, real64))
  lambda = 0.0_real64
  istat = cudaDeviceSynchronize()
  call system_clock(c0, rate)
  do iter = 1, iters
     call cublasDgemv('N', n, n, 1.0_real64, matrix, n, v, 1, 0.0_real64, v_new, 1)
     lambda = cublasDdot(n, v, 1, v_new, 1)
     t = cublasDdot(n, v_new, 1, v_new, 1)
     v = v_new
     call cublasDscal(n, 1.0_real64 / sqrt(t), v, 1)
  end do
  istat = cudaDeviceSynchronize()
  call system_clock(c1)
  print '(a,f12.6,a,es22.15)', 'RESULT kernel=rayleigh_cublas seconds=', &
       real(c1 - c0, real64) / real(rate, real64), ' check=', lambda
end program px08_rayleigh_cublas
