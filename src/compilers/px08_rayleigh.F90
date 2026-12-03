!!! File    : px08_rayleigh.F90
!!! Purpose : the Rayleigh (power) iteration of src/Chapter1/eig.f90, lines
!!!           135-147, on a real symmetric matrix of order 8192 for a fixed
!!!           number of 50 iterations, so that the builds can be timed.
!!!           default  : v_new = matmul(matrix, v); lambda = dot_product(v, v_new)
!!!           -DDC     : the product written as DO CONCURRENT over the rows
!!!           -DCT     : use cutensorex (build with -cuda -cudalib=cutensor); the
!!!                      vectors are declared as n x 1 matrices, because the
!!!                      module overloads MATMUL for two rank-2 arguments only
program px08_rayleigh
#ifdef CT
  use cutensorex
  use cudafor
#endif
  use iso_fortran_env
  implicit none
  integer, parameter :: n = 8192, iters = 50
#ifdef CT
  real(real64), allocatable :: matrix(:,:), v(:,:), v_new(:,:)
#else
  real(real64), allocatable :: matrix(:,:), v(:), v_new(:)
#endif
  real(real64) :: lambda, t
  integer :: i, j, iter, istat
  integer(int64) :: c0, c1, m0, m1, mm, rate

#ifdef CT
  allocate(matrix(n, n), v(n, 1), v_new(n, 1))
  do j = 1, n
     do i = 1, n
        matrix(i, j) = 1.0_real64 / real(i + j - 1, real64)
     end do
  end do
#else
  allocate(matrix(n, n), v(n), v_new(n))
  do concurrent (j = 1:n, i = 1:n)
     matrix(i, j) = 1.0_real64 / real(i + j - 1, real64)   ! Hilbert matrix
  end do
#endif
  v = 1.0_real64 / sqrt(real(n, real64))
  lambda = 0.0_real64
  mm = 0
#ifdef CT
  istat = cudaDeviceSynchronize()
#endif
  call system_clock(c0, rate)
  do iter = 1, iters
#ifdef DC
     do concurrent (i = 1:n) local(t)
        t = 0.0_real64
        do j = 1, n
           t = t + matrix(i, j) * v(j)
        end do
        v_new(i) = t
     end do
     lambda = 0.0_real64
     do concurrent (i = 1:n) reduce(+:lambda)
        lambda = lambda + v(i) * v_new(i)
     end do
     t = 0.0_real64
     do concurrent (i = 1:n) reduce(+:t)
        t = t + v_new(i) * v_new(i)
     end do
     t = sqrt(t)
     do concurrent (i = 1:n)
        v(i) = v_new(i) / t
     end do
#else
     call system_clock(m0)
     v_new = matmul(matrix, v)
#ifdef CT
     istat = cudaDeviceSynchronize()
#endif
     call system_clock(m1)
     mm = mm + (m1 - m0)
#ifdef CT
     lambda = sum(v(:, 1) * v_new(:, 1))
     t = sum(v_new(:, 1) * v_new(:, 1))
     do i = 1, n
        v(i, 1) = v_new(i, 1) / sqrt(t)
     end do
#else
     lambda = dot_product(v, v_new)
     t = dot_product(v_new, v_new)
     v = v_new / sqrt(t)
#endif
#endif
  end do
#ifdef CT
  istat = cudaDeviceSynchronize()
#endif
  call system_clock(c1)
  print '(a,f12.6,a,es22.15)', 'RESULT kernel=rayleigh seconds=', &
       real(c1 - c0, real64) / real(rate, real64), ' check=', lambda
  print '(a,f12.6)', 'RESULT kernel=rayleigh_matmul_part seconds=', real(mm, real64) / real(rate, real64)
end program px08_rayleigh
