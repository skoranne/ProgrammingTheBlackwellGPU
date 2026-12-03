!!! File    : iso_kernels.f90
!!! Purpose : three kernels of the book in ISO Fortran only (no directives):
!!!           DO CONCURRENT with REDUCE, DO CONCURRENT over an array, MATMUL.
!!! GPU     : nvfortran -O3 -stdpar=gpu -gpu=nvlamath -cudalib=nvlamath iso_kernels.f90
!!! CPU     : nvfortran -O3 -stdpar=multicore iso_kernels.f90
program iso_kernels
  use iso_fortran_env
  implicit none
  integer(int64) :: n, i, c0, c1, rate
  integer :: m, rep
  real(real64) :: h, s, t, best
  real(real64), allocatable :: a(:), b(:), c(:)
  real(real32), allocatable :: p(:,:), q(:,:), r(:,:)

  ! --- pi : midpoint rule, 2**29 points --------------------------------
  n = 2_int64**29
  h = 1.0_real64 / real(n, real64)
  best = huge(best)
  do rep = 1, 3
     s = 0.0_real64
     call system_clock(c0, rate)
     do concurrent (i = 1:n) reduce(+:s)
        s = s + 4.0_real64 / (1.0_real64 + ((real(i, real64) - 0.5_real64) * h)**2)
     end do
     call system_clock(c1)
     best = min(best, real(c1 - c0, real64) / real(rate, real64))
  end do
  print '(a,f12.6,a,es22.15)', 'RESULT kernel=f_pi seconds=', best, ' check=', s * h

  ! --- triad : a = b + 3 c, 2**25 elements ------------------------------
  n = 2_int64**25
  allocate(a(n), b(n), c(n))
  do concurrent (i = 1:n)
     b(i) = real(iand(i - 1, 1023_int64), real64)
     c(i) = real(iand(ishft(i - 1, -3), 255_int64), real64)
  end do
  best = huge(best)
  do rep = 1, 5
     call system_clock(c0, rate)
     do concurrent (i = 1:n)
        a(i) = b(i) + 3.0_real64 * c(i)
     end do
     call system_clock(c1)
     best = min(best, real(c1 - c0, real64) / real(rate, real64))
  end do
  print '(a,f12.6,a,es22.15)', 'RESULT kernel=f_triad seconds=', best, ' check=', sum(a(1:n:4097))

  ! --- matmul intrinsic, 1536 x 1536 single precision -------------------
  m = 1536
  allocate(p(m, m), q(m, m), r(m, m))
  call random_number(p)
  call random_number(q)
  best = huge(best)
  do rep = 1, 4
     call system_clock(c0, rate)
     r = matmul(p, q)
     call system_clock(c1)
     t = real(c1 - c0, real64) / real(rate, real64)
     if (rep > 1) best = min(best, t)
  end do
  print '(a,f12.6,a,es22.15)', 'RESULT kernel=f_matmul seconds=', best, ' check=', real(sum(r(1:m:61, 1)), real64)
end program iso_kernels
