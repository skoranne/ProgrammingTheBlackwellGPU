!!! File    : px08_acc.f90
!!! Purpose : the pi and triad kernels of iso_kernels.f90 with OpenACC directives
!!! GPU     : nvfortran -O3 -acc=gpu -Minfo=accel px08_acc.f90
!!! CPU     : nvfortran -O3 -acc=multicore px08_acc.f90
program px08_acc
  use iso_fortran_env
  implicit none
  integer(int64) :: n, i, c0, c1, rate
  integer :: rep
  real(real64) :: h, s, best
  real(real64), allocatable :: a(:), b(:), c(:)

  n = 2_int64**29
  h = 1.0_real64 / real(n, real64)
  best = huge(best)
  do rep = 1, 3
     s = 0.0_real64
     call system_clock(c0, rate)
     !$acc parallel loop reduction(+:s)
     do i = 1, n
        s = s + 4.0_real64 / (1.0_real64 + ((real(i, real64) - 0.5_real64) * h)**2)
     end do
     call system_clock(c1)
     best = min(best, real(c1 - c0, real64) / real(rate, real64))
  end do
  print '(a,f12.6,a,es22.15)', 'RESULT kernel=acc_pi seconds=', best, ' check=', s * h

  n = 2_int64**25
  allocate(a(n), b(n), c(n))
  call system_clock(c0, rate)
  !$acc data create(a, b, c)
  call system_clock(c1)
  print '(a,f12.6)', 'RESULT kernel=acc_data_entry seconds=', real(c1 - c0, real64) / real(rate, real64)
  !$acc parallel loop
  do i = 1, n
     b(i) = real(iand(i - 1, 1023_int64), real64)
     c(i) = real(iand(ishft(i - 1, -3), 255_int64), real64)
  end do
  best = huge(best)
  do rep = 1, 5
     call system_clock(c0, rate)
     !$acc parallel loop
     do i = 1, n
        a(i) = b(i) + 3.0_real64 * c(i)
     end do
     call system_clock(c1)
     best = min(best, real(c1 - c0, real64) / real(rate, real64))
  end do
  call system_clock(c0, rate)
  !$acc update host(a)
  call system_clock(c1)
  print '(a,f12.6)', 'RESULT kernel=acc_update_host seconds=', real(c1 - c0, real64) / real(rate, real64)
  !$acc end data
  print '(a,f12.6,a,es22.15)', 'RESULT kernel=acc_triad seconds=', best, ' check=', sum(a(1:n:4097))
end program px08_acc
