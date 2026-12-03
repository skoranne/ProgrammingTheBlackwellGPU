!!! File    : px08_portable.f90
!!! Purpose : pi and triad in a form that every Fortran 2008 compiler accepts.
!!!           There is no REDUCE clause: the interval is cut into 32768 chunks,
!!!           a DO CONCURRENT loop computes one partial sum per chunk into an
!!!           array by calling a pure function, and SUM adds them.
!!!           This is by hand what the compiler generates for REDUCE.
!!! gfortran : gfortran -O3 px08_portable.f90                       (serial)
!!!            gfortran -O3 -ftree-parallelize-loops=20 px08_portable.f90
!!! nvfortran: nvfortran -O3 -stdpar=gpu px08_portable.f90
!!!            nvfortran -O3 -stdpar=multicore px08_portable.f90
module px08_chunks
  use iso_fortran_env
  implicit none
contains
  pure function chunk_sum(k, len, h) result(t)
    integer(int64), intent(in) :: k, len
    real(real64), intent(in) :: h
    real(real64) :: t
    integer(int64) :: j
    t = 0.0_real64
    do j = (k - 1) * len + 1, k * len
       t = t + 4.0_real64 / (1.0_real64 + ((real(j, real64) - 0.5_real64) * h)**2)
    end do
  end function chunk_sum
end module px08_chunks

program px08_portable
  use iso_fortran_env
  use px08_chunks
  implicit none
  integer(int64), parameter :: nchunk = 32768
  integer(int64) :: n, i, k, c0, c1, rate
  integer :: rep
  real(real64) :: h, s, best
  real(real64), allocatable :: a(:), b(:), c(:), part(:)

  n = 2_int64**29
  h = 1.0_real64 / real(n, real64)
  allocate(part(nchunk))
  best = huge(best)
  do rep = 1, 3
     call system_clock(c0, rate)
     do concurrent (k = 1:nchunk)
        part(k) = chunk_sum(k, n / nchunk, h)
     end do
     s = sum(part)
     call system_clock(c1)
     best = min(best, real(c1 - c0, real64) / real(rate, real64))
  end do
  print '(a,f12.6,a,es22.15)', 'RESULT kernel=p_pi seconds=', best, ' check=', s * h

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
  print '(a,f12.6,a,es22.15)', 'RESULT kernel=p_triad seconds=', best, ' check=', sum(a(1:n:4097))
end program px08_portable
