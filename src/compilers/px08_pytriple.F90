!!! File    : px08_pytriple.F90
!!! Purpose : the counting loop of src/Chapter2/gen_pytriple.f90 (Pythagorean
!!!           triples with a, b, c <= N) in the three forms that file keeps:
!!!           default   : DO CONCURRENT over (c, b, a) with REDUCE
!!!           -DNESTED  : three nested DO CONCURRENT loops, each with REDUCE
!!!           -DOMPT    : the OpenMP target form that is active in the original
!!!           -DCALL    : test through the pure function CheckPTriple
!!!           N is 3000 instead of 50000 (27e9 tests; and N**2 must fit a
!!!           default integer, which 50000**2 does not).
module PythagoreanTriple
contains
  pure logical function CheckPTriple(a,b,c) result(retval)
    integer,intent(in) :: a,b,c
    retval = c**2 == a**2+b**2
  end function CheckPTriple
end module PythagoreanTriple

program px08_pytriple
  use iso_fortran_env
  use PythagoreanTriple
  implicit none
  integer, parameter :: N = 3000
  integer :: a, b, c, total_found, rep
  integer(int64) :: c0, c1, rate
  real(real64) :: best
  best = huge(best)
  do rep = 1, 3
     total_found = 0
     call system_clock(c0, rate)
#if defined(OMPT)
     !$omp target teams map(tofrom: total_found)
     !$omp distribute parallel do SIMD private(a,b,c) reduction(+: total_found)
     do c=1,N
        do b=1,N
           do a=1,N
              if( c**2 == a**2+b**2 ) total_found = total_found+1
           end do
        end do
     end do
     !$omp end target teams
#elif defined(NESTED)
     do concurrent(c=1:N) reduce(+:total_found)
        do concurrent(b=1:N) reduce(+:total_found)
           do concurrent(a=1:N) reduce(+:total_found)
              if( c**2 == a**2+b**2 ) total_found = total_found+1
           end do
        end do
     end do
#elif defined(CALL)
     do concurrent(c=1:N, b=1:N, a=1:N) reduce(+:total_found)
        if( CheckPTriple(a,b,c) ) total_found = total_found+1
     end do
#else
     do concurrent(c=1:N, b=1:N, a=1:N) reduce(+:total_found)
        if( c**2 == a**2+b**2 ) total_found = total_found+1
     end do
#endif
     call system_clock(c1)
     best = min(best, real(c1 - c0, real64) / real(rate, real64))
  end do
  print '(a,f12.6,a,i0)', 'RESULT kernel=pytriple seconds=', best, ' check=', total_found
end program px08_pytriple
