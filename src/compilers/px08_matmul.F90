!!! File    : px08_matmul.F90
!!! Purpose : where does r = matmul(p, q) run?  One source, several builds.
!!!           -DCT      : use cutensorex (array intrinsics mapped to cuTENSOR)
!!!           -DDEV     : p, q, r carry the CUDA Fortran device attribute
!!!           -DMANAGED : p, q, r carry the CUDA Fortran managed attribute
!!!           -DWP=8    : real(8) instead of real(4)
!!!           -DSYNC    : call cudaDeviceSynchronize() after the fill and after
!!!                       each product (needed whenever the work may be on the
!!!                       device: the cutensorex operations return early)
!!! The program prints the best of 5 timed products after one untimed product.
#ifndef WP
#define WP 4
#endif
program px08_matmul
#ifdef CT
  use cutensorex
#endif
#ifdef SYNC
  use cudafor
#endif
  implicit none
  integer, parameter :: m = 1536
#ifdef DEV
  real(WP), allocatable, device :: p(:,:), q(:,:), r(:,:)
#elif defined(MANAGED)
  real(WP), allocatable, managed :: p(:,:), q(:,:), r(:,:)
#else
  real(WP), allocatable :: p(:,:), q(:,:), r(:,:)
#endif
  real(WP), allocatable :: hp(:,:), hq(:,:), hr(:,:)
  integer(8) :: c0, c1, rate
  integer :: rep, istat
  real(8) :: best, t

  allocate(p(m, m), q(m, m), r(m, m), hp(m, m), hq(m, m), hr(m, m))
  call random_number(hp)
  call random_number(hq)
#ifdef SYNC
  istat = cudaDeviceSynchronize()
#endif
  p = hp
  q = hq
  best = huge(best)
  do rep = 1, 6
     call system_clock(c0, rate)
     r = matmul(p, q)
#ifdef SYNC
     istat = cudaDeviceSynchronize()
#endif
     call system_clock(c1)
     t = real(c1 - c0, 8) / real(rate, 8)
     if (rep > 1) best = min(best, t)
  end do
  hr = r
#ifdef SYNC
  istat = cudaDeviceSynchronize()
#endif
  print '(a,i1,a,f12.6,a,es22.15)', 'RESULT kernel=matmul_r', WP, ' seconds=', best, &
       ' check=', real(sum(hr(1:m:61, 1)), 8)
end program px08_matmul
