!!! File    : px08_sgemm_host.f90
!!! Purpose : the 1536 x 1536 product through the BLAS routine SGEMM on the host
!!! Build   : nvfortran -O3 -Mnvpl=blas px08_sgemm_host.f90     (NVPL BLAS)
!!!           nvfortran -O3 px08_sgemm_host.f90 -lblas           (reference BLAS of the SDK)
program px08_sgemm_host
  implicit none
  integer, parameter :: m = 1536
  real(4), allocatable :: p(:,:), q(:,:), r(:,:)
  integer(8) :: c0, c1, rate
  integer :: rep
  real(8) :: best, t
  external :: sgemm
  allocate(p(m, m), q(m, m), r(m, m))
  call random_number(p)
  call random_number(q)
  best = huge(best)
  do rep = 1, 6
     call system_clock(c0, rate)
     call sgemm('N', 'N', m, m, m, 1.0, p, m, q, m, 0.0, r, m)
     call system_clock(c1)
     t = real(c1 - c0, 8) / real(rate, 8)
     if (rep > 1) best = min(best, t)
  end do
  print '(a,f12.6,a,es22.15)', 'RESULT kernel=sgemm_host seconds=', best, &
       ' check=', real(sum(r(1:m:61, 1)), 8)
end program px08_sgemm_host
