!!! File    : cuda_fortran.f90
!!! Purpose : a hand-written CUDA Fortran kernel and a cuBLAS call from Fortran
!!! Build   : nvfortran -O3 -cuda -cudalib=cublas cuda_fortran.f90
module kernels
  use cudafor
contains
  attributes(global) subroutine triad_k(a, b, c, s, n)
    real(8) :: a(*), b(*), c(*)
    real(8), value :: s
    integer(8), value :: n
    integer(8) :: i
    i = (blockidx%x - 1) * blockdim%x + threadidx%x
    if (i <= n) a(i) = b(i) + s * c(i)
  end subroutine triad_k
end module kernels

program cuda_fortran
  use cudafor
  use cublas
  use kernels
  implicit none
  integer(8), parameter :: n = 2_8**25
  integer, parameter :: m = 1536
  real(8), allocatable, device :: a(:), b(:), c(:)
  real(8), allocatable :: ha(:)
  real(4), allocatable, device :: p(:,:), q(:,:), r(:,:)
  real(4), allocatable :: hp(:,:), hr(:,:)
  integer(8) :: c0, c1, rate
  integer :: rep, istat
  real(8) :: best, t

  allocate(a(n), b(n), c(n), ha(n))
  b = 1.0d0
  c = 2.0d0
  best = huge(best)
  do rep = 1, 6
     call system_clock(c0, rate)
     call triad_k<<<int((n + 255) / 256), 256>>>(a, b, c, 3.0d0, n)
     istat = cudaDeviceSynchronize()
     call system_clock(c1)
     t = real(c1 - c0, 8) / real(rate, 8)
     if (rep > 1) best = min(best, t)
  end do
  ha = a
  print '(a,f12.6,a,es22.15)', 'RESULT kernel=cf_triad seconds=', best, ' check=', ha(n / 2)

  allocate(p(m, m), q(m, m), r(m, m), hp(m, m), hr(m, m))
  call random_number(hp)
  p = hp
  q = hp
  best = huge(best)
  do rep = 1, 6
     call system_clock(c0, rate)
     call cublasSgemm('N', 'N', m, m, m, 1.0, p, m, q, m, 0.0, r, m)
     istat = cudaDeviceSynchronize()
     call system_clock(c1)
     t = real(c1 - c0, 8) / real(rate, 8)
     if (rep > 1) best = min(best, t)
  end do
  hr = r
  print '(a,f12.6,a,es22.15)', 'RESULT kernel=cf_sgemm seconds=', best, ' check=', real(sum(hr(1:m:61, 1)), 8)
end program cuda_fortran
