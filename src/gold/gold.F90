!!! File    : gold.F90
!!! Purpose : correlation spectrum of a Gold family in ISO Fortran.  The loop
!!!           over all ordered pairs of sequences is one DO CONCURRENT with
!!!           REDUCE locality (Fortran 2023); nothing in the source names a GPU.
!!! GPU     : nvfortran -O3 -stdpar=gpu       gold.F90 -o gold_f_gpu
!!! CPU     : nvfortran -O3 -stdpar=multicore gold.F90 -o gold_f_mc
!!! Older compilers without REDUCE (gfortran < 15): add -DNO_REDUCE; the
!!! per-pair results then go to an array that SUM reduces.
!!! Usage   : gold_f_gpu [n=10] [repetitions=3]
module gold_mod
  use iso_fortran_env, only: int64, int32, real64
  implicit none
  integer, parameter :: i8 = int64
contains
  ! m-sequence of degree n: Fibonacci LFSR, all-ones start, output last stage
  subroutine mseq(n, taps, s)
    integer, intent(in) :: n, taps(:)
    integer, intent(out) :: s(0:)
    integer :: r(n), i, fb
    r = 1
    do i = 0, 2**n - 2
       s(i) = r(n)
       fb = 0
       fb = ieor(fb, r(taps(1)))
       fb = ieor(fb, r(taps(2)))
       r(2:n) = r(1:n-1)
       r(1) = fb
    end do
  end subroutine mseq

  ! the K sequences, packed 64 chips per word and stored twice in a row
  subroutine family(n, nn, k, w, w2, t, lastmask, d)
    integer, intent(in) :: n
    integer, intent(out) :: nn, k, w, w2, t
    integer(i8), intent(out) :: lastmask
    integer(i8), allocatable, intent(out) :: d(:,:)
    integer, allocatable :: u(:), v(:)
    integer :: taps(2), q, c, i, tt, bit, tail
    select case (n)
    case (5);  taps = [3, 5];  q = 3
    case (6);  taps = [5, 6];  q = 5
    case (7);  taps = [6, 7];  q = 3
    case (9);  taps = [5, 9];  q = 3
    case (10); taps = [3, 10]; q = 65        ! GPS C/A: G2 = G1 decimated by 65
    case (11); taps = [9, 11]; q = 3
    case default; stop 'degree not supported'
    end select
    nn = 2**n - 1;  k = 2**n + 1
    w = (nn + 63) / 64;  w2 = (2 * nn + 63) / 64 + 1
    t = 1 + 2**((n + merge(1, 2, mod(n, 2) == 1)) / 2)
    tail = nn - 64 * (w - 1)
    lastmask = merge(-1_i8, shiftl(1_i8, tail) - 1_i8, tail == 64)
    allocate(u(0:nn-1), v(0:nn-1), d(0:w2-1, 0:k-1))
    call mseq(n, taps, u)
    v = [(u(mod(int(q, i8) * i, int(nn, i8))), i = 0, nn - 1)]
    d = 0
    do c = 0, k - 1
       do i = 0, 2 * nn - 1
          tt = mod(i, nn)
          if (c == 0) then;      bit = u(tt)
          else if (c == 1) then; bit = v(tt)
          else;                  bit = ieor(u(tt), v(mod(tt + c - 2, nn)))
          end if
          if (bit == 1) d(i / 64, c) = ibset(d(i / 64, c), mod(i, 64))
       end do
    end do
  end subroutine family

  ! counts of the five correlation classes for ordered pair p (0-based)
  pure function pair_counts(p, d, nn, k, w, t, lastmask) result(v)
    integer(i8), intent(in) :: p, d(0:, 0:), lastmask
    integer, intent(in) :: nn, k, w, t
    integer(i8) :: v(0:4), bw
    integer :: i, j, sh, wd, q, r, ones, c
    v = 0
    i = int(p / k); j = int(mod(p, int(k, i8)))
    do sh = 0, nn - 1
       ones = 0
       do wd = 0, w - 1
          q = sh / 64 + wd; r = mod(sh, 64)
          if (r == 0) then
             bw = d(q, j)
          else
             bw = ior(shiftr(d(q, j), r), shiftl(d(q + 1, j), 64 - r))
          end if
          bw = ieor(d(wd, i), bw)
          if (wd == w - 1) bw = iand(bw, lastmask)
          ones = ones + popcnt(bw)
       end do
       c = nn - 2 * ones
       if (c == -1) then;         v(0) = v(0) + 1
       else if (c == -t) then;    v(1) = v(1) + 1
       else if (c == t - 2) then; v(2) = v(2) + 1
       else if (c == nn) then;    v(3) = v(3) + 1
       else;                      v(4) = v(4) + 1
       end if
    end do
  end function pair_counts

  ! GPS C/A known answer: first 10 chips (octal) of PRN 1..10
  integer function gps_check() result(bad)
    integer, parameter :: sel(2, 10) = reshape([2,6, 3,7, 4,8, 5,9, 1,9, 2,10, 1,8, 2,9, 3,10, 2,3], [2, 10])
    integer, parameter :: expect(10) = [int(o'1440'), int(o'1620'), int(o'1710'), int(o'1744'), &
         int(o'1133'), int(o'1455'), int(o'1131'), int(o'1454'), int(o'1626'), int(o'1504')]
    integer :: g1(10), g2(10), p, chip, first, f1, f2
    bad = 0
    do p = 1, 10
       g1 = 1; g2 = 1; first = 0
       do chip = 1, 10
          first = 2 * first + ieor(g1(10), ieor(g2(sel(1, p)), g2(sel(2, p))))
          f1 = ieor(g1(3), g1(10))
          f2 = ieor(ieor(ieor(g2(2), g2(3)), ieor(g2(6), g2(8))), ieor(g2(9), g2(10)))
          g1(2:10) = g1(1:9); g1(1) = f1
          g2(2:10) = g2(1:9); g2(1) = f2
       end do
       if (first /= expect(p)) bad = bad + 1
    end do
  end function gps_check
end module gold_mod

program gold
  use gold_mod
  implicit none
  integer :: n, reps, nn, k, w, w2, t, rep, nargs
  integer(i8) :: lastmask, p, npairs, c0, c1, c2, c3, c4, ck0, ck1, rate, v(0:4)
  integer(i8), allocatable :: d(:,:)
#ifdef NO_REDUCE
  integer(int32), allocatable :: cnt(:,:)
#endif
  character(len=16) :: arg
  real(real64) :: best, el

  n = 10; reps = 3
  nargs = command_argument_count()
  if (nargs >= 1) then; call get_command_argument(1, arg); read(arg, *) n; end if
  if (nargs >= 2) then; call get_command_argument(2, arg); read(arg, *) reps; end if
  call family(n, nn, k, w, w2, t, lastmask, d)
  npairs = int(k, i8) * k
#ifdef NO_REDUCE
  allocate(cnt(0:4, 0:npairs-1))
#endif
  best = huge(best)
  do rep = 1, reps
     call system_clock(ck0, rate)
#ifndef NO_REDUCE
     c0 = 0; c1 = 0; c2 = 0; c3 = 0; c4 = 0
     do concurrent (p = 0:npairs-1) local(v) reduce(+:c0, c1, c2, c3, c4)
        v = pair_counts(p, d, nn, k, w, t, lastmask)
        c0 = c0 + v(0); c1 = c1 + v(1); c2 = c2 + v(2); c3 = c3 + v(3); c4 = c4 + v(4)
     end do
#else
     do concurrent (p = 0:npairs-1)
        cnt(:, p) = int(pair_counts(p, d, nn, k, w, t, lastmask), int32)
     end do
#endif
#ifdef NO_REDUCE
     c0 = sum(int(cnt(0, :), i8)); c1 = sum(int(cnt(1, :), i8)); c2 = sum(int(cnt(2, :), i8))
     c3 = sum(int(cnt(3, :), i8)); c4 = sum(int(cnt(4, :), i8))
#endif
     call system_clock(ck1)
     el = real(ck1 - ck0, real64) / real(rate, real64)
     best = min(best, el)
  end do
  write(0, '(a,i0,a,5(1x,i0),a,a)') 'gold fortran n=', n, ':', c0, c1, c2, c3, c4, &
       trim(merge(' -> three-valued    ', ' -> NOT three-valued', c4 == 0 .and. c3 == k)), &
       trim(merge('; GPS C/A PRN1-10 ok      ', '; GPS C/A PRN1-10 MISMATCH', gps_check() == 0))
  write(*, '(a,i0,a,f0.6,a,es12.6e2,a,i0,a,i0,a,i0,a,i0,a,i0)') &
       'RESULT kernel=gold variant=do_concurrent lang=fortran threads=0 n=', n, ' seconds=', best, &
       ' work=', real(npairs, real64) * nn, ' unit=correlations m1=', c0, ' mt=', c1, ' tm2=', c2, &
       ' peak=', c3, ' other=', c4
end program gold
