!#######################################################################
! Raw-binary replacements for psi_io's two HDF5 routines (rdh5, wrh5).
! make_psi_io_raw.sh deletes the upstream rdh5/wrh5 from psi_io.f90 and
! appends this file, so pot3d builds without an HDF5 library (nvfortran
! cannot use the gfortran-built system HDF5 modules).  Only the I/O
! changes; the solver is untouched.  Used for the validation (tilted
! dipole) runs, which read no input file.
!
! File layout (stream, native endianness):
!   int32 ndim, int32 dims(3), then f(dims(1),dims(2),dims(3)) as REAL64.
!#######################################################################
subroutine rdh5 (fname,s,ierr)
      use iso_fortran_env
      use sds_def
      implicit none
      character(*) :: fname
      type(sds) :: s
      integer :: ierr
      integer(int32) :: nd,dd(3)
      integer :: u
      ierr=0
      open (newunit=u,file=trim(fname),access='stream',form='unformatted', &
            status='old',iostat=ierr)
      if (ierr.ne.0) then
        write (*,*) '### rdh5 (raw build): cannot open ',trim(fname)
        ierr=1
        return
      end if
      read (u) nd,dd
      s%ndim=nd
      s%dims=dd
      s%scale=.false.
      s%hdf32=.false.
      nullify (s%scales(1)%f)
      nullify (s%scales(2)%f)
      nullify (s%scales(3)%f)
      allocate (s%f(dd(1),max(dd(2),1),max(dd(3),1)))
      read (u) s%f
      close (u)
end subroutine
!#######################################################################
subroutine wrh5 (fname,s,ierr)
      use iso_fortran_env
      use sds_def
      implicit none
      character(*) :: fname
      type(sds) :: s
      integer :: ierr
      integer :: u
      ierr=0
      open (newunit=u,file=trim(fname),access='stream',form='unformatted', &
            status='replace',iostat=ierr)
      if (ierr.ne.0) then
        ierr=1
        return
      end if
      write (u) int(s%ndim,int32),int(s%dims,int32)
      write (u) s%f
      close (u)
end subroutine
