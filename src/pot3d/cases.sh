#!/bin/bash
# cases.sh -- the POT3D validation cases used by every implementation in this directory.
#   source cases.sh; case_dims small   -> sets NR NT NP
#   ./cases.sh write CASE DIR          -> writes DIR/pot3d.dat (upstream namelist) for CASE
#
# All cases are POT3D's built-in validation run (VALIDATION_RUN=.true.): a tilted dipole
# (DIPOLE_ANGLE = pi/4) with Neumann Br boundary data at r0=1 and r1=2.5 and an analytic
# solution, so no HDF5 magnetogram is needed.  Radial mesh: one segment, drratio=2.5 (as the
# upstream potential_field_source_surface test); theta/phi uniform.  Point-Jacobi PC (ifprec=1),
# epscg=1e-9, residual printed every 10 iterations.
# nr/nt/np are POT3D's half-mesh sizes; the PCG unknowns are N = (nr-2)(nt-2)(np-2).
case_dims() {
  case $1 in
    tiny)   NR=18;  NT=34;  NP=66  ;;   # N =     32,768
    small)  NR=34;  NT=66;  NP=130 ;;   # N =    262,144
    medium) NR=66;  NT=130; NP=258 ;;   # N =  2,097,152
    large)  NR=130; NT=258; NP=514 ;;   # N = 16,777,216
    *) echo "unknown case $1" >&2; return 1 ;;
  esac
}
write_dat() {
  case_dims "$1" || return 1
  mkdir -p "$2"
  cat > "$2/pot3d.dat" <<EOF
 &topology
  nr=$NR
  nt=$NT
  np=$NP
 /
 &inputvars
  option='ss'
  validation_run=.true.
  r0=1.0
  r1=2.5
  rfrac=0.0,1.0
  drratio=2.5
  nfrmesh=0
  tfrac=0.00
  dtratio=1.0
  nftmesh=0
  pfrac=0.00
  dpratio=1.0
  nfpmesh=0
  phishift=0.
  br0file=''
  hdf32=.false.
  ifprec=1
  epscg=1.e-9
  ncghist=10
  ncgmax=10000000
  idebug=0
 /
EOF
}
if [ "${BASH_SOURCE[0]}" = "$0" ]; then
  [ "$1" = write ] && write_dat "$2" "$3"
fi
