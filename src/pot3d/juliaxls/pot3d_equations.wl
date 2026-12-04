(* pot3d_equations.wl -- the equations POT3D solves, checked symbolically.
   Run:  wolframscript -file pot3d_equations.wl   (or Get[...] in a kernel); every check prints True. *)

coords = {r, t, p};                                  (* spherical: radius, colatitude theta, longitude phi *)
sph[e_] := Simplify[e];

(* 1. Potential field = current-free limit of MHD.  B = grad(phi) gives J = curl B / mu0 = 0, hence no
      Lorentz force J x B and, with v = 0, dB/dt = curl(v x B) + eta lap B = 0 when lap phi = 0. *)
B = Grad[phi[r, t, p], coords, "Spherical"];
c1 = sph[Curl[B, coords, "Spherical"]] === {0, 0, 0};                         (* curl B = 0 *)
c2 = sph[Div[B, coords, "Spherical"] - Laplacian[phi[r, t, p], coords, "Spherical"]] === 0;  (* div B = lap phi *)

(* 2. POT3D's conservative form (delsq / load_matrix) is r^2 sin(theta) times the Laplacian. *)
cons = D[r^2 Sin[t] D[phi[r, t, p], r], r] + D[Sin[t] D[phi[r, t, p], t], t] + D[D[phi[r, t, p], p]/Sin[t], p];
c3 = sph[cons - r^2 Sin[t] Laplacian[phi[r, t, p], coords, "Spherical"]] === 0;

(* 3. Validation case: tilted dipole, exact potential and its radial field (set_validation_flux). *)
ex = -(Cos[t] Cos[a] + Sin[t] Cos[p] Sin[a])/r^2;
c4 = sph[Laplacian[ex, coords, "Spherical"]] === 0;
c5 = sph[D[ex, r] - 2 (Cos[t] Cos[a] + Sin[t] Cos[p] Sin[a])/r^3] === 0;      (* Br = d phi / d r *)
c6 = sph[Div[Grad[ex, coords, "Spherical"], coords, "Spherical"]] === 0;      (* the exact B is divergence free *)

(* 4. The 7-point finite-volume stencil (a(i,j,k,1:7) of load_matrix_pot3d_solve) on a cell of spacings
      hr = c1 h, ht = c2 h, hp = c3 h: A f / volume = -lap f + O(h^2). *)
{hr, ht, hp} = {k1 h, k2 h, k3 h};
a1 = -hr ht (1/Sin[T])/hp; a7 = a1;
a2 = -hr hp Sin[T - ht/2]/ht; a6 = -hr hp Sin[T + ht/2]/ht;
a3 = -Sin[T] ht hp (R - hr/2)^2/hr; a5 = -Sin[T] ht hp (R + hr/2)^2/hr;
a4 = -(a1 + a2 + a3 + a5 + a6 + a7);
st = a1 f[R, T, P - hp] + a2 f[R, T - ht, P] + a3 f[R - hr, T, P] + a4 f[R, T, P] +
     a5 f[R + hr, T, P] + a6 f[R, T + ht, P] + a7 f[R, T, P + hp];
vol = R^2 Sin[T] hr ht hp;
lapF = Laplacian[f[R, T, P], {R, T, P}, "Spherical"];
c7 = Simplify[Normal[Series[st/vol, {h, 0, 0}]] + lapF] === 0;               (* consistent: order-0 term *)
c8 = Simplify[SeriesCoefficient[st/vol, {h, 0, 1}]] === 0;                   (* no O(h) error: second order *)
(* symmetry: the coefficient of cell i towards i+1 equals that of cell i+1 towards i (same face) *)
c9 = Simplify[(a5 /. R -> R) - (a3 /. R -> R + hr)] === 0;

checks = <|"curl B = 0 (J = 0, force-free)" -> c1, "div B = laplacian phi" -> c2,
  "POT3D conservative form = r^2 sin t laplacian" -> c3, "dipole potential is harmonic" -> c4,
  "Br = d phi/dr = set_validation_flux" -> c5, "exact B divergence free" -> c6,
  "stencil/volume = -laplacian + O(h^2): order 0" -> c7, "stencil: O(h) coefficient = 0" -> c8,
  "stencil symmetric (shared face coefficient)" -> c9|>;
Print[Column[KeyValueMap[#1 <> ": " <> ToString[#2] &, checks]]];
checks
