# pot3d_pcg: POT3D's solver core as a JuliaXLS + Physical project

`project.json` is a `juliaxls-project/1` project (SKY130, 10 ns clock, `hls_physical: true`). It
synthesises the preconditioned conjugate-gradient core of POT3D (predsci/POT3D v4.6, `src/pot3d.F90`:
`cgsolve`, `ax`, `delsq`, `set_boundary_points`, `seam_hhh`, `prec_inv`, `cgdot`) in IEEE binary64.
Run it from the JuliaXLS IDE (open this folder as a project), or from the shell:

    cd ~/GITHUB/bsc_julia
    julia -t auto --project=. <this folder>/src/pot3d_pcg_hls.jl 10.0 true    # period_ns, physical

| file | role |
|---|---|
| `src/pot3d_pcg.jl` | the design, top `pot3d_pcg`: plain Julia, loops over flat one-port memories |
| `src/softf64.jl` | binary64 `+ - * /` and `<` on `UInt64` bit patterns in integer Julia (the HLS front end has no float type) |
| `src/pot3d_pcg_hls.jl` | `juliaxls_design(out_dir; period_ns, physical, machine_iters, iverilog)`: checks, synthesis, machine run |
| `src/pot3d_ref.jl` | reference: `workloads/pot3d/pot3d.jl` of the NESL tree (the Julia port of POT3D's validation solve) |

## 1. The physics: POT3D is the potential-field limit of MHD

POT3D does not integrate the time-dependent MHD equations. It computes the **current-free
(potential) field**, which coronal MHD codes such as MAS use as their initial state and boundary
condition. In the static, current-free limit `J = curl B / mu0 = 0`, the ideal-MHD system reduces to

    curl B = 0   =>   B = grad(phi)          (POT3D's sign convention)
    div  B = 0   =>   laplacian(phi) = 0     on r0 <= r <= r1

The boundary conditions are:

- `Br(r0)` is the magnetogram. The validation case uses a tilted dipole.
- `Br(r1)` is given in the validation run. Otherwise `phi = 0` at a source surface (`pm_r1`).
- The field is periodic in phi and regular at the poles.

The validation case has the exact solution `phi = -(cos t cos a + sin t cos p sin a) / r^2`, with
`a = pi/4`.

**Checked with Wolfram Language** (`Laplacian[..., "Spherical"]`):

| claim | Wolfram result |
|---|---|
| `d_r(r^2 sin t d_r phi) + d_t(sin t d_t phi) + d_p(d_p phi / sin t) - r^2 sin t laplacian(phi)` | `0` (POT3D's conservative form is `r^2 sin t` times the Laplacian) |
| `laplacian(phi_exact)` | `0` (the validation potential is harmonic) |
| `d_r phi_exact` | `2 (cos a cos t + cos p sin a sin t) / r^3` (equals `set_validation_flux`'s `br0`, `br1`) |
| POT3D's 7-point stencil (`load_matrix_pot3d_solve`'s `a(i,j,k,1:7)`) applied to a general smooth `f`, divided by the cell volume `r^2 sin t dr dt dp` | `-laplacian(f) + O(h^2)`: the order-0 term cancels exactly and the order-1 coefficient is `0` |

The matrix `A` is `-dV laplacian`. Each face coefficient is shared by the two cells it separates, so
`A` is symmetric. With the boundary rows folded in it is positive definite. This is why point-Jacobi
PCG applies.

## 2. One discretisation, four languages

All four codes evaluate the same arithmetic in the same order. That is why the residual histories
agree bit for bit, or to the last digit across compilers. See doc/ndp/s05 (`nesl:sec:pot3d`).

| step | Fortran (`pot3d.F90`) | Julia (`pot3d.jl`) | NESL (`pot3d.nesl`) | JuliaXLS (`pot3d_pcg.jl`) |
|---|---|---|---|---|
| grid | `x(nr,nt,np)`, `a(2:nrm1,2:ntm1,2:npm1,7)` | the same arrays, column-major | flat vectors plus neighbour index vectors `nb1..nb7` built once | flat one-port memories `xax`, `a`, `ai`, `x`, `r`, `p`, `ap`; index `i + nr*(j + nt*k)` |
| `delsq` | `do concurrent` 7-term sum | `each3(pt_delsq, ...)`: one per-point function, threads over `k` | apply-to-each `{a1*v1 + ... + a7*v7 : a1 in c1; v1 in p->nb1; ...}` (gathers) | triple `while` loop; 7 `f64_mul` and 6 `f64_add` per point, as statements in the same order |
| radial BC | `x(1,j,k)=x(2,j,k)-vmask*br0*dr1` | `pt_radial` | folded into the gathers (`vmask = 0` inside `ax`) | `boundary`: the same expression, `vmask = 0` |
| pole average | sequential `sum0(i)` over `k` | `pt_polesum`, sequential in `k` | segmented `sum` over `partition(..., plens)` | inner loop over `k`, then `2*s0 - x` |
| seam | `seam_hhh` (one rank: copies) | `pt_seam` | `p -> nb` indices wrap | `seam` loop |
| `prec_inv` | `x = a_i * x`, `a_i` in REAL32 | `pt_prec`, Float32-rounded `a_i` | `{w*u : w in ai; u in r}` | `f64_mul(ai[i], r[i])` |
| `cgdot` | `sum` (OpenMP/ACC reduction) | fixed per-thread chunks (one chunk: a left fold) | `sum` (strict mode: left fold) | `pdot`: left fold |
| loop | `do` with `epsn < epscg` | `while true` | tail recursion `pcg_loop` | `while !done`, test `epssq < epscg^2` (no `sqrt`) |

What changes between the columns is where the parallelism lives:

- Fortran: `do concurrent` / OpenACC.
- Julia: a backend-generic `each3`.
- NESL: nested data-parallel vectors that the vector compiler fuses.
- JuliaXLS: a single clocked machine whose loops are scheduled into states by an ILP. Floating
  point becomes integer datapaths, and every memory has one port.

## 3. Verification: why the hardware can be trusted

Each step from Julia to silicon is checked against the step before it. The full build
(`juliaxls_design(out; period_ns=10.0, machine_iters=2, iverilog=true, iv_clocks=50_000)`, 8 Julia threads on
the 48-thread Xeon E5-2680 v3) passes all of them:

| check | result |
|---|---|
| `pot3d_pcg` (plain Julia) vs the port's `pcg!` | bit-identical x and r: 6x8x10 in 25 iterations, 5x6x7 in 12, to epscg = 1e-9 |
| each FPU block, built as a standalone machine, vs its Julia function | equal on 2000 random and special binary64 operands, for all 5 instances (`f64_add`, `f64_div`, `f64_mul`, `f64_mul` with a = 0, `f64_mul` with a = 2) |
| composed machine (controller + 5 FPUs, one-port memories) vs the port | bit-identical x, r, epssq after 2 PCG iterations on 6x8x10: 79,352 clocks, 137.8 clocks per point per iteration |
| XLS Verilog vs the machine (Icarus) | every port equal in each of the first 50,000 of the 79,352 clocks (a full trace took 37 GB) |

Schedule: 222 regions, 315 FSM states at a 10 ns clock (8831 ps logic budget); 3235 register bits (6082 at the
declared widths); the ten arrays stay outside as one-port synchronous-read memories. Yosys + ABC on SKY130: critical
path 9.74 ns (meets 10 ns), 1.59 mm^2. Build time 2 h 23 min, peak memory 19.7 GB.

The JuliaXLS user's guide, chapter "From Scientific Software to Hardware: POT3D", describes these steps in full.
