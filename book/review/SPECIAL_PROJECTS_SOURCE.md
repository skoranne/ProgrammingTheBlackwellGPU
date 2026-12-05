# Author's list of special-project ideas (as given)

The author asked for these to be expanded into special projects for students who have mastered
the book, with particular emphasis on FEM, FDM, FVM and numerical PDE solvers, time-domain FDTD,
nuclear scattering and SAR. TAOCP is referenced by volume and section only; no exercise text from
it may be reproduced.

## Part 1: TAOCP themes (advanced, "50-rated" research topics)
1. Congruence relations and random number generation (Vol. 2, Ch. 3): spectral test bounds,
   periods of recurrences, discrepancy. GPU angle: batched lattice reduction, spectral test over
   large parameter spaces.
2. Latin squares and combinatorial designs (Vol. 4A): MOLS enumeration, transversals, the order-10
   projective plane search. GPU angle: irregular backtracking trees flattened by NESL.
3. Sorting networks and optimal comparisons (Vol. 3, Ch. 5): minimum comparisons for small n,
   optimal depth/size of networks. GPU angle: zero-one principle, bit-sliced evaluation of 2^n inputs.
4. Hashing and open addressing (Vol. 3, Sec. 6.4): double hashing, Robin Hood, cuckoo near full
   load, minimal perfect hashing. GPU angle: irregular gather/scatter, L2 behavior.
5. Dancing Links and exact cover (Vol. 4B, Sec. 7.2.2.1): branching heuristics (MRV), symmetry
   breaking, parallel exact cover. GPU angle: replace pointer relinking with flat arrays/bitmasks
   and segmented operations.

## Part 2: benchmarks for NESL on Blackwell
A. Semi-numerical
1. Parallel cuckoo hashing and hypergraph peeling (Vol. 3, 6.4).
2. Parallel radix sort with split (Vol. 3, 5.2.5) - Blelloch's NESL radix sort via scans.
3. Bit-sliced zero-one principle verification for sorting networks (Vol. 3, 5.3.4).
4. Exact cover via flat sparse matrices: pentomino tiling, Sudoku/Latin square completion, by
   breadth-first expansion to depth k, then parallel leaves (Vol. 4B).
5. Parallel segmented sieve of Eratosthenes up to 1e10, wheel; ragged lists of multiples (Vol. 2, 4.5.4).
B. Numerical
6. Multiprecision multiplication via Karatsuba / NTT, carry propagation as a scan (Vol. 2, 4.3.3).
7. SpMV on power-law graphs; NESL one-liner {sum({v*x[i] : (i,v) in row}) : row in A}.
8. Adaptive quadrature (e.g. sin(1/x)): unbalanced refinement trees packed per level.
9. Batched LLL lattice reduction for LCG spectral testing (Vol. 2, 3.3.4).
10. Strassen multiplication recursing to 64x64 tiles with tensor-core/SIMT leaves.
