# lp_bench.py: time cuOpt (GPU) or HiGHS (Arm CPU) on one generated LP / MILP.
# usage: python lp_bench.py SPEC SOLVER[:METHOD] [--tol T] [--rounds R] [--tl SECONDS] [--prec P]
#   SPEC   transp:NS:ND | pack:N | cfl:NF:NC          (see lpgen.py)
#   SOLVER cuopt:pdlp | cuopt:barrier | cuopt:concurrent | cuopt:dualsimplex | cuopt (MILP)
#          highs:simplex | highs:ipm | highs:pdlp | highs:choose | highs (MILP)
# One JSON line per round: wall time around the solve call, solver-reported time, objective, status.
import sys, time, json, argparse
import numpy as np
import lpgen

ap = argparse.ArgumentParser()
ap.add_argument("spec"); ap.add_argument("solver")
ap.add_argument("--tol", type=float, default=None)
ap.add_argument("--rounds", type=int, default=5)
ap.add_argument("--tl", type=float, default=600.0)
ap.add_argument("--threads", type=int, default=20)
ap.add_argument("--prec", type=int, default=-1)       # cuOpt pdlp_precision: -1 default, 0 single, 1 double, 2 mixed
ap.add_argument("--mode", type=int, default=-1)       # cuOpt pdlp_solver_mode
ap.add_argument("--gap", type=float, default=None)    # MIP relative gap
a = ap.parse_args()

t0 = time.perf_counter(); P = lpgen.make(a.spec); tgen = time.perf_counter() - t0
name, _, method = a.solver.partition(":")
import os
base = dict(load=os.getloadavg()[0], problem=P.name, m=P.m, n=P.n, nnz=P.nnz, solver=name, method=method or "mip",
            tol=a.tol, prec=a.prec, mode=a.mode, threads=a.threads, gen_s=round(tgen, 3))


def emit(r, **kw):
    d = dict(base); d.update(round=r); d.update(kw); print(json.dumps(d), flush=True)


if name == "cuopt":
    from cuopt.linear_programming import solver as cs
    from cuopt.linear_programming.solver_settings import SolverSettings
    M = {"concurrent": 0, "pdlp": 1, "dualsimplex": 2, "barrier": 3, "": 0}
    dm = lpgen.to_cuopt(P)
    for r in range(-1, a.rounds):                      # round -1 = warm-up (CUDA context, module load)
        s = SolverSettings()
        s.set_parameter("time_limit", a.tl); s.set_parameter("log_to_console", False)
        s.set_parameter("num_cpu_threads", a.threads)
        if P.integer is None:
            s.set_parameter("method", M[method])
        if a.tol is not None:
            s.set_optimality_tolerance(a.tol)
        if a.prec != -1: s.set_parameter("pdlp_precision", a.prec)
        if a.mode != -1: s.set_parameter("pdlp_solver_mode", a.mode)
        if a.gap is not None: s.set_parameter("mip_relative_gap", a.gap)
        t0 = time.perf_counter(); sol = cs.Solve(dm, s); w = time.perf_counter() - t0
        st = sol.get_termination_reason()
        extra = {}
        if P.integer is None:
            ls = sol.get_lp_stats()
            extra = dict(iters=int(ls["nb_iterations"]), pres=float(ls["primal_residual"]),
                         dres=float(ls["dual_residual"]), gap=float(ls["gap"]),
                         solved_by=str(sol.get_solved_by()))
            x = np.asarray(sol.get_primal_solution())
        else:
            ms = sol.get_milp_stats()
            extra = dict(mip_gap=float(ms["mip_gap"]), bound=float(ms["solution_bound"]),
                         nodes=int(ms["num_nodes"]), maxviol=float(ms["max_constraint_violation"]))
            x = np.asarray(sol.get_primal_solution())
        # independent check of the returned point: max row / bound violation, objective c'x
        ax = np.add.reduceat(P.vals * x[P.idx], P.ptr[:-1]) if len(x) == P.n else None
        viol = float(max(np.max(np.maximum(P.rlo - ax, 0)), np.max(np.maximum(ax - P.rhi, 0)),
                         np.max(np.maximum(P.clo - x, 0)), np.max(np.maximum(x - P.chi, 0)))) if ax is not None else None
        emit(r, wall_s=w, solver_s=float(sol.get_solve_time()), obj=float(sol.get_primal_objective()),
             cx=float(P.c @ x) if len(x) == P.n else None, viol=viol, status=str(st), **extra)
else:
    import highspy
    for r in range(0, a.rounds):
        h = highspy.Highs(); h.setOptionValue("output_flag", False)
        h.setOptionValue("threads", a.threads); h.setOptionValue("time_limit", a.tl)
        if P.integer is None and method:
            h.setOptionValue("solver", method)
        if a.tol is not None:
            for o in ("primal_feasibility_tolerance", "dual_feasibility_tolerance",
                      "ipm_optimality_tolerance", "pdlp_optimality_tolerance"):
                h.setOptionValue(o, a.tol)
        if a.gap is not None: h.setOptionValue("mip_rel_gap", a.gap)
        lpgen.to_highs(P, h)
        t0 = time.perf_counter(); h.run(); w = time.perf_counter() - t0
        info = h.getInfo()
        extra = {}
        if P.integer is not None:
            extra = dict(mip_gap=float(info.mip_gap), bound=float(info.mip_dual_bound),
                         nodes=int(info.mip_node_count))
        else:
            extra = dict(iters=int(info.simplex_iteration_count + info.ipm_iteration_count +
                                   info.pdlp_iteration_count))
        x = np.asarray(h.getSolution().col_value)
        ax = np.add.reduceat(P.vals * x[P.idx], P.ptr[:-1])
        viol = float(max(np.max(np.maximum(P.rlo - ax, 0)), np.max(np.maximum(ax - P.rhi, 0)),
                         np.max(np.maximum(P.clo - x, 0)), np.max(np.maximum(x - P.chi, 0))))
        emit(r, wall_s=w, solver_s=float(h.getRunTime()), obj=float(info.objective_function_value),
             cx=float(P.c @ x), viol=viol, status=h.modelStatusToString(h.getModelStatus()), **extra)
        if w > 120 and r >= 0:      # a very long CPU run is not repeated five times
            break
