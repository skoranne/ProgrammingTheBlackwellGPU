# vrp_bench.py: capacitated VRP with time windows (Solomon R1-like, generated), cuOpt routing on the
# GPU against OR-Tools routing (guided local search) on one Arm core. Both minimise the number of
# vehicles first and the travelled distance second; every returned plan is re-checked here.
# usage: python vrp_bench.py cuopt|ortools N TIME_LIMIT_S [--runs R] [--seed S]
import sys, time, json, argparse
import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument("solver"); ap.add_argument("n", type=int); ap.add_argument("tl", type=float)
ap.add_argument("--runs", type=int, default=5); ap.add_argument("--seed", type=int, default=1)
a = ap.parse_args()

# ---------------------------------------------------------------- instance
rng = np.random.default_rng(a.seed)
N = a.n                                         # customers; location 0 is the depot
xy = np.vstack([[50.0, 50.0], rng.uniform(0, 100, (N, 2))])
D = np.sqrt(((xy[:, None, :] - xy[None, :, :]) ** 2).sum(-1))
D = np.round(D * 100) / 100                     # distances to 0.01, identical for both solvers
demand = np.concatenate([[0], rng.integers(1, 31, N)]).astype(np.int32)
CAP, SERVICE, HORIZON = 200, 10, 1000
service = np.concatenate([[0], np.full(N, SERVICE)]).astype(np.int32)
d0 = D[0, 1:]
centre = rng.uniform(d0, HORIZON - d0 - SERVICE)            # reachable and returnable
half = rng.uniform(15, 45, N)
early = np.concatenate([[0], np.maximum(0, np.floor(centre - half))]).astype(np.int32)
late = np.concatenate([[HORIZON], np.minimum(HORIZON - d0 - SERVICE, np.ceil(centre + half))]).astype(np.int32)
FLEET = max(10, N // 4)


def check(routes):
    """routes: list of customer lists. Returns (vehicles, distance, max lateness, overload, missing)."""
    dist, late_max, over, seen = 0.0, 0.0, 0, set()
    for r in routes:
        t, load, prev = 0.0, 0, 0
        for c in r:
            t += D[prev, c]; t = max(t, early[c]); late_max = max(late_max, t - late[c])
            t += service[c]; load += demand[c]; dist += D[prev, c]; prev = c; seen.add(c)
        dist += D[prev, 0]; late_max = max(late_max, t + D[prev, 0] - late[0])
        over = max(over, load - CAP)
    return len(routes), dist, late_max, over, N - len(seen)


def emit(r, wall, routes, **kw):
    v, dist, lt, ov, miss = check(routes)
    print(json.dumps(dict(solver=a.solver, n=N, tl=a.tl, run=r, wall_s=wall, vehicles=v, distance=dist,
                          max_late=lt, overload=int(ov), missing=int(miss), **kw)), flush=True)


if a.solver == "cuopt":
    from cuopt import routing
    import cudf
    for r in range(-1, a.runs):                 # run -1 warms up the CUDA context with a 1 s solve
        dm = routing.DataModel(N + 1, FLEET)
        dm.add_cost_matrix(cudf.DataFrame(D.astype(np.float32)))
        dm.add_transit_time_matrix(cudf.DataFrame(D.astype(np.float32)))
        dm.add_capacity_dimension("demand", cudf.Series(demand), cudf.Series(np.full(FLEET, CAP, np.int32)))
        dm.set_order_time_windows(cudf.Series(early), cudf.Series(late))
        dm.set_order_service_times(cudf.Series(service))
        dm.set_vehicle_time_windows(cudf.Series(np.zeros(FLEET, np.int32)),
                                    cudf.Series(np.full(FLEET, HORIZON, np.int32)))
        ss = routing.SolverSettings(); ss.set_time_limit(1.0 if r < 0 else a.tl)
        t0 = time.perf_counter(); sol = routing.Solve(dm, ss); w = time.perf_counter() - t0
        if r < 0: continue
        rt = sol.get_route().to_pandas()
        routes = [[int(l) for l in g["location"] if l != 0]       # rows are in visiting order
                  for _, g in rt.groupby("truck_id", sort=False)]
        routes = [x for x in routes if x]
        emit(r, w, routes, status=int(sol.get_status()), cost=float(sol.get_total_objective()))
else:
    from ortools.constraint_solver import pywrapcp, routing_enums_pb2
    S = 100                                     # OR-Tools needs integers: work in 0.01 units
    Di = np.round(D * S).astype(np.int64)
    for r in range(a.runs):
        mgr = pywrapcp.RoutingIndexManager(N + 1, FLEET, 0)
        m = pywrapcp.RoutingModel(mgr)
        dist_cb = m.RegisterTransitCallback(lambda i, j: int(Di[mgr.IndexToNode(i), mgr.IndexToNode(j)]))
        time_cb = m.RegisterTransitCallback(
            lambda i, j: int(Di[mgr.IndexToNode(i), mgr.IndexToNode(j)] + S * service[mgr.IndexToNode(i)]))
        m.SetArcCostEvaluatorOfAllVehicles(dist_cb)
        m.SetFixedCostOfAllVehicles(10**9)       # vehicles first, as cuOpt does
        dem_cb = m.RegisterUnaryTransitCallback(lambda i: int(demand[mgr.IndexToNode(i)]))
        m.AddDimensionWithVehicleCapacity(dem_cb, 0, [CAP] * FLEET, True, "cap")
        m.AddDimension(time_cb, S * HORIZON, S * HORIZON, False, "time")
        td = m.GetDimensionOrDie("time")
        for c in range(1, N + 1):
            td.CumulVar(mgr.NodeToIndex(c)).SetRange(int(S * early[c]), int(S * late[c]))
        for v in range(FLEET):
            td.CumulVar(m.End(v)).SetRange(0, S * HORIZON)
        p = pywrapcp.DefaultRoutingSearchParameters()
        p.first_solution_strategy = routing_enums_pb2.FirstSolutionStrategy.PATH_CHEAPEST_ARC
        p.local_search_metaheuristic = routing_enums_pb2.LocalSearchMetaheuristic.GUIDED_LOCAL_SEARCH
        p.time_limit.FromMilliseconds(int(a.tl * 1000))
        t0 = time.perf_counter(); sol = m.SolveWithParameters(p); w = time.perf_counter() - t0
        routes = []
        if sol:
            for v in range(FLEET):
                i, rr = sol.Value(m.NextVar(m.Start(v))), []
                while not m.IsEnd(i):
                    rr.append(mgr.IndexToNode(i)); i = sol.Value(m.NextVar(i))
                if rr: routes.append(rr)
        emit(r, w, routes, status=int(m.status()))
