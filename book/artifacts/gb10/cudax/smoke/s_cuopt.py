# cuOpt LP: max x + y s.t. x + 2y <= 4, 3x + y <= 6, x,y >= 0  -> optimum 2.8 at (1.6, 1.2)
import numpy as np, cuopt
from cuopt.linear_programming.problem import Problem, CONTINUOUS, MAXIMIZE
from cuopt.linear_programming.solver_settings import SolverSettings
p = Problem("smoke"); x = p.addVariable(lb=0, vtype=CONTINUOUS, name="x"); y = p.addVariable(lb=0, vtype=CONTINUOUS, name="y")
p.addConstraint(x + 2*y <= 4); p.addConstraint(3*x + y <= 6); p.setObjective(x + y, sense=MAXIMIZE)
s = SolverSettings(); s.set_parameter("time_limit", 10); p.solve(s)
print("cuOpt", "PASS" if abs(p.ObjValue - 2.8) < 1e-4 else "FAIL", cuopt.__version__, "LP obj", p.ObjValue)
