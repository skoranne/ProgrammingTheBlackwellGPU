import cudaq
cudaq.set_target("nvidia")
@cudaq.kernel
def bell():
    q = cudaq.qvector(2); h(q[0]); x.ctrl(q[0], q[1]); mz(q)
r = cudaq.sample(bell, shots_count=1000); c = dict(r.items())
ok = set(c) <= {"00", "11"} and sum(c.values()) == 1000
print("CUDA-Q", "PASS" if ok else "FAIL", cudaq.__version__.split()[2] if len(cudaq.__version__.split()) > 2 else cudaq.__version__, "target nvidia bell", c)
