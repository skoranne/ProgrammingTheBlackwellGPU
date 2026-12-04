import tensorrt as trt, numpy as np, cupy as cp
L = trt.Logger(trt.Logger.WARNING); b = trt.Builder(L); n = b.create_network(0)
x = n.add_input("x", trt.float32, (1, 1024)); r = n.add_activation(x, trt.ActivationType.RELU); n.mark_output(r.get_output(0))
cfg = b.create_builder_config(); eng = b.build_serialized_network(n, cfg)
rt = trt.Runtime(L); e = rt.deserialize_cuda_engine(eng); c = e.create_execution_context()
xi = cp.arange(1024, dtype=cp.float32) - 512; yo = cp.zeros_like(xi)
c.set_tensor_address("x", xi.data.ptr); c.set_tensor_address(e.get_tensor_name(1), yo.data.ptr); c.execute_async_v3(0); cp.cuda.Device().synchronize()
print("TensorRT", "PASS" if float(yo[0]) == 0 and float(yo[1000]) == 488 else "FAIL", trt.__version__, "ReLU engine built + run")
