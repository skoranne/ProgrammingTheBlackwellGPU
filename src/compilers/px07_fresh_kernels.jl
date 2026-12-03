# px07_fresh_kernels.jl : cost of compiling kernels that are new to the process.
# Uses only the public interface, so it runs on CUDA.jl 3.13 and on CUDA.jl 6.
t_load = @elapsed using CUDA
using Printf
@printf("RESULT stage=using_CUDA seconds=%.4f\n", t_load)
t_ctx = @elapsed (CUDA.zeros(Float64, 16); CUDA.synchronize())
@printf("RESULT stage=first_array_and_context seconds=%.4f\n", t_ctx)
m = 1 << 20
a = CUDA.zeros(Float64, m); b = CUDA.fill(1.0, m); c = CUDA.fill(2.0, m)
for name in (:k1, :k2, :k3)
    @eval function $name(a, b, c, s)
        i = (blockIdx().x - 1) * blockDim().x + threadIdx().x
        if i <= length(a)
            @inbounds a[i] = b[i] + s * c[i]
        end
        return nothing
    end
end
for (i, f) in enumerate((k1, k2, k3))
    t_c = @elapsed kobj = @cuda launch=false f(a, b, c, 3.0)
    t_1 = @elapsed (kobj(a, b, c, 3.0; threads=256, blocks=cld(m, 256)); CUDA.synchronize())
    t_2 = @elapsed (kobj(a, b, c, 3.0; threads=256, blocks=cld(m, 256)); CUDA.synchronize())
    @printf("RESULT stage=fresh_kernel_%d compile=%.4f first_launch=%.4f second_launch=%.6f\n", i, t_c, t_1, t_2)
end
