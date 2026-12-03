# px06_unsupported.jl : three kernels that the GPU compiler has to refuse, and
# what it says.  Usage: julia px06_unsupported.jl
using CUDA

# 1. a heap allocation whose size is known only at run time
function alloc_kernel!(out, n)
    v = zeros(Float64, n)
    @inbounds out[1] = v[1]
    return nothing
end

# 2. a call whose target is not known at compile time (dynamic dispatch)
const table = Any[sin, cos]
function dynamic_kernel!(out, k)
    f = table[k]
    @inbounds out[1] = f(1.0)
    return nothing
end

# 3. try/catch
function try_kernel!(out)
    try
        @inbounds out[1] = sqrt(out[2])
    catch
        @inbounds out[1] = 0.0
    end
    return nothing
end

out = CUDA.zeros(Float64, 4)
for (name, f) in (("alloc", () -> (@cuda launch=false alloc_kernel!(out, 8))),
                  ("dynamic", () -> (@cuda launch=false dynamic_kernel!(out, 1))),
                  ("try", () -> (@cuda launch=false try_kernel!(out))))
    println("=== ", name)
    try
        f()
        println("compiled")
    catch e
        msg = sprint(showerror, e)
        println(join(first(split(msg, '\n'), 14), '\n'))
    end
end
