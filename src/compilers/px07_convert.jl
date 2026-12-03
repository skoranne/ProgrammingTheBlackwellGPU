# px07_convert.jl : what @cuda expands to, and what cudaconvert does to an argument.
using CUDA
function triad_kernel!(a, b, c, s)
    i = (blockIdx().x - 1) * blockDim().x + threadIdx().x
    if i <= length(a)
        @inbounds a[i] = b[i] + s * c[i]
    end
    return nothing
end
m = 1 << 24
a = CUDA.zeros(Float64, m); b = CUDA.fill(1.0, m); c = CUDA.fill(2.0, m)
println("---- @macroexpand @cuda threads=256 blocks=cld(m, 256) triad_kernel!(a, b, c, 3.0)")
println(Base.remove_linenums!(@macroexpand @cuda threads=256 blocks=cld(m, 256) triad_kernel!(a, b, c, 3.0)))
println("---- argument conversion")
d = cudaconvert(a)
println("typeof(a)               = ", typeof(a))
println("isbitstype(typeof(a))   = ", isbitstype(typeof(a)), "   sizeof(a) object = ", sizeof(typeof(a)), " bytes")
println("typeof(cudaconvert(a))  = ", typeof(d))
println("isbitstype              = ", isbitstype(typeof(d)), "   sizeof(type) = ", sizeof(typeof(d)), " bytes")
println("fieldnames              = ", fieldnames(typeof(d)))
println("fieldoffsets            = ", ntuple(i -> Int(fieldoffset(typeof(d), i)), 4))
println("len, maxsize            = ", d.len, ", ", d.maxsize)
println("cudaconvert(3.0)        = ", cudaconvert(3.0), " :: ", typeof(cudaconvert(3.0)))
k = @cuda launch=false triad_kernel!(a, b, c, 3.0)
println("typeof(kernel object)   = ", typeof(k))
println("sizeof(KernelState)     = ", sizeof(CUDA.CUDACore.KernelState), " bytes")
k32 = @cuda launch=false triad_kernel!(CUDA.zeros(Float32, 4), CUDA.zeros(Float32, 4), CUDA.zeros(Float32, 4), 3f0)
println("same kernel object for Float32 arguments: ", k === k32)
println("methods of triad_kernel!: ", length(methods(triad_kernel!)),
        "   specializations: ", length(collect(Base.specializations(first(methods(triad_kernel!))))))
foreach(s -> println("   ", s), Base.specializations(first(methods(triad_kernel!))))
