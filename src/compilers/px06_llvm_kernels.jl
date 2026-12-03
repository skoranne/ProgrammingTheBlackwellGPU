# px06_llvm_kernels.jl : Julia versions of kernels of the book, compiled with
# CUDA.jl so that their LLVM IR and PTX can be read (Chapter "LLVM IR for GPU
# Programmers").  Usage: julia px06_llvm_kernels.jl <output directory>
using CUDA, InteractiveUtils, Printf

const CHUNK = 1 << 14

# pi : midpoint rule, one chunk of the interval per thread (src/bench/pi.cpp)
function pi_kernel!(out, nchunk, h)
    c = (blockIdx().x - 1) * blockDim().x + threadIdx().x      # 1-based
    if c <= nchunk
        i0 = (c - 1) * CHUNK
        s = 0.0
        for i in 0:CHUNK-1
            x = (Float64(i0 + i) + 0.5) * h
            s += 4.0 / (1.0 + x * x)
        end
        @inbounds out[c] = s
    end
    return nothing
end

# collatz : data-dependent loop (src/bench/collatz.cpp)
function collatz_kernel!(len, n)
    i = (blockIdx().x - 1) * blockDim().x + threadIdx().x - 1  # 0-based value
    if 1 <= i < n
        v = UInt64(i)
        s = UInt32(0)
        while v != 1
            v = (v & 1) != 0 ? 3v + 1 : v >> 1
            s += UInt32(1)
        end
        @inbounds len[i + 1] = s % UInt16
    end
    return nothing
end

# block sum : shared memory, a barrier, and one atomic update per block
function blocksum_kernel!(total, x)
    t = threadIdx().x
    i = (blockIdx().x - 1) * blockDim().x + t
    sh = CuStaticSharedArray(Float32, 256)
    @inbounds sh[t] = i <= length(x) ? x[i] : 0f0
    sync_threads()
    if t == 1
        s = 0f0
        for k in 1:blockDim().x
            @inbounds s += sh[k]
        end
        CUDA.@atomic total[1] += s
    end
    return nothing
end

# three spellings of a + s*c, and a call of a math function
function fp_kernel!(r1, r2, r3, r4, b, c, s)
    i = (blockIdx().x - 1) * blockDim().x + threadIdx().x
    if i <= length(b)
        @inbounds begin
            r1[i] = b[i] + s * c[i]                 # separate multiply and add
            r2[i] = muladd(s, c[i], b[i])           # fusion allowed
            r3[i] = fma(s, c[i], b[i])              # fusion required
            r4[i] = @fastmath b[i] + s * c[i]       # fast-math flags
        end
    end
    return nothing
end

function sin_kernel!(y, x)
    i = (blockIdx().x - 1) * blockDim().x + threadIdx().x
    if i <= length(x)
        @inbounds y[i] = sin(x[i]) + sqrt(x[i])
    end
    return nothing
end

# the triad without @inbounds : what a possible exception becomes
function triad_checked!(a, b, c, s)
    i = (blockIdx().x - 1) * blockDim().x + threadIdx().x
    if i <= length(a)
        a[i] = b[i] + s * c[i]
    end
    return nothing
end

function triad_kernel!(a, b, c, s)
    i = (blockIdx().x - 1) * blockDim().x + threadIdx().x
    if i <= length(a)
        @inbounds a[i] = b[i] + s * c[i]
    end
    return nothing
end

outdir = length(ARGS) > 0 ? ARGS[1] : "."
dump(f, name) = open(f, joinpath(outdir, name), "w")

n = 1 << 16
out = CUDA.zeros(Float64, n); len = CUDA.zeros(UInt16, n)
x32 = CUDA.rand(Float32, n); tot = CUDA.zeros(Float32, 1)
a = CUDA.zeros(Float64, n); b = CUDA.rand(Float64, n); c = CUDA.rand(Float64, n)
r1 = similar(a); r2 = similar(a); r3 = similar(a); r4 = similar(a)
h = 1.0 / (n * CHUNK)

jobs = (
  ("pi",       () -> (@cuda launch=false pi_kernel!(out, n, h))),
  ("collatz",  () -> (@cuda launch=false collatz_kernel!(len, n))),
  ("blocksum", () -> (@cuda launch=false blocksum_kernel!(tot, x32))),
  ("fp",       () -> (@cuda launch=false fp_kernel!(r1, r2, r3, r4, b, c, 3.0))),
  ("sin",      () -> (@cuda launch=false sin_kernel!(a, b))),
  ("checked",  () -> (@cuda launch=false triad_checked!(a, b, c, 3.0))),
)
for (name, f) in jobs
    dump(io -> (CUDA.@device_code_llvm io=io debuginfo=:none f()), "px06_$(name)_llvm.txt")
    dump(io -> (CUDA.@device_code_llvm io=io debuginfo=:none optimize=false f()), "px06_$(name)_llvm_unopt.txt")
    dump(io -> (CUDA.@device_code_ptx io=io f()), "px06_$(name)_ptx.txt")
end
# whole modules: target triple, data layout, declarations, attributes, metadata
tri() = @cuda launch=false triad_kernel!(a, b, c, 3.0)
dump(io -> (CUDA.@device_code_llvm io=io debuginfo=:none dump_module=true tri()), "px06_triad_module.txt")
dump(io -> (CUDA.@device_code_llvm io=io debuginfo=:none dump_module=true jobs[5][2]()), "px06_sin_module.txt")
dump(io -> (CUDA.@device_code_llvm io=io debuginfo=:none dump_module=true jobs[3][2]()), "px06_blocksum_module.txt")
dump(io -> (CUDA.@device_code_llvm io=io debuginfo=:none dump_module=true jobs[6][2]()), "px06_checked_module.txt")
dump(io -> (CUDA.@device_code_llvm io=io debuginfo=:source tri()), "px06_triad_llvm_debug.txt")
# the same pi function compiled by Julia for the host CPU (AArch64)
function chunk_sum(c, h)
    i0 = (c - 1) * CHUNK
    s = 0.0
    for i in 0:CHUNK-1
        x = (Float64(i0 + i) + 0.5) * h
        s += 4.0 / (1.0 + x * x)
    end
    return s
end
dump(io -> code_llvm(io, chunk_sum, (Int64, Float64); debuginfo=:none, dump_module=true), "px06_chunk_host_llvm.txt")

# ---- run them and check against the host ---------------------------------
@cuda threads=128 blocks=cld(n, 128) pi_kernel!(out, n, h)
pig = sum(Array(out)) * h
pih = sum(chunk_sum(c, h) for c in 1:n) * h
@printf("RESULT kernel=px06_pi gpu=%.17g host=%.17g chunks_bitwise_equal=%d of %d\n", pig, pih,
        count(Array(out) .== [chunk_sum(c, h) for c in 1:n]), n)
@cuda threads=256 blocks=cld(n, 256) collatz_kernel!(len, n)
function clen(i); v = UInt64(i); s = 0; while v != 1; v = isodd(v) ? 3v + 1 : v >> 1; s += 1; end; s; end
@printf("RESULT kernel=px06_collatz equal=%d of %d\n", count(Array(len)[2:end] .== [clen(i) % UInt16 for i in 1:n-1]), n - 1)
@cuda threads=256 blocks=cld(n, 256) blocksum_kernel!(tot, x32)
@printf("RESULT kernel=px06_blocksum gpu=%.8g host=%.8g\n", Array(tot)[1], sum(Float64.(Array(x32))))
@cuda threads=256 blocks=cld(n, 256) fp_kernel!(r1, r2, r3, r4, b, c, 3.0)
hb = Array(b); hc = Array(c)
h_sep = hb .+ 3.0 .* hc; h_fma = fma.(3.0, hc, hb)
for (nm, r) in (("plain", r1), ("muladd", r2), ("fma", r3), ("fastmath", r4))
    g = Array(r)
    @printf("RESULT kernel=px06_fp variant=%s equal_to_host_separate=%d equal_to_host_fma=%d of %d\n",
            nm, count(g .== h_sep), count(g .== h_fma), n)
end
@printf("RESULT host_separate_vs_host_fma_equal=%d of %d\n", count(h_sep .== h_fma), n)
println(sprint(CUDA.versioninfo))
