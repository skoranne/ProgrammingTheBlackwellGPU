# px07_errors.jl : kernels that CUDA.jl refuses to compile, and one that fails
# while it runs. Prints the first lines of every error message.
using CUDA
m = 1024
a = CUDA.zeros(Float64, m); b = CUDA.fill(1.0, m); c = CUDA.fill(2.0, m)

function attempt(f, title; lines=14)
    println("=== ", title)
    try
        f()
        println("(no error)")
    catch e
        msg = split(sprint(showerror, e), '\n')
        foreach(println, msg[1:min(end, lines)])
        length(msg) > lines && println("[... ", length(msg) - lines, " more lines]")
    end
    println()
end

# 1. a kernel that returns a value
function k_returns(a, b)
    i = threadIdx().x
    @inbounds a[i] = b[i]
    return a[i]
end
attempt("kernel returns a value") do
    @cuda threads=256 k_returns(a, b)
end

# 2. an argument that is not a bits type: a host Array
h = zeros(Float64, m)
function k_copy(a, b)
    i = threadIdx().x
    @inbounds a[i] = b[i]
    return nothing
end
attempt("host Array as argument") do
    @cuda threads=256 k_copy(a, h)
end

# 3. type instability: a global variable that is not constant
scale = 3.0
function k_global(a, b, c)
    i = threadIdx().x
    @inbounds a[i] = b[i] + scale * c[i]
    return nothing
end
attempt("non-constant global (dynamic dispatch)") do
    @cuda threads=256 k_global(a, b, c)
end

# 4. allocation of an array inside the kernel
function k_alloc(a, b, c)
    i = threadIdx().x
    t = [b[i], c[i]]
    @inbounds a[i] = t[1] + 3.0 * t[2]
    return nothing
end
attempt("two-element array literal in the kernel (the optimizer removes it)") do
    @cuda threads=256 k_alloc(a, b, c)
end

# 4b. an array whose length is known only when the kernel runs
function k_alloc2(a, b, c)
    i = threadIdx().x
    t = zeros(Float64, i)
    @inbounds t[i] = b[i]
    @inbounds a[i] = t[i] + 3.0 * c[i]
    return nothing
end
attempt("array of run-time length allocated in the kernel"; lines=18) do
    @cuda threads=256 k_alloc2(a, b, c)
end

# 5. a call into the host runtime: printing
function k_print(a)
    i = threadIdx().x
    println("thread ", i)
    return nothing
end
attempt("println in a kernel"; lines=8) do
    @cuda threads=4 k_print(a)
end

# 5b. the device-side replacement that does work
function k_cuprint(a)
    @cuprintln("thread ", threadIdx().x, " of block ", blockIdx().x)
    return nothing
end
attempt("@cuprintln in a kernel") do
    CUDA.@sync @cuda threads=2 k_cuprint(a)
end

# 6. compiles, but fails while it runs: index out of bounds (no @inbounds)
function k_oob(a, b)
    i = threadIdx().x
    a[i + 2000] = b[i]
    return nothing
end
attempt("out-of-bounds store at run time") do
    CUDA.@sync @cuda threads=256 k_oob(a, b)
end
