# px03_libdevice_dump.jl : disassemble libdevice.10.bc with the LLVM that CUDA.jl loads.
# Run: julia px03_libdevice_dump.jl   (writes libdevice.ll in the current directory)
using CUDA
const LLVM = Base.loaded_modules[Base.PkgId(Base.UUID("929cbde3-209d-540e-8aea-75f648917ca0"), "LLVM")]
println("LLVM.jl with LLVM ", LLVM.version())
include_string(Main, raw"""
function dump(path, out; maxfun=0)
    LLVM.@dispose ctx=LLVM.Context() begin
        data = read(path)
        # find the bitcode magic 'BC' 0xC0DE
        i = findfirst(k -> data[k]==0x42 && data[k+1]==0x43 && data[k+2]==0xc0 && data[k+3]==0xde, 1:length(data)-3)
        println(path, ": magic at offset ", i-1, " of ", length(data))
        mod = parse(LLVM.Module, data[i:end])
        fs = collect(LLVM.functions(mod))
        println("  functions: ", length(fs), "  defined: ", count(f->!LLVM.isdeclaration(f), fs))
        println("  triple: ", LLVM.triple(mod)); println("  datalayout: ", string(LLVM.datalayout(mod)))
        if out !== nothing; open(out, "w") do io; print(io, string(mod)); end; end
        if maxfun>0; for f in fs[1:min(end,maxfun)]; print(LLVM.name(f), " "); end; println(); 
          println(count(f->startswith(LLVM.name(f),"__nv_"), fs), " __nv_ functions") end
    end
end
dump("/usr/local/cuda/nvvm/libdevice/libdevice.10.bc", "libdevice.ll"; maxfun=40)
""")
