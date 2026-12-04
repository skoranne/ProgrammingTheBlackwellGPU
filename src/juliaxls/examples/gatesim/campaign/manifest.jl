#!/usr/bin/env julia
# Manifest of the GateSim campaign from the survey: one row per netlist that compiles, with a unique id,
# the kind of design-specific check and its expected value, and a copy (or link) of the netlist in one
# directory so that the same set can be sent to another host.
#
#   julia examples/gatesim/campaign/manifest.jl <survey.tsv> <out_dir>
#
# Writes <out_dir>/manifest.tsv, <out_dir>/excluded.tsv and <out_dir>/netlists/<id>.v (symbolic links).
using TOML

const ROOT = normpath(joinpath(@__DIR__, "..", "..", ".."))

function closed_expectations()
    exp = Dict{String,String}()
    # common block suite: literal targets of the configuration
    cfg = joinpath(ROOT, "examples", "common_blocks", "configs", "suite.toml")
    if isfile(cfg)
        t = TOML.parsefile(cfg)
        dflt = get(get(t, "defaults", Dict()), "target", "-")
        for inst in get(t, "instance", [])
            tg = string(get(inst, "target", dflt))
            startswith(tg, "0x") && (exp[inst["name"]] = tg)
        end
    end
    # common_blocks2: the signature its own flow measured on the gate netlist
    res = joinpath(ROOT, "examples", "common_blocks2", "results", "results.csv")
    if isfile(res)
        for l in eachline(res)
            m = match(r"^([^,]+),[^,]+,\"yosys synth \(gates\)\",pass,\"sig=(0x[0-9a-fA-F]+) after 16000 clocks", l)
            m === nothing || (exp["cb2_" * m.captures[1]] = m.captures[2])
        end
    end
    exp
end

function main()
    (survey, outdir) = ARGS[1:2]
    lines = readlines(survey)
    hdr = split(lines[1], '\t')
    col(name) = findfirst(==(name), hdr)
    rows = [split(l, '\t') for l in lines[2:end] if !isempty(l) && !startswith(l, "path\t")]
    exp = closed_expectations()
    ndir = joinpath(outdir, "netlists"); mkpath(ndir)
    used = Dict{String,Int}()
    nok = 0
    open(joinpath(outdir, "manifest.tsv"), "w") do io
        open(joinpath(outdir, "excluded.tsv"), "w") do ex
            println(io, join(("id", "file", "top", "reset", "cells", "nodes", "rams", "kind", "expect", "levels", "ffs", "path"), '\t'))
            println(ex, "path\tbytes\treason")
            for r in sort(rows; by=r -> r[1])
                if r[col("status")] != "ok"
                    println(ex, r[1], '\t', r[2], '\t', r[col("status")] == "no_cells" ? "no cell instances (a cell model or behavioural file)" : r[col("msg")])
                    continue
                end
                top = String(r[col("top")])
                base = replace(splitext(basename(r[1]))[1], r"[^A-Za-z0-9_.-]" => "_")
                id = base
                if haskey(used, id)
                    id = string(base, "@", replace(basename(dirname(r[1])), r"[^A-Za-z0-9_.-]" => "_"))
                    while haskey(used, id); id *= "x"; end
                end
                used[id] = 1
                dst = joinpath(ndir, id * ".v")
                islink(dst) && rm(dst)
                symlink(abspath(startswith(r[1], "/") ? r[1] : joinpath(ROOT, r[1])), dst)
                src = read(dst, String)
                has(port) = occursin(Regex("\\b(input|output)\\b[^;]*\\b$(port)\\b"), src)
                inbits = parse(Int, r[col("inbits")]); reset = String(r[col("reset")])
                kind = "generic"; expect = "-"
                if occursin(r"^GCD(16|_EUCLID16)", top) && has("start_enable") && has("result_value")
                    kind = "gcd_bj"
                elseif occursin(r"^GCD(16|_EUCLID16)", top) && has("start") && has("done") && has("result")
                    kind = "gcd_seq"
                elseif occursin(r"^ai_mac_relu_stage", top) && has("bias")
                    kind = "mac"
                elseif inbits == 1 && reset != "-" && has("out") && parse(Int, r[col("ffs")]) > 0
                    kind = "closed"
                    # the longest matching instance name wins
                    best = ""
                    for (k, v) in exp
                        if (startswith(top, k) || startswith(base, k)) && length(k) > length(best)
                            best = k; expect = v
                        end
                    end
                end
                println(io, join((id, id * ".v", top, reset, r[col("cells")], r[col("nodes")], r[col("rams")], kind, expect, r[col("levels")], r[col("ffs")], r[1]), '\t'))
                nok += 1
            end
        end
    end
    println(nok, " netlists in the manifest")
end
main()
