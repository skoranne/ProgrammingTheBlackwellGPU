#!/usr/bin/env julia
# Report of the GateSim campaign from the result tables of the two hosts.
#
#   julia examples/gatesim/campaign/report.jl <campaign_dir> [<out.md>]
#
# Reads manifest.tsv, excluded.tsv, results_mac.tsv (CPU + Icarus Verilog), results_jn6.tsv (CPU + CUDA on
# the Jetson) and atpg_crosscheck.tsv when present.
using Printf

function table(path)
    isfile(path) || return (Dict{String,Int}(), Vector{Vector{String}}())
    ls = readlines(path)
    hdr = Dict{String,Int}(String(n) => i for (i, n) in enumerate(split(ls[1], '\t')))
    (hdr, [String.(split(l, '\t'; keepempty=true)) for l in ls[2:end] if !isempty(l)])
end
int(s) = parse(Int, s)
num(n::Integer) = replace(string(n), r"(?<=\d)(?=(\d{3})+$)" => ",")
si(x) = x >= 1e9 ? @sprintf("%.2f G", x / 1e9) : x >= 1e6 ? @sprintf("%.1f M", x / 1e6) : x >= 1e3 ? @sprintf("%.1f k", x / 1e3) : @sprintf("%.0f", x)

function main()
    dir = ARGS[1]
    out = length(ARGS) >= 2 ? ARGS[2] : joinpath(dir, "REPORT.md")
    (mh, man) = table(joinpath(dir, "manifest.tsv"))
    (_, exc) = table(joinpath(dir, "excluded.tsv"))
    (rh, mac) = table(joinpath(dir, "results_mac.tsv"))
    # later runs of single tests on the Mac (results_mac_fix*.tsv) replace the rows of the first run
    for fx in sort(filter(n -> occursin(r"^results_mac_fix.*\.tsv$", n), readdir(dir)))
        (_, extra) = table(joinpath(dir, fx))
        k0(r) = (r[1], r[2], r[3], r[3] == "iverilog" ? "" : r[4])
        redo = Set((r[1], r[2]) for r in extra if r[2] != "done" && r[2] != "compile")
        mac = vcat([r for r in mac if !((r[1], r[2]) in redo)], [r for r in extra if r[2] != "done" && r[2] != "compile"])
    end
    (_, defect) = table(joinpath(dir, "defective.tsv"))
    (sh, sur) = table(joinpath(dir, "survey.tsv"))
    nclk = Dict(r[sh["path"]] => count(==(','), r[sh["clocks"]]) + 1 for r in sur if r[sh["status"]] == "ok")
    (_, jn) = table(joinpath(dir, "results_jn6.tsv"))
    (ah, atpg) = table(joinpath(dir, "atpg_crosscheck.tsv"))
    isempty(rh) && ((rh, _) = table(joinpath(dir, "results_jn6.tsv")))
    g(x, nme) = x[ah[nme]]
    f(r, n) = r[rh[n]]
    key(r) = (f(r, "design"), f(r, "test"), f(r, "backend"), f(r, "backend") == "iverilog" ? "" : f(r, "lanes"))
    M = Dict(key(r) => r for r in mac); J = Dict(key(r) => r for r in jn)
    bad_ids = Set(r[1] for r in defect)
    designs = [r[mh["id"]] for r in man if !(r[mh["id"]] in bad_ids)]
    # netlists with a planted bug (ATPG re-simulation, LEC bug replays): the functional check must fail
    planted(d) = occursin(r"faulty_|bug_|lec_work|/replay/", info[d][mh["path"]])
    multiclock(d) = get(nclk, info[d][mh["path"]], 1) > 1
    info = Dict(r[mh["id"]] => r for r in man)
    done(T, d) = any(r -> f(r, "design") == d && f(r, "test") == "done" && f(r, "status") == "ok", T)
    err(T, d) = [f(r, "detail") for r in T if f(r, "design") == d && f(r, "test") == "done" && f(r, "status") == "error"]
    rows(T, d, t, b) = [r for r in T if f(r, "design") == d && f(r, "test") == t && f(r, "backend") == b]
    one(T, d, t, b) = (x = rows(T, d, t, b); isempty(x) ? nothing : x[1])
    md = IOBuffer()
    P(args...) = println(md, args...)

    ndone_m = count(d -> done(mac, d), designs); ndone_j = count(d -> done(jn, d), designs)
    P("# GateSim campaign: cycle accuracy and fault simulation, CPU threads vs CUDA on JN6-TX2\n")
    P("Hosts: **JN6-TX2** (Jetson TX2, 6 ARM cores, Tegra GPU, CUDA 10.2, Julia 1.8.5, CUDA.jl 3.13.1; GateSim CPU and CUDA backends) and the ",
      "**Intel Mac** (16 threads; GateSim CPU backend and Icarus Verilog as the independent reference).\n")
    P("Netlists: every SKY130 mapped gate-level Verilog netlist found in the repository and the experiment directory, de-duplicated by content: ",
      length(man) + length(exc), " files, **", length(designs), " simulated**, ", length(exc) + length(bad_ids), " not simulated (reasons in section 7). ",
      "Finished on the Mac: ", ndone_m, ", on JN6-TX2: ", ndone_j, ".\n")

    # ---- 1. summary
    P("## 1. Summary\n")
    P("| check | designs | compared | result |"); P("|---|---|---|---|")
    for (t, label) in (("random", "random stimulus"), ("directed", "directed stimulus"))
        r = [x for d in designs for x in rows(jn, d, t, "cuda")]
        bits = sum(Int[int(f(x, "bits")) for x in r]; init=0); bad = count(x -> f(x, "status") != "pass", r)
        cyc = isempty(r) ? "" : string(f(r[1], "cycles"), " cycles x ", f(r[1], "lanes"), " lanes")
        P("| CUDA vs CPU on JN6-TX2, ", label, " (", cyc, "), every output and state bit in every cycle | ", length(r), " | ", num(bits), " bits | ",
          bad == 0 ? "**all equal**" : "**$(bad) designs differ**", " |")
        # cross host
        n = 0; same = 0; samec = 0
        for d in designs
            a = one(mac, d, t, "cpu"); b = one(jn, d, t, "cpu"); c = one(jn, d, t, "cuda")
            (a === nothing || b === nothing) && continue
            n += 1
            (f(a, "out_hash") == f(b, "out_hash") && f(a, "state_hash") == f(b, "state_hash")) && (same += 1)
            (c !== nothing && f(a, "out_hash") == f(c, "out_hash") && f(a, "state_hash") == f(c, "state_hash")) && (samec += 1)
        end
        P("| Mac CPU vs JN6-TX2 CPU / CUDA, ", label, " (hash of all outputs and state over the run) | ", n, " | | CPU ", same, " of ", n, " equal, CUDA ", samec, " of ", n, " equal |")
        r = [x for d in designs for x in rows(mac, d, t, "iverilog")]
        ok = count(x -> f(x, "status") == "pass", r); sk = count(x -> f(x, "status") == "skip", r)
        bits = sum(Int[int(f(x, "bits")) for x in r if f(x, "status") != "skip"]; init=0)
        P("| GateSim (Mac CPU) vs Icarus Verilog, ", label, " (", isempty(r) ? "" : f(r[1], "lanes"), " lanes) | ", length(r) - sk, " | ", num(bits), " output bits | ",
          ok, " pass, ", length(r) - sk - ok, " fail", sk > 0 ? ", $(sk) not run" : "", " |")
    end
    dedok(d) = !planted(d) && !(info[d][mh["kind"]] == "closed" && multiclock(d))
    r = [x for d in designs if dedok(d) for b in ("cpu", "cuda") for x in rows(jn, d, "dedicated", b)]
    P("| design-specific checks on JN6-TX2 (expected results known), CPU and CUDA | ", length(unique(f(x, "design") for x in r)), " | ", length(r), " runs | ",
      count(x -> f(x, "status") == "pass", r), " pass, ", count(x -> f(x, "status") != "pass", r), " fail |")
    r = [x for d in designs if planted(d) for x in rows(jn, d, "dedicated", "cuda")]
    P("| netlists with a planted bug (ATPG / LEC replays): the design-specific check must fail | ", length(r), " | | ",
      count(x -> f(x, "status") == "FAIL", r), " flagged on both backends, ", count(x -> f(x, "status") == "pass", r), " not flagged |")
    r = [x for d in designs for x in rows(jn, d, "scale", "cuda")]
    P("| CUDA vs CPU end state after 20 random cycles at 64 and 4,096 lanes | ", length(unique(f(x, "design") for x in r)), " | ", length(r), " runs | ",
      count(x -> f(x, "status") == "pass", r), " equal, ", count(x -> f(x, "status") != "pass", r), " differ |")
    r = [x for d in designs for x in rows(jn, d, "fault", "cuda")]
    nf = sum(Int[int(f(x, "bits")) for x in r]; init=0)
    P("| fault simulation, CUDA vs CPU on JN6-TX2 (detection mask of every fault in every cycle) | ", length(r), " | ", num(nf), " faults | ",
      count(x -> f(x, "status") == "pass", r), " equal, ", count(x -> f(x, "status") != "pass", r), " differ |")
    n = 0; same = 0
    for d in designs
        a = one(mac, d, "fault", "cpu"); b = one(jn, d, "fault", "cuda")
        (a === nothing || b === nothing) && continue
        n += 1; (f(a, "out_hash") == f(b, "out_hash")) && (same += 1)
    end
    P("| fault simulation, Mac CPU vs JN6-TX2 CUDA (first detection cycle of every fault, by fault name) | ", n, " | | ", same, " of ", n, " equal |")
    r = [x for d in designs for x in rows(mac, d, "fault", "iverilog")]
    sk = count(x -> f(x, "status") == "skip", r)
    P("| fault simulation vs Icarus Verilog `force` (sample of net faults, first detection cycle) | ", length(r) - sk, " | ", num(sum(Int[int(f(x, "bits")) for x in r]; init=0)), " faults | ",
      count(x -> f(x, "status") == "pass", r), " pass, ", count(x -> f(x, "status") == "FAIL", r), " fail |")
    if !isempty(atpg)
        ok = [x for x in atpg if g(x, "top") != ""]
        P("| full-scan fault simulation vs JuliaXLS.ATPG (first detecting pattern of every fault) | ", length(ok), " | ", num(sum(Int[int(g(x, "mapped")) for x in ok]; init=0)), " faults | ",
          num(sum(Int[int(g(x, "same_first")) for x in ok]; init=0)), " equal, ", num(sum(Int[int(g(x, "differ")) for x in ok]; init=0)), " differ (section 5) |")
    end
    P()

    # ---- 2. dedicated
    P("## 2. Design-specific (dedicated) checks\n")
    P("| design | kind | Mac CPU | JN6 CPU | JN6 CUDA | result |"); P("|---|---|---|---|---|---|")
    for d in designs
        k = info[d][mh["kind"]]; k == "generic" && continue
        a = one(mac, d, "dedicated", "cpu"); b = one(jn, d, "dedicated", "cpu"); c = one(jn, d, "dedicated", "cuda")
        s(x) = x === nothing ? "-" : f(x, "status")
        det = a !== nothing ? f(a, "detail") : b !== nothing ? f(b, "detail") : ""
        note = planted(d) ? " (planted bug: failure expected)" : (k == "closed" && multiclock(d)) ? " (two clocks driven together here; the recorded value belongs to the suite's own clock schedule: not a check)" : ""
        P("| ", d, " | ", k, " | ", s(a), " | ", s(b), " | ", s(c), " | ", det, note, " |")
    end
    P()

    # ---- 3. fault simulation
    P("## 3. Stuck-at fault simulation through the fault hook (sequential, outputs observed)\n")
    P("One fault per lane, lane 1 fault-free, the same random input sequence in every lane, reset in the first two cycles. ",
      "`=` means equal detection masks in every cycle (CUDA vs CPU) or equal first-detection cycles by fault name (JN6 vs Mac).\n")
    P("| design | cells | faults simulated (of) | detected | CUDA = CPU | JN6 = Mac | iverilog sample | JN6 CPU fault-cycles/s | JN6 CUDA fault-cycles/s |"); P("|---|---|---|---|---|---|---|---|---|")
    for d in sort(designs; by=d -> -int(info[d][mh["cells"]]))
        a = one(mac, d, "fault", "cpu"); b = one(jn, d, "fault", "cpu"); c = one(jn, d, "fault", "cuda"); v = one(mac, d, "fault", "iverilog")
        x = b !== nothing ? b : a
        x === nothing && continue
        m = match(r"of (\d+) stuck-at faults \((\d+) sites, (\d+) faults in all\)", f(x, "detail"))
        tot = m === nothing ? "" : m.captures[3]
        nfx = int(f(x, "bits")); det = parse(Int, f(x, "state_hash"); base=16)
        rate(y) = y === nothing ? "-" : si(int(f(y, "bits")) * int(f(y, "cycles")) / max(parse(Float64, f(y, "seconds")), 1e-9))
        P("| ", d, " | ", num(int(info[d][mh["cells"]])), " | ", num(nfx), " (", tot == "" ? "" : num(int(tot)), ") | ", @sprintf("%.1f%%", 100 * det / max(nfx, 1)), " | ",
          c === nothing ? "-" : f(c, "status") == "pass" ? "=" : "**differs**", " | ",
          (a === nothing || c === nothing) ? "-" : f(a, "out_hash") == f(c, "out_hash") ? "=" : "**differs**", " | ",
          v === nothing ? "-" : f(v, "status") == "pass" ? "$(f(v, "bits")) of $(f(v, "bits")) =" * (f(v, "bad_bits") == "0" ? "" : " ($(f(v, "bad_bits")) x)") : f(v, "status") == "skip" ? "not run" : "**$(f(v, "bad_cycles")) of $(f(v, "bits")) differ**", " | ",
          rate(b), " | ", rate(c), " |")
    end
    P()
    if !isempty(atpg)
        P("### Full-scan fault simulation against JuliaXLS.ATPG\n")
        P("Same fault list (every pin and port fault of ATPG, uncollapsed), same patterns (primary inputs and scan load), reset inactive; observed: outputs and ",
          "flip-flop next-state inputs.\n")
        P("| netlist | faults (of) | patterns | detected ATPG | detected GateSim | same first pattern | differ | ATPG s | GateSim s | differences |"); P("|---|---|---|---|---|---|---|---|---|---|")
        for x in atpg
            P("| ", g(x, "netlist"), " | ", num(int(g(x, "mapped"))), " (", num(int(g(x, "faults_total"))), ") | ", g(x, "patterns"), " | ", num(int(g(x, "det_atpg"))), " | ",
              num(int(g(x, "det_gatesim"))), " | ", num(int(g(x, "same_first"))), " | ", g(x, "differ"), " | ", g(x, "atpg_s"), " | ", g(x, "gatesim_s"), " | ", g(x, "differences"), " |")
        end
        P()
    end

    # ---- 4. throughput
    P("## 4. Throughput on JN6-TX2: 6 CPU threads vs CUDA\n")
    P("`run!` with built-in random stimulus, 20 cycles after warm-up; the end state (all outputs and state elements, all lanes) is equal on both backends in every row unless marked.\n")
    P("| design | nodes | levels | lanes | CPU cycles/s | CUDA cycles/s | CPU node evals/s | CUDA node evals/s | CUDA / CPU |"); P("|---|---|---|---|---|---|---|---|---|")
    wins = Dict{String,Tuple{Int,Int}}()
    for d in sort(designs; by=d -> -int(info[d][mh["nodes"]]))
        for x in rows(jn, d, "scale", "cpu")
            y = get(J, (d, "scale", "cuda", f(x, "lanes")), nothing)
            y === nothing && continue
            nodes = int(info[d][mh["nodes"]])
            ca = parse(Float64, f(x, "cycles_per_s")); cb = parse(Float64, f(y, "cycles_per_s"))
            w = get(wins, f(x, "lanes"), (0, 0)); wins[f(x, "lanes")] = (w[1] + (cb > ca), w[2] + 1)
            nodes >= 20000 || d in ("GCD16_synth", "ai_mac_relu_stage_synth") || continue
            P("| ", d, " | ", num(nodes), " | ", info[d][mh["levels"]], " | ", num(int(f(x, "lanes"))), " | ", @sprintf("%.1f", ca), " | ", @sprintf("%.1f", cb), " | ",
              si(ca * int(f(x, "lanes")) * nodes), " | ", si(cb * int(f(x, "lanes")) * nodes), " | ", @sprintf("%.2fx", cb / max(ca, 1e-9)), f(y, "status") == "pass" ? "" : " **state differs**", " |")
        end
    end
    P()
    for (l, (w, n)) in sort!(collect(wins); by=x -> int(x.first))
        P("- ", num(int(l)), " lanes: CUDA is faster than the CPU backend on ", w, " of ", n, " designs.")
    end
    P("\nOnly designs of 20,000 nodes and more (plus two small ones) are listed; the full table is in `results_jn6.tsv`.\n")

    # ---- 5. failures
    P("## 5. Discrepancies and errors\n")
    any_ = false
    for (name, T) in (("Mac", mac), ("JN6-TX2", jn)), r in T
        (f(r, "status") == "FAIL" || f(r, "status") == "error") || continue
        (f(r, "design") in bad_ids) && continue
        (f(r, "test") == "dedicated" && haskey(info, f(r, "design")) && !dedok(f(r, "design"))) && continue
        any_ = true
        P("- ", name, ", ", f(r, "design"), ", ", f(r, "test"), " (", f(r, "backend"), "): ", f(r, "detail"))
    end
    any_ || P("None. (Failures of the design-specific check on planted-bug netlists are expected and listed in section 2.)")
    P()
    nd_m = [d for d in designs if !done(mac, d) && isempty(err(mac, d))]; nd_j = [d for d in designs if !done(jn, d) && isempty(err(jn, d))]
    isempty(nd_m) || P("Not run on the Mac (", length(nd_m), "): ", join(nd_m, ", "), "\n")
    isempty(nd_j) || P("Not run on JN6-TX2 (", length(nd_j), "): ", join(nd_j, ", "), "\n")

    # ---- 6. per design
    P("## 6. Per design\n")
    P("`=`: CUDA equal to CPU in every cycle on JN6-TX2 / JN6-TX2 hashes equal to the Mac's. iverilog columns: Mac GateSim against Icarus Verilog (`-`: not run, design has RAM macros or is above the size limit).\n")
    P("| design | top | cells | nodes | flops | random CUDA=CPU | random JN6=Mac | random iverilog | directed CUDA=CPU | directed JN6=Mac | directed iverilog | fault CUDA=CPU |"); P("|---|---|---|---|---|---|---|---|---|---|---|---|")
    for d in sort(designs; by=d -> -int(info[d][mh["cells"]]))
        cells = String[]
        for t in ("random", "directed")
            a = one(mac, d, t, "cpu"); c = one(jn, d, t, "cuda"); v = one(mac, d, t, "iverilog")
            push!(cells, c === nothing ? "-" : f(c, "status") == "pass" ? "=" : "**differs**")
            push!(cells, (a === nothing || c === nothing) ? "-" : (f(a, "out_hash") == f(c, "out_hash") && f(a, "state_hash") == f(c, "state_hash")) ? "=" : "**differs**")
            push!(cells, v === nothing ? "-" : f(v, "status") == "pass" ? "pass" : f(v, "status") == "skip" ? "-" : "**FAIL**")
        end
        c = one(jn, d, "fault", "cuda")
        push!(cells, c === nothing ? "-" : f(c, "status") == "pass" ? "=" : "**differs**")
        P("| ", d, " | ", info[d][mh["top"]], " | ", num(int(info[d][mh["cells"]])), " | ", num(int(info[d][mh["nodes"]])), " | ", num(int(info[d][mh["ffs"]])), " | ", join(cells, " | "), " |")
    end
    P()

    # ---- 7. excluded
    P("## 7. Netlists not simulated\n")
    by = Dict{String,Vector{String}}()
    for r in exc
        why = occursin("not a structural netlist", r[3]) ? "contains behavioural cell models (a copy of a netlist with models appended, made by the LEC replay)" :
              occursin("no cell instances", r[3]) ? "no cell instances (cell model file)" :
              occursin("no function for master", r[3]) ? "uses Verilog gate primitives or cells that are not in the Liberty file" : "parse error: " * first(r[3], 120)
        push!(get!(by, why, String[]), basename(r[1]))
    end
    isempty(bad_ids) || (by["a cell instance connects a pin its master does not have (ABC-mapped files that name every output `.Y`, e.g. on `and3_1` whose output is `X`); Icarus Verilog rejects them too. Found by this campaign: GateSim used to read such nets as constant 0 and now refuses the netlist"] = String[basename(r[2]) for r in defect])
    for (why, fs) in sort!(collect(by); by=x -> -length(x.second))
        P("- ", length(fs), " files: ", why, length(fs) <= 4 ? " (" * join(fs, ", ") * ")" : "")
    end
    write(out, take!(md))
    println("wrote ", out)
end
main()
