# Netlist -> levelized AND / XOR graph with inverted edges (an AIG with native XOR nodes).
#
# Node array index 1 is constant 0; then the sources (primary inputs, flip-flop and latch state,
# macro outputs, clock-gate outputs); then the logic nodes sorted by level, so that a level is a
# contiguous index range and all nodes of a level can be evaluated in parallel.
# A literal is `(index - 1) << 1 | inverted`; literal 0 is false, literal 1 is true.

const Lit = UInt32
const LIT0 = Lit(0)
const LIT1 = Lit(1)

mutable struct Aig
    fa::Vector{Lit}
    fb::Vector{Lit}
    kind::Vector{UInt8}             # per node id (0-based id n is at n + 1)
    tab::Dict{UInt64,Lit}
end
const K_SRC = 0x00
const K_AND = 0x01
const K_XOR = 0x02

Aig() = Aig(Lit[0], Lit[0], UInt8[K_SRC], Dict{UInt64,Lit}())
@inline _nnodes(g::Aig) = length(g.kind)
@inline function _new!(g::Aig, k::UInt8, a::Lit, b::Lit)::Lit
    push!(g.fa, a); push!(g.fb, b); push!(g.kind, k)
    Lit((length(g.kind) - 1) << 1)
end
newsrc!(g::Aig) = _new!(g, K_SRC, LIT0, LIT0)
"Buffer node: a node of its own that copies `a` (never merged with another node)."
buf!(g::Aig, a::Lit) = _new!(g, K_AND, a, a)

function and!(g::Aig, a::Lit, b::Lit)::Lit
    (a == LIT0 || b == LIT0) && return LIT0
    a == LIT1 && return b
    b == LIT1 && return a
    a == b && return a
    a == (b ⊻ LIT1) && return LIT0
    a > b && ((a, b) = (b, a))
    key = (UInt64(a) << 32) | UInt64(b)
    r = get(g.tab, key, typemax(Lit))
    r != typemax(Lit) && return r
    # ~(p & q) & ~(~p & ~q) is p xor q: one XOR node instead of three ANDs
    if (a & b & LIT1) == LIT1
        na = Int(a >> 1) + 1; nb = Int(b >> 1) + 1
        @inbounds if g.kind[na] == K_AND && g.kind[nb] == K_AND && g.fa[na] != g.fb[na] && g.fa[nb] != g.fb[nb]
            p = g.fa[na]; q = g.fb[na]; u = g.fa[nb]; v = g.fb[nb]
            if (p == (u ⊻ LIT1) && q == (v ⊻ LIT1)) || (p == (v ⊻ LIT1) && q == (u ⊻ LIT1))
                r = xor!(g, p, q)
                g.tab[key] = r
                return r
            end
        end
    end
    r = _new!(g, K_AND, a, b)
    g.tab[key] = r
    r
end
function xor!(g::Aig, a::Lit, b::Lit)::Lit
    inv = (a ⊻ b) & LIT1
    a &= ~LIT1; b &= ~LIT1
    a == b && return inv
    a == LIT0 && return b | inv
    b == LIT0 && return a | inv
    a > b && ((a, b) = (b, a))
    key = (UInt64(b) << 32) | UInt64(a)              # b > a: disjoint from the AND keys
    get!(() -> _new!(g, K_XOR, a, b), g.tab, key) ⊻ inv
end
or!(g::Aig, a::Lit, b::Lit) = and!(g, a ⊻ LIT1, b ⊻ LIT1) ⊻ LIT1
mux!(g::Aig, s::Lit, t::Lit, e::Lit) = or!(g, and!(g, s, t), and!(g, s ⊻ LIT1, e))

function emit!(g::Aig, e::BX, env::Vector{Lit})::Lit
    e.op === :var && return @inbounds env[e.k]
    e.op === :const && return e.k == 1 ? LIT1 : LIT0
    e.op === :not && return emit!(g, e.args[1], env) ⊻ LIT1
    a = emit!(g, e.args[1], env); b = emit!(g, e.args[2], env)
    e.op === :and ? and!(g, a, b) : e.op === :or ? or!(g, a, b) : xor!(g, a, b)
end

# ---- macros ------------------------------------------------------------------------------------

"One port of a synchronous RAM. Pin names are bus names of the macro (`addr0` for `addr0[8:0]`)."
Base.@kwdef struct RamPort
    clk::String
    en::String = ""                 # chip select ("" : always enabled)
    en_low::Bool = true
    we::String = ""                 # write enable ("" : read-only port)
    we_low::Bool = true
    addr::String
    din::String = ""
    dout::String = ""
    wmask::String = ""
end

"Synchronous RAM: read data appears after the clock edge that samples the address; writes are masked per `mask_bits`."
Base.@kwdef struct RamSpec
    depth::Int
    width::Int
    mask_bits::Int = 0              # data bits per write-mask bit (0: no mask)
    ports::Vector{RamPort}
end

"""
    MacroSpec(master; inputs, outputs, model=nothing)

A cell without a Liberty function. With `model === nothing` it is a black box: its outputs are free
sources (set with `poke!` on `"inst.pin"`, 0 by default) and its inputs can be read with `peek`.
`model::RamSpec` simulates it as a synchronous memory. Pin names are bit level (`dout0[3]`).
"""
struct MacroSpec
    master::String
    inputs::Vector{String}
    outputs::Vector{String}
    model::Union{Nothing,RamSpec}
end
MacroSpec(master::AbstractString; inputs, outputs, model=nothing) =
    MacroSpec(String(master), collect(String, inputs), collect(String, outputs), model)

_busbits(name::AbstractString, n::Int) = String[string(name, "[", k, "]") for k in 0:n-1]

"""
    openram_1rw1r(master; width, depth, mask_bits=8) -> MacroSpec

OpenRAM dual-port macro (`sky130_sram_*_1rw1r_<width>x<depth>_<mask>`): port 0 read/write
(`clk0 csb0 web0 wmask0 addr0 din0 dout0`), port 1 read (`clk1 csb1 addr1 dout1`).
With no keywords the sizes are taken from the master name.
"""
function openram_1rw1r(master::AbstractString; width::Int=0, depth::Int=0, mask_bits::Int=-1)
    mm = match(r"_(\d+)x(\d+)_(\d+)$", master)
    if mm !== nothing
        width == 0 && (width = parse(Int, mm[1]))
        depth == 0 && (depth = parse(Int, mm[2]))
        mask_bits < 0 && (mask_bits = parse(Int, mm[3]))
    end
    (width > 0 && depth > 0) || error("openram_1rw1r: cannot infer width / depth from '$(master)'")
    mask_bits < 0 && (mask_bits = 0)
    ab = max(1, ceil(Int, log2(depth)))
    nm = mask_bits == 0 ? 0 : cld(width, mask_bits)
    ins = vcat(["clk0", "csb0", "web0"], _busbits("wmask0", nm), _busbits("addr0", ab), _busbits("din0", width),
               ["clk1", "csb1"], _busbits("addr1", ab))
    nm == 1 && (ins = replace(ins, "wmask0[0]" => "wmask0"))
    outs = vcat(_busbits("dout0", width), _busbits("dout1", width))
    model = RamSpec(depth=depth, width=width, mask_bits=mask_bits, ports=[
        RamPort(clk="clk0", en="csb0", we="web0", addr="addr0", din="din0", dout="dout0", wmask=nm == 0 ? "" : "wmask0"),
        RamPort(clk="clk1", en="csb1", addr="addr1", dout="dout1")])
    MacroSpec(String(master), ins, outs, model)
end

struct MacroInst
    name::String
    master::String
    in_lits::Dict{String,Lit}
    out_idx::Dict{String,Int32}
    model::Union{Nothing,RamSpec}
end

# ---- compiled netlist --------------------------------------------------------------------------

struct FlopGroup
    clock::Int                      # index into `clocks`
    negedge::Bool
    range::UnitRange{Int}           # into the ff_* arrays
end

"""
Levelized netlist ready for simulation (see `compile_netlist`).

Indices are 1-based positions in the value array; `lit >> 1 + 1` is the index of a literal.
"""
struct CompiledNetlist
    top::String
    nnodes::Int
    nsrc::Int                               # indices 1:nsrc are constant 0 and the sources
    fa::Vector{Lit}
    fb::Vector{Lit}
    isxor::Vector{Bool}
    level_ptr::Vector{Int}                  # level l is level_ptr[l] : level_ptr[l+1]-1
    xor_ptr::Vector{Int}                    # within level l the XOR nodes are xor_ptr[l] : level_ptr[l+1]-1
    # names
    netnames::Vector{String}
    netid::Dict{String,Int32}
    net_lit::Vector{Lit}
    net_owner::BitVector                    # the net has a node of its own (it can be forced)
    inputs::Vector{Pair{String,Lit}}        # bit name => literal, port order
    outputs::Vector{Pair{String,Lit}}
    buses::Dict{String,Vector{Lit}}         # port name => literals, LSB first
    bus_dir::Dict{String,Symbol}
    # clocks and state
    clocks::Vector{String}
    clock_idx::Vector{Int32}
    ff_name::Vector{String}
    ff_s::Vector{Int32}                     # state index
    ff_d::Vector{Lit}
    ff_en::Vector{Lit}                      # clock-gate enable (LIT1: none)
    ff_clr::Vector{Lit}
    ff_pre::Vector{Lit}
    ff_clr0::Vector{Lit}                    # the same resolved to a source (for the pre-evaluation override)
    ff_pre0::Vector{Lit}
    groups::Vector{FlopGroup}
    async_ff::Vector{Int32}                 # flops with an asynchronous set / reset
    async_passes::Int                       # override passes before evaluation
    la_name::Vector{String}
    la_s::Vector{Int32}
    la_d::Vector{Lit}
    la_en::Vector{Lit}
    la_clr::Vector{Lit}
    la_pre::Vector{Lit}
    need_settle::Bool                       # latches, or set / reset driven by logic: iterate to a fixed point
    two_phase::Bool                         # the clock is read as data: evaluate both clock phases
    macros::Vector{MacroInst}
    # fault sites
    faultable::Bool
    cell_index::Dict{String,Int32}
    cell_master::Vector{String}
    pin_lit::Dict{Tuple{Int32,String},Lit}  # (cell, input pin) => literal of the pin's own node
    pin_net::Dict{Tuple{Int32,String},Int32}
    pin_out::Dict{Tuple{Int32,String},Bool}
    net_fanout::Vector{Int32}
    drv_cell::Vector{Int32}                 # one entry per cell output pin: cell, pin, net
    drv_pin::Vector{String}
    drv_net::Vector{Int32}
    own_nets::Bool                          # every driven net has a node of its own
    # statistics
    ncells::Int
    nand::Int
    nxor::Int
    nbuf::Int
    warnings::Vector{String}
end

nlevels(c::CompiledNetlist) = length(c.level_ptr) - 1
ngates(c::CompiledNetlist) = c.nnodes - c.nsrc

function Base.show(io::IO, c::CompiledNetlist)
    print(io, "CompiledNetlist(", c.top, ": ", c.ncells, " cells -> ", ngates(c), " nodes (", c.nand, " AND, ",
          c.nxor, " XOR, ", c.nbuf, " BUF) in ", nlevels(c), " levels; ", length(c.ff_s), " flops, ",
          length(c.la_s), " latches, ", length(c.macros), " macros, clocks ", c.clocks,
          c.two_phase ? ", two-phase" : "", c.need_settle ? ", settle loop" : "",
          c.faultable ? ", faultable" : "", ")")
end

@inline lit_index(l::Lit) = Int(l >> 1) + 1
@inline lit_inv(l::Lit) = (l & LIT1) == LIT1

struct _SeqRec
    cell::Int32
    state::Lit
    d::Lit
    clk::Lit
    clr::Lit
    pre::Lit
end

"""
    compile_netlist(nl, lib; macros=MacroSpec[], faultable=false, clocks=String[]) -> CompiledNetlist

Compile a gate netlist with the cell functions `lib` (`cell_functions(liberty_paths)`).

- `faultable=true` gives every net a node of its own and every cell input pin on a multi-fanout net
  a buffer node, so that stuck-at faults on nets and pins can be injected with `force!`. Without it
  buffers, inverters and structurally equal gates share nodes (smaller and faster).
- `own_nets=true` gives every net a node of its own but adds no pin nodes (needed by `resimulate`).
- `macros` describes cells that have no Liberty function (black boxes or RAM models).
- `clocks` names extra clock inputs (clocks that reach no flip-flop directly).
"""
function compile_netlist(nl::GNetlist, lib::Dict{String,CellFn}; macros=MacroSpec[], faultable::Bool=false,
                         own_nets::Bool=faultable, clocks=String[])::CompiledNetlist
    own_nets |= faultable
    warnings = String[]
    mspec = Dict{String,MacroSpec}(m.master => m for m in macros)
    nnets = length(nl.netnames)
    ncell = length(nl.cells)
    # ---- masters
    missing_m = Dict{String,Int}(); unsup = Dict{String,String}()
    for c in nl.cells
        haskey(mspec, c.master) && continue
        f = get(lib, c.master, nothing)
        if f === nothing
            missing_m[c.master] = get(missing_m, c.master, 0) + 1
        elseif f.kind === :unsupported
            unsup[c.master] = f.note
        end
    end
    # a connection to a pin the master does not have (wrong output pin name of a mapping script) would
    # leave the net undriven; power pins are ignored
    badpin = String[]
    for c in nl.cells
        haskey(mspec, c.master) && continue
        f = get(lib, c.master, nothing)
        (f === nothing || f.kind === :unsupported) && continue
        for (pin, _) in c.pins
            (pin in f.vars || pin in f.inputs || pin in f.outputs || occursin(r"^(VPWR|VGND|VPB|VNB|VDD|VSS|VCC|GND)$", pin)) && continue
            length(badpin) < 4 && push!(badpin, "$(c.name).$(pin) ($(c.master))")
        end
    end
    isempty(badpin) || error("GateSim: connection to a pin the cell does not have: ", join(badpin, ", "), length(badpin) == 4 ? ", ..." : "")
    isempty(missing_m) || error("GateSim: no function for master(s) ", join(sort!(collect(keys(missing_m))), ", "),
                                " (not in the Liberty files; describe macros with MacroSpec)")
    isempty(unsup) || error("GateSim: unsupported cell(s): ", join(("$(k) ($(v))" for (k, v) in unsup), "; "))
    varidx = Dict{String,Dict{String,Int}}()
    for c in nl.cells
        haskey(mspec, c.master) && continue
        haskey(varidx, c.master) && continue
        f = lib[c.master]
        varidx[c.master] = Dict{String,Int}(v => i for (i, v) in enumerate(f.vars))
        f.tristate && push!(warnings, "three-state cell $(c.master): simulated as always enabled")
    end

    g = Aig()
    net_lit = fill(typemax(Lit), nnets)            # typemax: not resolved yet
    net_lit[NET0] = LIT0; net_lit[NET1] = LIT1
    owned = Bool[true]                             # per node: some net owns it
    function own!(l::Lit)::Lit
        if own_nets
            n = Int(l >> 1) + 1
            while length(owned) < _nnodes(g); push!(owned, false); end
            # Logic nodes are shared between cells by structural hashing, so a net never takes one as its
            # own: a force or a delay on it would leak into the other cell. Only a fresh source is taken.
            if (l & LIT1) == LIT1 || n == 1 || owned[n] || g.kind[n] != K_SRC
                l = buf!(g, l)
                push!(owned, true)
            else
                owned[n] = true
            end
        end
        l
    end
    ndrv = zeros(Int32, nnets)                     # drivers per net
    function drive!(net::Int32, l::Lit, who::String)
        net <= 2 && return
        ndrv[net] += Int32(1)
        if ndrv[net] > 1
            push!(warnings, "net $(nl.netnames[net]) has several drivers (kept the first, ignored $(who))")
            return
        end
        net_lit[net] = own!(l)
    end

    # ---- primary inputs
    inputs = Pair{String,Lit}[]
    pi_of_node = Dict{Int,String}()
    for (name, dir, net) in nl.ports
        (dir === :input || dir === :inout) || continue
        if net <= 2 || net_lit[net] != typemax(Lit)          # tied or aliased to an earlier input
            push!(inputs, name => net_lit[net])
            continue
        end
        l = newsrc!(g)
        pi_of_node[lit_index(l)] = name
        drive!(net, l, "port " * name)
        push!(inputs, name => net_lit[net])
        dir === :inout && push!(warnings, "inout port $(name) is simulated as an input")
    end
    pi_src = Dict{Lit,String}()                               # source literal of each primary input
    for (i, nm) in pi_of_node; pi_src[Lit((i - 1) << 1)] = nm; end

    # ---- net fanout (cell input pins), for pin fault sites
    fan = zeros(Int32, nnets)
    isout(c::GCell, pin::String) = haskey(mspec, c.master) ? (pin in mspec[c.master].outputs) : (pin in lib[c.master].outputs)
    for c in nl.cells, (pin, net) in c.pins
        isout(c, pin) || (fan[net] += Int32(1))
    end
    for (_, dir, net) in nl.ports
        dir === :output && (fan[net] += Int32(1))
    end

    # ---- sequential cells, clock gates and macros: their outputs are sources
    cellkind = Vector{Symbol}(undef, ncell)
    seq_state = Dict{Int32,Lit}()
    icg_of = Dict{Int,Int32}()                                # pseudo source index -> cell
    macro_out = Dict{Int32,Dict{String,Int32}}()
    maxvars = 0
    for (ci, c) in enumerate(nl.cells)
        if haskey(mspec, c.master)
            cellkind[ci] = :macro
            ms = mspec[c.master]
            od = Dict{String,Int32}()
            for (pin, net) in c.pins
                pin in ms.outputs || continue
                l = newsrc!(g)
                od[pin] = Int32(lit_index(l))
                drive!(net, l, c.name * "." * pin)
            end
            macro_out[Int32(ci)] = od
            continue
        end
        f = lib[c.master]
        cellkind[ci] = f.kind
        maxvars = max(maxvars, length(f.vars))
        if f.kind === :ff || f.kind === :latch
            s = newsrc!(g)
            seq_state[Int32(ci)] = s
            nv = length(f.vars)
            env = fill(LIT0, nv)
            env[nv-1] = s; env[nv] = s ⊻ LIT1
            vi = varidx[c.master]
            for (pin, net) in c.pins
                k = findfirst(==(pin), f.outputs)
                k === nothing && continue
                fn = f.out_fn[k]
                fn === nothing && continue
                _only_state(fn, nv) || error("GateSim: output $(pin) of $(c.master) depends on input pins; not supported")
                drive!(net, emit!(g, fn, env), c.name * "." * pin)
            end
        elseif f.kind === :icg
            l = newsrc!(g)
            icg_of[lit_index(l)] = Int32(ci)
            for (pin, net) in c.pins
                pin in f.outputs && drive!(net, l, c.name * "." * pin)
            end
        end
    end

    # ---- combinational cells in topological order (Kahn)
    comb = Int32[Int32(i) for i in 1:ncell if cellkind[i] === :comb]
    resolved = net_lit .!= typemax(Lit)
    rd_cnt = zeros(Int32, nnets + 1)
    indeg = zeros(Int32, ncell)
    drives_net = falses(nnets)
    for ci in comb
        c = nl.cells[ci]; f = lib[c.master]
        for (pin, net) in c.pins
            pin in f.outputs && (drives_net[net] = true)
        end
    end
    for ci in comb
        c = nl.cells[ci]; f = lib[c.master]
        for (pin, net) in c.pins
            (pin in f.outputs) && continue
            if !resolved[net] && drives_net[net]
                indeg[ci] += Int32(1)
                rd_cnt[net+1] += Int32(1)
            end
        end
    end
    rd_ptr = cumsum(rd_cnt) .+ Int32(1)
    rd = Vector{Int32}(undef, rd_ptr[end] - 1)
    fill_pos = copy(rd_ptr)
    for ci in comb
        c = nl.cells[ci]; f = lib[c.master]
        for (pin, net) in c.pins
            (pin in f.outputs) && continue
            if !resolved[net] && drives_net[net]
                rd[fill_pos[net]] = ci
                fill_pos[net] += Int32(1)
            end
        end
    end
    env = fill(LIT0, max(maxvars, 1))
    pin_lit = Dict{Tuple{Int32,String},Lit}()
    pin_net = Dict{Tuple{Int32,String},Int32}()
    nundriven = 0
    # literal seen by an input pin (a buffer node of its own when the pin is a separate fault site)
    function pinlit!(ci::Int32, pin::String, net::Int32, site::Bool)::Lit
        l = net_lit[net]
        if l == typemax(Lit)                                   # undriven net: constant 0
            nundriven += 1
            net_lit[net] = l = LIT0
        end
        if faultable && site
            if fan[net] > 1 || net <= 2 || !lit_plain(l)
                l = buf!(g, l)
                pin_lit[(ci, pin)] = l
            end
        end
        l
    end
    lit_plain(l::Lit) = (l & LIT1) == LIT0 && l != LIT0
    queue = Int32[ci for ci in comb if indeg[ci] == 0]
    done = 0
    qh = 1
    while qh <= length(queue)
        ci = queue[qh]; qh += 1; done += 1
        c = nl.cells[ci]; f = lib[c.master]; vi = varidx[c.master]
        fill!(env, LIT0)
        for (pin, net) in c.pins
            (pin in f.outputs) && continue
            k = get(vi, pin, 0)
            k == 0 && continue
            env[k] = pinlit!(ci, pin, net, true)
        end
        for (pin, net) in c.pins
            k = findfirst(==(pin), f.outputs)
            k === nothing && continue
            fn = f.out_fn[k]
            if fn === nothing
                net > 2 && ndrv[net] == 0 && push!(warnings, "output $(c.name).$(pin) of $(c.master) has no function: constant 0")
                drive!(net, LIT0, c.name * "." * pin)
            else
                drive!(net, emit!(g, fn, env), c.name * "." * pin)
            end
            net <= 2 && continue
            for j in rd_ptr[net]:rd_ptr[net+1]-1
                r = rd[j]
                indeg[r] -= Int32(1)
                indeg[r] == 0 && push!(queue, r)
            end
        end
    end
    if done < length(comb)
        stuck = [nl.cells[ci].name for ci in comb if indeg[ci] > 0]
        error("GateSim: combinational loop through ", length(stuck), " cell(s), e.g. ",
              join(stuck[1:min(5, end)], ", "), "; not supported")
    end

    # ---- sequential cell inputs
    ffs = _SeqRec[]; las = _SeqRec[]
    icg_info = Dict{Int,Tuple{Lit,Lit,Bool}}()                 # pseudo source index -> (clock, enable, negedge style)
    function seq_env!(ci::Int32, c::GCell, f::CellFn, clockvars::Set{Int})
        vi = varidx[c.master]
        fill!(env, LIT0)
        for (pin, net) in c.pins
            (pin in f.outputs) && continue
            k = get(vi, pin, 0)
            k == 0 && continue
            env[k] = pinlit!(ci, pin, net, !(k in clockvars))
        end
    end
    for (ci, c) in enumerate(nl.cells)
        k = cellkind[ci]
        ci32 = Int32(ci)
        if k === :ff || k === :latch
            f = lib[c.master]
            cv = Set{Int}(); k === :ff && f.clock !== nothing && _bx_vars!(cv, f.clock)
            seq_env!(ci32, c, f, cv)
            s = seq_state[ci32]
            nv = length(f.vars)
            env[nv-1] = s; env[nv] = s ⊻ LIT1
            (f.next_state === nothing || f.clock === nothing) && error("GateSim: $(c.master) has no next_state / clock function")
            d = emit!(g, f.next_state, env)
            ck = emit!(g, f.clock, env)
            clr = f.clear === nothing ? LIT0 : emit!(g, f.clear, env)
            pre = f.preset === nothing ? LIT0 : emit!(g, f.preset, env)
            f.preset_wins && clr != LIT0 && pre != LIT0 && (clr = and!(g, clr, pre ⊻ LIT1))
            push!(k === :ff ? ffs : las, _SeqRec(ci32, s, d, ck, clr, pre))
        elseif k === :icg
            f = lib[c.master]
            cv = Set{Int}(); _bx_vars!(cv, f.clock)
            seq_env!(ci32, c, f, cv)
            src = findfirst(==(ci32), icg_of)
            icg_info[src] = (emit!(g, f.clock, env), emit!(g, f.next_state, env), f.icg_negedge)
        end
    end
    macro_insts = MacroInst[]
    for (ci, c) in enumerate(nl.cells)
        cellkind[ci] === :macro || continue
        ms = mspec[c.master]
        ins = Dict{String,Lit}()
        for (pin, net) in c.pins
            pin in ms.outputs && continue
            ins[pin] = pinlit!(Int32(ci), pin, net, false)
        end
        push!(macro_insts, MacroInst(c.name, c.master, ins, macro_out[Int32(ci)], ms.model))
    end
    # nets without a driver (not an input, no cell output): constant 0
    for net in 3:nnets
        if net_lit[net] == typemax(Lit)
            net_lit[net] = LIT0
            fan[net] > 0 && (nundriven += 1)
        end
    end
    nundriven > 0 && push!(warnings, "$(nundriven) undriven net(s) / pin connections read as constant 0")
    nl.floating > 0 && push!(warnings, "$(nl.floating) unconnected cell pin(s)")

    # ---- clocks: every flip-flop clock must resolve to a primary input through buffers, inverters and clock gates
    clock_names = String[]; clock_src = Lit[]
    function clock_id!(src::Lit)::Int
        i = findfirst(==(src), clock_src)
        i === nothing || return i
        push!(clock_src, src); push!(clock_names, pi_src[src])
        length(clock_src)
    end
    function resolve_clock(l::Lit)                             # -> (clock id, inverted, enable) or nothing
        en = LIT1
        for _ in 1:10_000
            n = lit_index(l); inv = l & LIT1
            if g.kind[n] == K_AND && g.fa[n] == g.fb[n]
                l = g.fa[n] ⊻ inv
            elseif haskey(icg_info, n)
                (ck, e, _) = icg_info[n]
                en = and!(g, en, e)
                l = ck ⊻ inv
            elseif haskey(pi_src, l & ~LIT1)
                return (clock_id!(l & ~LIT1), inv == LIT1, en)
            else
                return nothing
            end
        end
        nothing
    end
    for nm in clocks
        k = findfirst(p -> p.first == nm, inputs)
        k === nothing && error("GateSim: clock '$(nm)' is not an input port")
        clock_id!(inputs[k].second & ~LIT1)
    end
    ffrec = Tuple{Int,Bool,Lit,_SeqRec}[]
    bad = String[]
    for r in ffs
        rc = resolve_clock(r.clk)
        if rc === nothing
            push!(bad, nl.cells[r.cell].name)
        else
            push!(ffrec, (rc[1], rc[2], rc[3], r))
        end
    end
    isempty(bad) || error("GateSim: ", length(bad), " flip-flop(s) clocked by logic or by another flip-flop (e.g. ",
                          join(bad[1:min(5, end)], ", "), "); derived clocks are not supported")
    for mi in macro_insts
        mi.model === nothing && continue
        for p in mi.model.ports
            l = get(mi.in_lits, p.clk, nothing)
            l === nothing && continue
            resolve_clock(l) === nothing && push!(warnings, "RAM $(mi.name): port clock $(p.clk) is not a primary clock; the port follows the common clock")
        end
    end
    sort!(ffrec; by=x -> (x[1], x[2]), alg=MergeSort)

    # ---- live nodes: everything a net, a state element, a macro or a fault site refers to
    nn = _nnodes(g)
    live = falses(nn)
    live[1] = true
    mark(l::Lit) = (l == typemax(Lit) || (live[lit_index(l)] = true); nothing)
    for n in 1:nn; g.kind[n] == K_SRC && (live[n] = true); end
    foreach(mark, net_lit)
    foreach(mark, values(pin_lit))
    for (_, _, en, r) in ffrec; mark(en); mark(r.d); mark(r.clr); mark(r.pre); mark(r.clk); end
    for r in las; mark(r.d); mark(r.clk); mark(r.clr); mark(r.pre); end
    for mi in macro_insts; foreach(mark, values(mi.in_lits)); end
    for n in nn:-1:2
        (live[n] && g.kind[n] != K_SRC) || continue
        live[lit_index(g.fa[n])] = true; live[lit_index(g.fb[n])] = true
    end

    # ---- which nodes read a clock as data?
    inclk = falses(nn)
    for s in clock_src; inclk[lit_index(s)] = true; end
    for n in keys(icg_info); inclk[n] = true; end
    two_phase = false
    for n in 2:nn
        (g.kind[n] == K_SRC || !live[n]) && continue
        a = lit_index(g.fa[n]); b = lit_index(g.fb[n])
        if g.fa[n] == g.fb[n]
            inclk[a] && (inclk[n] = true)
        elseif inclk[a] || inclk[b]
            two_phase = true
        end
    end
    isclk(l::Lit) = inclk[lit_index(l)]
    for (_, _, en, r) in ffrec
        (isclk(r.d) || isclk(r.clr) || isclk(r.pre) || isclk(en)) && (two_phase = true)
    end
    for r in las
        (isclk(r.d) || isclk(r.clk) || isclk(r.clr) || isclk(r.pre)) && (two_phase = true)
    end

    # ---- levels and renumbering
    level = zeros(Int32, nn)
    maxlev = 0
    for n in 2:nn
        (g.kind[n] == K_SRC || !live[n]) && continue
        lv = max(level[lit_index(g.fa[n])], level[lit_index(g.fb[n])]) + Int32(1)
        level[n] = lv
        maxlev = max(maxlev, Int(lv))
    end
    cnt = zeros(Int, maxlev + 2)
    for n in 1:nn; live[n] && (cnt[level[n]+2] += 1); end
    start = cumsum(cnt) .+ 1                                   # start[l+1]: first index of level l
    perm = zeros(Int32, nn)
    pos = copy(start)
    for n in 1:nn                                              # sources keep their order
        (live[n] && level[n] == 0) || continue
        perm[n] = Int32(pos[1]); pos[1] += 1
    end
    # Within a level: AND nodes first, then XOR nodes, each sorted by the position of their later fan-in,
    # so that the reads of a level sweep the earlier levels in address order.
    bylevel = [Int32[] for _ in 1:maxlev]
    for n in 2:nn
        live[n] && level[n] > 0 && push!(bylevel[level[n]], Int32(n))
    end
    for l in 1:maxlev
        key(n) = (g.kind[n] == K_XOR, max(perm[lit_index(g.fa[n])], perm[lit_index(g.fb[n])]),
                  min(perm[lit_index(g.fa[n])], perm[lit_index(g.fb[n])]))
        for n in sort!(bylevel[l]; by=key)
            perm[n] = Int32(pos[l+1]); pos[l+1] += 1
        end
    end
    xcount = zeros(Int, maxlev + 1)
    for n in 1:nn; live[n] && g.kind[n] == K_XOR && (xcount[level[n]] += 1); end
    @assert perm[1] == 1
    nold = nn
    nn = count(live)
    rl(l::Lit) = Lit((perm[lit_index(l)] - 1) << 1) | (l & LIT1)
    fa = zeros(Lit, nn); fb = zeros(Lit, nn); isx = fill(false, nn)
    nand = 0; nxor = 0; nbuf = 0
    for n in 2:nold
        (g.kind[n] == K_SRC || !live[n]) && continue
        p = perm[n]
        fa[p] = rl(g.fa[n]); fb[p] = rl(g.fb[n]); isx[p] = g.kind[n] == K_XOR
        g.kind[n] == K_XOR ? (nxor += 1) : g.fa[n] == g.fb[n] ? (nbuf += 1) : (nand += 1)
    end
    nsrc = start[2] - 1
    level_ptr = start[2:maxlev+2]
    level_ptr[end] == nn + 1 || push!(level_ptr, nn + 1)
    xor_ptr = Int[level_ptr[l+1] - xcount[l] for l in 1:length(level_ptr)-1]
    # a literal resolved to a source through buffer nodes (or 0 when it is logic)
    function src_lit(l::Lit)::Lit
        for _ in 1:10_000
            n = lit_index(l)
            (l == LIT0 || l == LIT1) && return l
            g.kind[n] == K_SRC && return rl(l)
            (g.kind[n] == K_AND && g.fa[n] == g.fb[n]) || return typemax(Lit)
            l = g.fa[n] ⊻ (l & LIT1)
        end
        typemax(Lit)
    end

    nff = length(ffrec)
    ff_name = String[nl.cells[x[4].cell].name for x in ffrec]
    ff_s = Int32[perm[lit_index(x[4].state)] for x in ffrec]
    ff_d = Lit[rl(x[4].d) for x in ffrec]
    ff_en = Lit[rl(x[3]) for x in ffrec]
    ff_clr = Lit[rl(x[4].clr) for x in ffrec]
    ff_pre = Lit[rl(x[4].pre) for x in ffrec]
    need_settle = !isempty(las)
    ff_clr0 = zeros(Lit, nff); ff_pre0 = zeros(Lit, nff)
    async_ff = Int32[]
    for (i, x) in enumerate(ffrec)
        r = x[4]
        (r.clr == LIT0 && r.pre == LIT0) && continue
        push!(async_ff, Int32(i))
        c0 = src_lit(r.clr); p0 = src_lit(r.pre)
        if c0 == typemax(Lit) || p0 == typemax(Lit)
            need_settle = true
            c0 == typemax(Lit) && (c0 = LIT0)
            p0 == typemax(Lit) && (p0 = LIT0)
        end
        ff_clr0[i] = c0; ff_pre0[i] = p0
    end
    # override passes: a set / reset taken from the state of another flop with a set / reset needs one more pass
    hasasync = Set{Int32}(ff_s[i] for i in async_ff)
    depth = isempty(async_ff) ? 0 : 1
    for i in async_ff
        (Int32(lit_index(ff_clr0[i])) in hasasync || Int32(lit_index(ff_pre0[i])) in hasasync) && (depth = 3)
    end
    groups = FlopGroup[]
    i = 1
    while i <= nff
        j = i
        while j < nff && ffrec[j+1][1] == ffrec[i][1] && ffrec[j+1][2] == ffrec[i][2]; j += 1; end
        push!(groups, FlopGroup(ffrec[i][1], ffrec[i][2], i:j))
        i = j + 1
    end
    la_name = String[nl.cells[r.cell].name for r in las]
    la_s = Int32[perm[lit_index(r.state)] for r in las]

    for n in 1:nnets; net_lit[n] = rl(net_lit[n]); end
    # ownership: the net's literal is a plain node no other net maps to
    uses = zeros(Int32, nn)
    for n in 3:nnets; uses[lit_index(net_lit[n])] += Int32(1); end
    net_owner = falses(nnets)
    for n in 3:nnets
        l = net_lit[n]
        net_owner[n] = !lit_inv(l) && lit_index(l) > 1 && uses[lit_index(l)] == 1
    end
    inputs2 = Pair{String,Lit}[p.first => rl(p.second) for p in inputs]
    outputs = Pair{String,Lit}[name => net_lit[net] for (name, dir, net) in nl.ports if dir === :output]
    buses = Dict{String,Vector{Lit}}(); bus_dir = Dict{String,Symbol}()
    for (name, dir, net) in nl.ports
        (base, _) = _split_bit(name)
        pushfirst!(get!(() -> Lit[], buses, base), net_lit[net])      # ports come MSB first
        bus_dir[base] = dir
    end
    minst = MacroInst[MacroInst(m.name, m.master, Dict{String,Lit}(k => rl(v) for (k, v) in m.in_lits),
                                Dict{String,Int32}(k => perm[v] for (k, v) in m.out_idx), m.model) for m in macro_insts]
    cell_index = Dict{String,Int32}(c.name => Int32(i) for (i, c) in enumerate(nl.cells))
    pin_out = Dict{Tuple{Int32,String},Bool}()
    drv_cell = Int32[]; drv_pin = String[]; drv_net = Int32[]
    for (ci, c) in enumerate(nl.cells), (pin, net) in c.pins
        if isout(c, pin)
            push!(drv_cell, Int32(ci)); push!(drv_pin, pin); push!(drv_net, net)
        end
    end
    if faultable
        for (ci, c) in enumerate(nl.cells), (pin, net) in c.pins
            pin_net[(Int32(ci), pin)] = net
            pin_out[(Int32(ci), pin)] = isout(c, pin)
        end
    end
    CompiledNetlist(nl.top, nn, nsrc, fa, fb, isx, level_ptr, xor_ptr, nl.netnames, nl.netid, net_lit, net_owner,
                    inputs2, outputs, buses, bus_dir,
                    clock_names, Int32[perm[lit_index(s)] for s in clock_src],
                    ff_name, ff_s, ff_d, ff_en, ff_clr, ff_pre, ff_clr0, ff_pre0, groups, async_ff, depth,
                    la_name, la_s, Lit[rl(r.d) for r in las], Lit[rl(r.clk) for r in las],
                    Lit[rl(r.clr) for r in las], Lit[rl(r.pre) for r in las],
                    need_settle, two_phase, minst, faultable, cell_index, String[c.master for c in nl.cells],
                    Dict{Tuple{Int32,String},Lit}(k => rl(v) for (k, v) in pin_lit), pin_net, pin_out, fan,
                    drv_cell, drv_pin, drv_net, own_nets,
                    ncell, nand, nxor, nbuf, unique(warnings))
end

function _only_state(e::BX, nv::Int)::Bool
    e.op === :var && return e.k >= nv - 1
    all(a -> _only_state(a, nv), e.args)
end
function _bx_vars!(s::Set{Int}, e::BX)
    e.op === :var && push!(s, e.k)
    foreach(a -> _bx_vars!(s, a), e.args)
    s
end

# "a[3]" -> ("a", 3); "a" -> ("a", -1)
function _split_bit(name::AbstractString)::Tuple{String,Int}
    m = match(r"^(.*)\[(\d+)\]$", name)
    m === nothing ? (String(name), -1) : (String(m[1]), parse(Int, m[2]))
end

"""
    compile_gate_netlist(path, liberty; top=nothing, kwargs...) -> CompiledNetlist

Read a mapped Verilog netlist and compile it with the functions of the Liberty file(s).
"""
function compile_gate_netlist(path::AbstractString, liberty; top=nothing, leaves=String[], kwargs...)
    compile_netlist(read_gate_netlist(path; top=top, leaves=leaves), cell_functions(liberty); kwargs...)
end
