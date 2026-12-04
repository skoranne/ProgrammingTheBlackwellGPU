# Gate netlist for simulation: cells with pin -> net bindings, constants kept.
# Read through the Verilog front end (parse + elaborate), then flattened here; `bit_netlist` of the
# front end drops constant pins, which a simulator needs.

struct GCell
    name::String
    master::String
    pins::Vector{Pair{String,Int32}}        # pin bit name => net id
end

"""
Flat bit-level netlist. Net ids `1` and `2` are constant 0 and constant 1.
`netid` maps every bit name of the design (hierarchical names joined with `.`) to its net.
"""
struct GNetlist
    top::String
    ports::Vector{Tuple{String,Symbol,Int32}}   # bit name (MSB first within a bus), direction, net
    cells::Vector{GCell}
    netnames::Vector{String}
    netid::Dict{String,Int32}
    floating::Int                                # unconnected cell pins
end

Base.show(io::IO, n::GNetlist) = print(io, "GNetlist(", n.top, ": ", length(n.ports), " port bits, ",
                                       length(n.cells), " cells, ", length(n.netnames) - 2, " nets)")

const NET0 = Int32(1)
const NET1 = Int32(2)

# Bits of a structural expression, least significant first; 1 / 2 are the constants.
function _gbits!(out::Vector{Int32}, m, base::Int, e)::Bool
    if e isa VF.RNet
        b = Int32(base + m.nets[e.net].base + e.lo)
        for k in 1:e.width
            push!(out, b + Int32(k))
        end
        return true
    elseif e isa VF.RConst
        v = e.v.val
        for k in 0:e.v.width-1
            push!(out, isodd(v >> k) ? NET1 : NET0)
        end
        return true
    elseif e isa VF.ROp
        if e.op === :concat
            for i in length(e.args):-1:1
                _gbits!(out, m, base, e.args[i]) || return false
            end
            return true
        elseif e.op === :zext
            n0 = length(out)
            _gbits!(out, m, base, e.args[1]) || return false
            for _ in 1:(e.width - (length(out) - n0))
                push!(out, NET0)
            end
            return true
        end
    elseif e isa VF.RSlice
        tmp = Int32[]
        _gbits!(tmp, m, base, e.base) || return false
        append!(out, @view tmp[e.lo+1:e.lo+e.width])
        return true
    end
    false
end

mutable struct _GFlat
    d::VF.Design
    parent::Vector{Int32}
    recs::Vector{Tuple{Int,Any,String}}
    cells::Vector{Tuple{String,String}}
    pins::Vector{Tuple{Int32,String,Int32}}
    behavioural::Vector{String}
    floating::Int
    leaves::Set{String}
end

function _gwalk!(f::_GFlat, m, prefix::String)::Int
    base = length(f.parent)
    resize!(f.parent, base + m.nbits)
    @inbounds for i in base+1:base+m.nbits
        f.parent[i] = Int32(i)
    end
    push!(f.recs, (base, m, prefix))
    p = f.parent
    lb = Int32[]; rb = Int32[]
    for a in m.assigns
        empty!(lb); empty!(rb)
        if _gbits!(lb, m, base, a.lhs) && _gbits!(rb, m, base, a.rhs) && length(lb) <= length(rb)
            @inbounds for k in eachindex(lb)
                VF.uf_union!(p, lb[k], rb[k])
            end
        else
            push!(f.behavioural, string(prefix, m.name, ": assign at line ", a.loc.line))
        end
    end
    isempty(m.processes) || push!(f.behavioural, string(prefix, m.name, ": ", length(m.processes), " process(es)"))
    for inst in m.instances
        child = isempty(inst.modkey) ? nothing : f.d.modules[inst.modkey]
        path = string(prefix, inst.name)
        if child !== nothing && !VF.is_stub(child) && !(child.defname in f.leaves)
            cb = _gwalk!(f, child, string(path, "."))
            p = f.parent
            for (i, c) in enumerate(inst.conns)
                c.expr === nothing && continue
                empty!(lb)
                if !_gbits!(lb, m, base, c.expr)
                    push!(f.behavioural, string(path, ".", c.port, ": expression on a port"))
                    continue
                end
                pn = child.nets[child.ports[i].net]
                pb = Int32(cb + pn.base)
                @inbounds for k in 1:min(length(lb), pn.type.width)
                    VF.uf_union!(p, lb[k], pb + Int32(k))
                end
            end
        else
            push!(f.cells, (path, child === nothing ? inst.master : child.defname))
            ci = Int32(length(f.cells))
            for (i, c) in enumerate(inst.conns)
                if c.expr === nothing
                    f.floating += 1
                    continue
                end
                empty!(lb)
                if !_gbits!(lb, m, base, c.expr)
                    push!(f.behavioural, string(path, ".", c.port, ": expression on a pin"))
                    continue
                end
                nb = length(lb)
                pn = child === nothing ? nothing : child.nets[child.ports[i].net]
                @inbounds for k in 1:nb
                    pin = pn !== nothing ? (k <= pn.type.width ? VF.bit_name(pn, k - 1) : string(c.port, "[", k - 1, "]")) :
                          nb == 1 ? c.port : string(c.port, "[", k - 1, "]")
                    push!(f.pins, (ci, pin, lb[k]))
                end
            end
        end
    end
    base
end

"""
    gate_netlist(design; top=design.tops[1], leaves=String[]) -> GNetlist
    read_gate_netlist(path; top=nothing, leaves=String[], defines=(), incdirs=String[]) -> GNetlist

Flatten a structural (mapped) design to cells and bit nets. Modules without a body and undefined
masters are cells, as are the modules named in `leaves`. Behavioural content is an error:
synthesize first.
"""
function gate_netlist(d::VF.Design; top=nothing, leaves=String[])::GNetlist
    topname = top === nothing ? _pick_top(d) : String(top)
    m = get(d.modules, topname, nothing)
    m === nothing && error("GateSim: module '$(topname)' is not part of the design")
    f = _GFlat(d, Int32[1, 2], Tuple{Int,Any,String}[], Tuple{String,String}[], Tuple{Int32,String,Int32}[],
               String[], 0, Set{String}(leaves))
    _gwalk!(f, m, "")
    if !isempty(f.behavioural)
        error("GateSim: '$(topname)' is not a structural netlist (", length(f.behavioural), " behavioural item(s), first: ",
              f.behavioural[1], "); synthesize it first")
    end
    p = f.parent
    netof = zeros(Int32, length(p))
    netof[1] = NET0; netof[2] = NET1
    names = String["1'b0", "1'b1"]
    netid = Dict{String,Int32}()
    # names: every bit of every record; the first name met for a class names the net
    for (base, mm, prefix) in f.recs
        for n in mm.nets
            for k in 0:n.type.width-1
                g = Int32(base + n.base + k + 1)
                r = VF.uf_find(p, g)
                bn = string(prefix, VF.bit_name(n, k))
                id = netof[r]
                if id == 0
                    push!(names, bn)
                    id = Int32(length(names))
                    netof[r] = id
                end
                netid[bn] = id
            end
        end
    end
    ports = Tuple{String,Symbol,Int32}[]
    for pt in m.ports
        n = m.nets[pt.net]
        for k in n.type.width-1:-1:0
            push!(ports, (VF.bit_name(n, k), pt.dir, netof[VF.uf_find(p, Int32(2 + n.base + k + 1))]))
        end
    end
    cellpins = [Pair{String,Int32}[] for _ in f.cells]
    for (ci, pin, g) in f.pins
        push!(cellpins[ci], pin => netof[VF.uf_find(p, g)])
    end
    # an instance without any connected pin (filler, tap and decap cells of a placed netlist) has no
    # logic function whatever its master is: it is left out
    cells = GCell[GCell(f.cells[i][1], f.cells[i][2], cellpins[i]) for i in eachindex(f.cells) if !isempty(cellpins[i])]
    GNetlist(m.name, ports, cells, names, netid, f.floating)
end

# The top of a netlist file: the module that nobody instantiates and that has instances itself.
function _pick_top(d::VF.Design)::String
    cands = [t for t in d.tops if !VF.is_stub(d.modules[t])]
    isempty(cands) && error("GateSim: no module with content in the design")
    length(cands) == 1 && return cands[1]
    best = cands[1]
    for t in cands
        length(d.modules[t].instances) > length(d.modules[best].instances) && (best = t)
    end
    best
end

function read_gate_netlist(path::AbstractString; top=nothing, leaves=String[], defines=(), incdirs=String[])::GNetlist
    unit = VF.parse_verilog_file(String(path); defines=defines, incdirs=incdirs)
    d = top === nothing ? VF.elaborate(unit) : VF.elaborate(unit; top=String(top))
    gate_netlist(d; top=top, leaves=leaves)
end

"Masters used by the netlist, with instance counts."
function master_counts(nl::GNetlist)::Dict{String,Int}
    c = Dict{String,Int}()
    for x in nl.cells
        c[x.master] = get(c, x.master, 0) + 1
    end
    c
end
