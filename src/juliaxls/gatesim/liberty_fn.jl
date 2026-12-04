# Cell functions from Liberty: Boolean output functions, ff / latch groups, integrated clock gates.
# A byte scanner over the file; groups that carry no function information (timing, power, tables)
# are skipped by brace matching, so a 13 MB library reads in well under a second.

# ---- Boolean expressions --------------------------------------------------------------------

"Boolean expression over pin indices. `op`: :const (k = 0/1), :var (k = pin index), :not, :and, :or, :xor."
struct BX
    op::Symbol
    k::Int
    args::Vector{BX}
end
BX(op::Symbol, k::Int) = BX(op, k, BX[])
BX(op::Symbol, args::BX...) = BX(op, 0, collect(args))

"""
A library cell reduced to what a logic simulator needs.

`kind` is `:comb`, `:ff`, `:latch`, `:icg` (integrated clock gate, `latch_posedge` / `latch_negedge`)
or `:unsupported` (statetable-only, with the reason in `note`). Expressions refer to `vars`:
the pins first, then the internal state names (`IQ`, `IQ_N`).
"""
struct CellFn
    name::String
    area::Float64
    vars::Vector{String}
    inputs::Vector{String}
    outputs::Vector{String}
    out_fn::Vector{Union{Nothing,BX}}        # per output
    kind::Symbol
    next_state::Union{Nothing,BX}            # ff: next_state; latch: data_in; icg: enable (EN | TE)
    clock::Union{Nothing,BX}                 # ff: clocked_on; latch: enable; icg: clock pin
    clear::Union{Nothing,BX}
    preset::Union{Nothing,BX}
    preset_wins::Bool                        # clear_preset_var1 == H
    icg_negedge::Bool
    tristate::Bool
    note::String
end

struct BXParser
    s::String
    vars::Dict{String,Int}
end

_isname(c::Char) = isletter(c) || isdigit(c) || c == '_' || c == '[' || c == ']' || c == '.' || c == '$'

# Liberty precedence: ! and ' bind tightest, then ^, then * & and juxtaposition, then + |.
function parse_bx(str::AbstractString, vars::Dict{String,Int})::BX
    p = BXParser(String(str), vars)
    (e, i) = _bx_or(p, firstindex(p.s))
    i = _bx_ws(p, i)
    i <= lastindex(p.s) && error("Liberty function '$(str)': unexpected '$(p.s[i])'")
    e
end
function _bx_ws(p::BXParser, i::Int)
    while i <= lastindex(p.s) && isspace(p.s[i]); i = nextind(p.s, i); end
    i
end
function _bx_or(p::BXParser, i::Int)
    (e, i) = _bx_and(p, i)
    while true
        i = _bx_ws(p, i)
        (i <= lastindex(p.s) && (p.s[i] == '+' || p.s[i] == '|')) || break
        (r, i) = _bx_and(p, nextind(p.s, i))
        e = BX(:or, e, r)
    end
    (e, i)
end
function _bx_and(p::BXParser, i::Int)
    (e, i) = _bx_xor(p, i)
    while true
        i = _bx_ws(p, i)
        i <= lastindex(p.s) || break
        c = p.s[i]
        if c == '*' || c == '&'
            (r, i) = _bx_xor(p, nextind(p.s, i))
        elseif c == '!' || c == '(' || _isname(c)          # juxtaposition
            (r, i) = _bx_xor(p, i)
        else
            break
        end
        e = BX(:and, e, r)
    end
    (e, i)
end
function _bx_xor(p::BXParser, i::Int)
    (e, i) = _bx_unary(p, i)
    while true
        i = _bx_ws(p, i)
        (i <= lastindex(p.s) && p.s[i] == '^') || break
        (r, i) = _bx_unary(p, nextind(p.s, i))
        e = BX(:xor, e, r)
    end
    (e, i)
end
function _bx_unary(p::BXParser, i::Int)
    i = _bx_ws(p, i)
    i <= lastindex(p.s) || error("Liberty function '$(p.s)': truncated")
    c = p.s[i]
    local e::BX
    if c == '!'
        (e, i) = _bx_unary(p, nextind(p.s, i))
        e = BX(:not, e)
    elseif c == '('
        (e, i) = _bx_or(p, nextind(p.s, i))
        i = _bx_ws(p, i)
        (i <= lastindex(p.s) && p.s[i] == ')') || error("Liberty function '$(p.s)': missing ')'")
        i = nextind(p.s, i)
    elseif _isname(c)
        j = i
        while j <= lastindex(p.s) && _isname(p.s[j]); j = nextind(p.s, j); end
        nm = p.s[i:prevind(p.s, j)]
        i = j
        if nm == "0" || nm == "1"
            e = BX(:const, nm == "1" ? 1 : 0)
        else
            k = get(p.vars, nm, 0)
            k == 0 && error("Liberty function '$(p.s)': unknown name '$(nm)'")
            e = BX(:var, k)
        end
    else
        error("Liberty function '$(p.s)': unexpected '$(c)'")
    end
    while i <= lastindex(p.s) && p.s[i] == '\''            # postfix negation
        e = BX(:not, e)
        i = nextind(p.s, i)
    end
    (e, i)
end

"Verilog text of an expression (for the generated cell models)."
function bx_verilog(e::BX, names::Vector{String})::String
    e.op === :const && return e.k == 1 ? "1'b1" : "1'b0"
    e.op === :var && return names[e.k]
    e.op === :not && return string("(~", bx_verilog(e.args[1], names), ")")
    sym = e.op === :and ? " & " : e.op === :or ? " | " : " ^ "
    string("(", bx_verilog(e.args[1], names), sym, bx_verilog(e.args[2], names), ")")
end

function bx_eval(e::BX, v::AbstractVector{Bool})::Bool
    e.op === :const && return e.k == 1
    e.op === :var && return v[e.k]
    e.op === :not && return !bx_eval(e.args[1], v)
    a = bx_eval(e.args[1], v); b = bx_eval(e.args[2], v)
    e.op === :and ? a & b : e.op === :or ? a | b : xor(a, b)
end

# ---- Liberty scanner ------------------------------------------------------------------------

mutable struct LibScan
    d::Vector{UInt8}
    i::Int
    path::String
end

function _ls_ws!(s::LibScan)
    d = s.d; n = length(d); i = s.i
    @inbounds while i <= n
        c = d[i]
        if c == UInt8(' ') || c == UInt8('\t') || c == UInt8('\n') || c == UInt8('\r') || c == UInt8('\\')
            i += 1
        elseif c == UInt8('/') && i < n && d[i+1] == UInt8('*')
            i += 2
            while i < n && !(d[i] == UInt8('*') && d[i+1] == UInt8('/')); i += 1; end
            i += 2
        elseif c == UInt8('/') && i < n && d[i+1] == UInt8('/')
            while i <= n && d[i] != UInt8('\n'); i += 1; end
        else
            break
        end
    end
    s.i = i
end

@inline _ls_idch(c::UInt8) = (UInt8('a') <= c <= UInt8('z')) || (UInt8('A') <= c <= UInt8('Z')) ||
                             (UInt8('0') <= c <= UInt8('9')) || c == UInt8('_') || c == UInt8('.')

# Skip the body of a group whose '{' has just been consumed.
function _ls_skip_group!(s::LibScan)
    d = s.d; n = length(d); i = s.i; depth = 1
    @inbounds while i <= n && depth > 0
        c = d[i]
        if c == UInt8('{')
            depth += 1
        elseif c == UInt8('}')
            depth -= 1
        elseif c == UInt8('"')
            i += 1
            while i <= n && d[i] != UInt8('"'); i += 1; end
        elseif c == UInt8('/') && i < n && d[i+1] == UInt8('*')
            i += 2
            while i < n && !(d[i] == UInt8('*') && d[i+1] == UInt8('/')); i += 1; end
            i += 1
        end
        i += 1
    end
    s.i = i
end

_ls_unquote(x::AbstractString) = (y = strip(x); (length(y) >= 2 && y[1] == '"' && y[end] == '"') ? String(strip(y[2:end-1])) : String(y))

# Next statement: (:attr, name, value) | (:group, name, args) with '{' consumed | (:close, "", "") | (:eof, "", "")
function _ls_next!(s::LibScan)::Tuple{Symbol,String,String}
    _ls_ws!(s)
    d = s.d; n = length(d)
    s.i > n && return (:eof, "", "")
    @inbounds c = d[s.i]
    if c == UInt8('}')
        s.i += 1
        return (:close, "", "")
    elseif c == UInt8(';')
        s.i += 1
        return _ls_next!(s)
    end
    i0 = s.i
    @inbounds while s.i <= n && _ls_idch(d[s.i]); s.i += 1; end
    s.i == i0 && error("$(s.path): unexpected character '$(Char(c))' at byte $(s.i)")
    name = String(d[i0:s.i-1])
    _ls_ws!(s)
    s.i > n && return (:eof, "", "")
    @inbounds c = d[s.i]
    if c == UInt8(':')
        s.i += 1
        j = s.i
        @inbounds while s.i <= n && d[s.i] != UInt8(';') && d[s.i] != UInt8('\n')
            if d[s.i] == UInt8('"')
                s.i += 1
                while s.i <= n && d[s.i] != UInt8('"'); s.i += 1; end
            end
            s.i += 1
        end
        val = _ls_unquote(String(d[j:min(s.i - 1, n)]))
        s.i += 1
        return (:attr, name, val)
    elseif c == UInt8('(')
        s.i += 1
        j = s.i
        @inbounds while s.i <= n && d[s.i] != UInt8(')')
            if d[s.i] == UInt8('"')
                s.i += 1
                while s.i <= n && d[s.i] != UInt8('"'); s.i += 1; end
            end
            s.i += 1
        end
        args = String(d[j:s.i-1])
        s.i += 1
        _ls_ws!(s)
        if s.i <= n && d[s.i] == UInt8('{')
            s.i += 1
            return (:group, name, args)
        end
        return (:attr, name, args)
    end
    error("$(s.path): cannot parse statement '$(name)' at byte $(s.i)")
end

mutable struct _PinRec
    name::String
    dir::Symbol
    func::String
    tri::Bool
    cg::Symbol            # :none :clock :enable :test :out
end

function _ls_cell!(s::LibScan, cname::String)::CellFn
    pins = _PinRec[]
    area = 0.0
    seq = :none; seqnames = String[]; seqattrs = Dict{String,String}()
    icg = ""; statetable = false
    while true
        (k, name, val) = _ls_next!(s)
        k === :close && break
        k === :eof && error("$(s.path): end of file inside cell $(cname)")
        if k === :attr
            name == "area" && (area = something(tryparse(Float64, val), 0.0))
            name == "clock_gating_integrated_cell" && (icg = val)
        elseif name == "pin"
            pr = _PinRec(_ls_unquote(val), :input, "", false, :none)
            while true
                (k2, n2, v2) = _ls_next!(s)
                k2 === :close && break
                k2 === :eof && error("$(s.path): end of file inside pin")
                if k2 === :group
                    _ls_skip_group!(s)
                elseif n2 == "direction"
                    pr.dir = Symbol(lowercase(v2))
                elseif n2 == "function"
                    pr.func = v2
                elseif n2 == "three_state"
                    pr.tri = true
                elseif n2 == "clock_gate_clock_pin" && v2 == "true"
                    pr.cg = :clock
                elseif n2 == "clock_gate_enable_pin" && v2 == "true"
                    pr.cg = :enable
                elseif n2 == "clock_gate_test_pin" && v2 == "true"
                    pr.cg = :test
                elseif n2 == "clock_gate_out_pin" && v2 == "true"
                    pr.cg = :out
                end
            end
            push!(pins, pr)
        elseif name == "ff" || name == "latch"
            seq = Symbol(name)
            seqnames = String[_ls_unquote(x) for x in split(val, ',')]
            while true
                (k2, n2, v2) = _ls_next!(s)
                k2 === :close && break
                k2 === :eof && error("$(s.path): end of file inside $(name)")
                k2 === :group ? _ls_skip_group!(s) : (seqattrs[n2] = v2)
            end
        elseif name == "statetable"
            statetable = true
            _ls_skip_group!(s)
        else
            _ls_skip_group!(s)
        end
    end
    inputs = String[p.name for p in pins if p.dir === :input]
    outputs = String[p.name for p in pins if p.dir === :output || p.dir === :inout]
    vars = String[p.name for p in pins]
    append!(vars, seqnames)
    vidx = Dict{String,Int}(v => i for (i, v) in enumerate(vars))
    note = ""
    px(str) = isempty(str) ? nothing : parse_bx(str, vidx)
    attr(k) = px(get(seqattrs, k, ""))
    tri = any(p -> p.tri, pins)
    try
        if !isempty(icg)
            ck = findfirst(p -> p.cg === :clock, pins)
            ens = [BX(:var, vidx[p.name]) for p in pins if p.cg === :enable || p.cg === :test]
            (ck === nothing || isempty(ens)) && error("clock gate without clock / enable pin attributes")
            startswith(icg, "latch_") || error("clock gating style '$(icg)'")
            en = foldl((a, b) -> BX(:or, a, b), ens)
            return CellFn(cname, area, vars, inputs, outputs, Union{Nothing,BX}[nothing for _ in outputs], :icg,
                          en, BX(:var, vidx[pins[ck].name]), nothing, nothing, false, occursin("negedge", icg), tri, "")
        end
        ofn = Union{Nothing,BX}[px(p.func) for p in pins if p.dir === :output || p.dir === :inout]
        if seq === :ff
            return CellFn(cname, area, vars, inputs, outputs, ofn, :ff, attr("next_state"), attr("clocked_on"),
                          attr("clear"), attr("preset"), get(seqattrs, "clear_preset_var1", "L") == "H", false, tri, "")
        elseif seq === :latch
            return CellFn(cname, area, vars, inputs, outputs, ofn, :latch, attr("data_in"), attr("enable"),
                          attr("clear"), attr("preset"), get(seqattrs, "clear_preset_var1", "L") == "H", false, tri, "")
        elseif statetable
            note = "statetable without ff / latch group"
        else
            return CellFn(cname, area, vars, inputs, outputs, ofn, :comb, nothing, nothing, nothing, nothing,
                          false, false, tri, "")
        end
    catch err
        note = sprint(showerror, err)
    end
    CellFn(cname, area, vars, inputs, outputs, Union{Nothing,BX}[nothing for _ in outputs], :unsupported,
           nothing, nothing, nothing, nothing, false, false, tri, note)
end

"""
    read_cell_functions(paths) -> Dict{String,CellFn}

Read the logic view of every cell in the Liberty file(s): pin directions, output functions, `ff` and
`latch` groups, integrated clock gates. Timing and power groups are skipped.
"""
function read_cell_functions(paths)::Dict{String,CellFn}
    cells = Dict{String,CellFn}()
    for path in (paths isa AbstractString ? (paths,) : paths)
        s = LibScan(read(path), 1, String(path))
        depth = 0
        while true
            (k, name, val) = _ls_next!(s)
            k === :eof && break
            if k === :close
                depth -= 1
            elseif k === :group
                if depth == 1 && name == "cell"
                    c = _ls_cell!(s, _ls_unquote(val))
                    cells[c.name] = c
                elseif depth == 0 && name == "library"
                    depth = 1
                else
                    _ls_skip_group!(s)
                end
            end
        end
    end
    cells
end

const _CELLFN_CACHE = Dict{Vector{String},Dict{String,CellFn}}()
function cell_functions(paths)::Dict{String,CellFn}
    key = String[abspath(p) for p in (paths isa AbstractString ? (paths,) : paths)]
    get!(() -> read_cell_functions(key), _CELLFN_CACHE, key)
end

# ---- Verilog cell models (for cross-checks against an event-driven simulator) ------------------

"""
    write_cell_models(path, lib, masters; timed=false)

Write a functional Verilog model (no power pins) for each master in `masters`, derived from the Liberty
functions. Used to simulate a mapped netlist in `iverilog`. `timed=true` adds one delay parameter per
output (`D0`, `D1`, ...: inertial on combinational outputs, clock-to-output on flip-flops).
"""
function write_cell_models(path::AbstractString, lib::Dict{String,CellFn}, masters; timed::Bool=false)
    dly(k) = timed ? "#D$(k) " : ""
    open(path, "w") do io
        println(io, "// Functional cell models generated from Liberty by JuliaXLS.GateSim")
        for mname in sort!(collect(String, masters))
            c = get(lib, mname, nothing)
            c === nothing && continue
            pins = vcat(c.inputs, c.outputs)
            println(io, "module ", mname, "(", join(pins, ", "), ");")
            for p in c.inputs; println(io, "  input ", p, ";"); end
            for p in c.outputs; println(io, "  output ", p, ";"); end
            if timed
                for k in 0:max(length(c.outputs), 1)-1; println(io, "  parameter D", k, " = 0;"); end
            end
            vn = c.vars
            if c.kind === :ff || c.kind === :latch
                iq = vn[length(vn)-1]; iqn = vn[length(vn)]
                println(io, "  reg ", iq, ";")
                println(io, "  wire ", iqn, " = ~", iq, ";")
                clr = c.clear === nothing ? "1'b0" : bx_verilog(c.clear, vn)
                pre = c.preset === nothing ? "1'b0" : bx_verilog(c.preset, vn)
                both = c.preset_wins ? "1'b1" : "1'b0"
                println(io, "  wire clr__ = ", clr, ";")
                println(io, "  wire pre__ = ", pre, ";")
                if c.kind === :ff
                    println(io, "  wire ck__ = ", bx_verilog(c.clock, vn), ";")
                    println(io, "  wire d__ = ", bx_verilog(c.next_state, vn), ";")
                    println(io, "  always @(posedge ck__ or posedge clr__ or posedge pre__)")
                    println(io, "    if (clr__ & pre__) ", iq, " <= ", both, "; else if (clr__) ", iq,
                            " <= 1'b0; else if (pre__) ", iq, " <= 1'b1; else ", iq, " <= ", dly(0), "d__;")
                    # a set / reset released while the other is still active
                    println(io, "  always @(negedge clr__) if (pre__) ", iq, " <= 1'b1;")
                    println(io, "  always @(negedge pre__) if (clr__) ", iq, " <= 1'b0;")
                else
                    println(io, "  wire en__ = ", bx_verilog(c.clock, vn), ";")
                    println(io, "  wire d__ = ", bx_verilog(c.next_state, vn), ";")
                    println(io, "  always @*")
                    println(io, "    if (clr__ & pre__) ", iq, " = ", both, "; else if (clr__) ", iq,
                            " = 1'b0; else if (pre__) ", iq, " = 1'b1; else if (en__) ", iq, " = d__;")
                end
                for (o, f) in zip(c.outputs, c.out_fn)
                    f === nothing || println(io, "  assign ", o, " = ", bx_verilog(f, vn), ";")
                end
            elseif c.kind === :icg
                ck = bx_verilog(c.clock, vn)
                println(io, "  reg q__;")
                if c.icg_negedge
                    println(io, "  always @* if (", ck, ") q__ = ", bx_verilog(c.next_state, vn), ";")
                    println(io, "  assign ", c.outputs[1], " = ", ck, " | ~q__;")
                else
                    println(io, "  always @* if (~", ck, ") q__ = ", bx_verilog(c.next_state, vn), ";")
                    println(io, "  assign ", c.outputs[1], " = ", ck, " & q__;")
                end
            else
                for (k, (o, f)) in enumerate(zip(c.outputs, c.out_fn))
                    f === nothing || println(io, "  assign ", dly(k - 1), o, " = ", bx_verilog(f, vn), ";")
                end
            end
            println(io, "endmodule")
        end
    end
    path
end
