# IEEE-754 binary64 + - * / in integer Julia on raw bit patterns (UInt64), for JuliaXLS sequential HLS,
# whose front end has fixed-width integers but no floating-point type.  Round to nearest even,
# subnormals, signed zeros, infinities; x86 SSE2 NaN rules (a NaN operand is returned quieted, the first
# if both; an invalid operation gives 0xFFF8000000000000).  Line for line the algorithms of
# rt-cpp/softf64.msl.inc of the NESL tree (Berkeley SoftFloat 3; restoring division), which
# tools/test_softf64.py checks against hardware doubles on 3,000,000 cases.  Call each operator as a
# statement `z = f64_add(a, b)`; the front end inlines it and the scheduler decides its clocks.  Variable
# shift amounts are written `(d & 63) % UInt8` (always 0..63 here), the form the barrel shifter accepts.

"leading_zeros(x) for a UInt64 by binary search (six compare-and-shift steps; 64 for x = 0)"
function f64_clz(x::UInt64)
    n::Int64 = 0
    if (x >> 32) == 0
        n = n + 32; x = x << 32
    end
    if (x >> 48) == 0
        n = n + 16; x = x << 16
    end
    if (x >> 56) == 0
        n = n + 8; x = x << 8
    end
    if (x >> 60) == 0
        n = n + 4; x = x << 4
    end
    if (x >> 62) == 0
        n = n + 2; x = x << 2
    end
    if (x >> 63) == 0
        n = n + 1; x = x << 1
    end
    if x == 0
        n = 64
    end
    return n
end
function f64_isnan(a::UInt64)
    return (a << 1) > 0xFFE0000000000000
end
function f64_prop(a::UInt64, b::UInt64)
    q = f64_isnan(a) ? a : b
    return q | 0x0008000000000000
end
function f64_pack(s::UInt64, e::Int64, m::UInt64)
    return (s << 63) + (UInt64(e & 0x7FF) << 52) + m
end
function f64_jam(a::UInt64, d::Int64)
    if d <= 0
        return a
    end
    if d < 63
        return (a >> ((d & 63) % UInt8)) | UInt64((a << (((64 - d) & 63) % UInt8)) != 0)
    end
    return UInt64(a != 0)
end
"value = m * 2^(e - 0x3FE - 62), leading one at bit 62 (bit 62 adds 1 to e when packed)"
function f64_round_pack(s::UInt64, e::Int64, m::UInt64)
    rb = m & 0x00000000000003FF
    if (e < 0) | (e >= 0x7FD)
        if e < 0
            m = f64_jam(m, -e)
            e = 0
            rb = m & 0x00000000000003FF
        elseif (e > 0x7FD) | (m + 0x0000000000000200 >= 0x8000000000000000)
            return f64_pack(s, Int64(0x7FF), UInt64(0))
        end
    end
    m = (m + 0x0000000000000200) >> 10
    if rb == 0x0000000000000200
        m = m & 0xFFFFFFFFFFFFFFFE
    end
    if m == 0
        e = 0
    end
    return f64_pack(s, e, m)
end
function f64_norm_round_pack(s::UInt64, e::Int64, m::UInt64)
    sh = f64_clz((m)) - 1
    e = e - sh
    if (sh >= 10) & (e >= 0) & (e < 0x7FD)
        return f64_pack(s, m == 0 ? Int64(0) : e, m << (((sh - 10) & 63) % UInt8))
    end
    return f64_round_pack(s, e, m << ((sh & 63) % UInt8))
end
function f64_addmags(a::UInt64, b::UInt64, s::UInt64)
    ea = Int64((a >> 52) & 0x7FF); eb = Int64((b >> 52) & 0x7FF)
    ma = a & 0x000FFFFFFFFFFFFF; mb = b & 0x000FFFFFFFFFFFFF
    d = ea - eb
    ez::Int64 = 0
    mz::UInt64 = 0
    if d == 0
        if ea == 0
            return a + mb                                  # both subnormal or zero: exact
        end
        if ea == 0x7FF
            return (ma | mb) != 0 ? f64_prop(a, b) : a
        end
        ez = ea
        mz = (0x0020000000000000 + ma + mb) << 9
    else
        ma = ma << 9; mb = mb << 9
        if d < 0
            if eb == 0x7FF
                return mb != 0 ? f64_prop(a, b) : f64_pack(s, Int64(0x7FF), UInt64(0))
            end
            ez = eb
            ma = ea != 0 ? ma + 0x2000000000000000 : ma << 1
            ma = f64_jam(ma, -d)
        else
            if ea == 0x7FF
                return ma != 0 ? f64_prop(a, b) : a
            end
            ez = ea
            mb = eb != 0 ? mb + 0x2000000000000000 : mb << 1
            mb = f64_jam(mb, d)
        end
        mz = 0x2000000000000000 + ma + mb
        if mz < 0x4000000000000000
            ez = ez - 1
            mz = mz << 1
        end
    end
    return f64_round_pack(s, ez, mz)
end
function f64_submags(a::UInt64, b::UInt64, s::UInt64)
    ea = Int64((a >> 52) & 0x7FF); eb = Int64((b >> 52) & 0x7FF)
    ma = a & 0x000FFFFFFFFFFFFF; mb = b & 0x000FFFFFFFFFFFFF
    d = ea - eb
    if d == 0
        if ea == 0x7FF
            return (ma | mb) != 0 ? f64_prop(a, b) : 0xFFF8000000000000
        end
        if ma == mb
            return UInt64(0)
        end
        e1 = ea != 0 ? ea - 1 : ea
        s2 = ma < mb ? s ⊻ 0x0000000000000001 : s
        md = ma < mb ? mb - ma : ma - mb
        sh = f64_clz((md)) - 11
        ez = e1 - sh
        if ez < 0
            sh = e1
            ez = 0
        end
        return f64_pack(s2, ez, md << ((sh & 63) % UInt8))
    end
    ma = ma << 10; mb = mb << 10
    ez::Int64 = 0
    mz::UInt64 = 0
    s3 = s
    if d < 0
        s3 = s ⊻ 0x0000000000000001
        if eb == 0x7FF
            return mb != 0 ? f64_prop(a, b) : f64_pack(s3, Int64(0x7FF), UInt64(0))
        end
        ma = ma + (ea != 0 ? 0x4000000000000000 : ma)
        ma = f64_jam(ma, -d)
        mb = mb | 0x4000000000000000
        ez = eb
        mz = mb - ma
    else
        if ea == 0x7FF
            return ma != 0 ? f64_prop(a, b) : a
        end
        mb = mb + (eb != 0 ? 0x4000000000000000 : mb)
        mb = f64_jam(mb, d)
        ma = ma | 0x4000000000000000
        ez = ea
        mz = ma - mb
    end
    return f64_norm_round_pack(s3, ez - 1, mz)
end
function f64_add(a::UInt64, b::UInt64)
    s = a >> 63
    return s == (b >> 63) ? f64_addmags(a, b, s) : f64_submags(a, b, s)
end
function f64_sub(a::UInt64, b::UInt64)
    s = a >> 63
    return s == (b >> 63) ? f64_submags(a, b, s) : f64_addmags(a, b, s)
end
function f64_mul(a::UInt64, b::UInt64)
    ea = Int64((a >> 52) & 0x7FF); eb = Int64((b >> 52) & 0x7FF)
    ma = a & 0x000FFFFFFFFFFFFF; mb = b & 0x000FFFFFFFFFFFFF
    s = (a ⊻ b) >> 63
    if ea == 0x7FF
        if (ma != 0) | ((eb == 0x7FF) & (mb != 0))
            return f64_prop(a, b)
        end
        return (UInt64(eb) | mb) != 0 ? f64_pack(s, Int64(0x7FF), UInt64(0)) : 0xFFF8000000000000
    end
    if eb == 0x7FF
        if mb != 0
            return f64_prop(a, b)
        end
        return (UInt64(ea) | ma) != 0 ? f64_pack(s, Int64(0x7FF), UInt64(0)) : 0xFFF8000000000000
    end
    if ((ea == 0) & (ma == 0)) | ((eb == 0) & (mb == 0))
        return s << 63
    end
    if ea == 0                                             # subnormal: leading one to bit 52
        sha = f64_clz((ma)) - 11
        ea = 1 - sha
        ma = ma << ((sha & 63) % UInt8)
    end
    if eb == 0
        shb = f64_clz((mb)) - 11
        eb = 1 - shb
        mb = mb << ((shb & 63) % UInt8)
    end
    ez = ea + eb - 0x3FF
    ma = (ma | 0x0010000000000000) << 10
    mb = (mb | 0x0010000000000000) << 11
    al = ma & 0x00000000FFFFFFFF; ah = ma >> 32       # 64 x 64 -> 128 from four 32 x 32 -> 64 products, so
    bl = mb & 0x00000000FFFFFFFF; bh = mb >> 32       # that no operation is 128 bits wide (each can be scheduled)
    ll = al * bl; lh = al * bh; hl = ah * bl; hh = ah * bh
    mid = (ll >> 32) + (lh & 0x00000000FFFFFFFF) + (hl & 0x00000000FFFFFFFF)
    hi = hh + (lh >> 32) + (hl >> 32) + (mid >> 32)
    lo = (mid << 32) | (ll & 0x00000000FFFFFFFF)
    mz = hi | UInt64(lo != 0)
    if mz < 0x4000000000000000
        ez = ez - 1
        mz = mz << 1
    end
    return f64_round_pack(s, ez, mz)
end
"special cases of a / b (NaN, infinity or zero operand): is the quotient one of them?"
function f64_div_isspecial(a::UInt64, b::UInt64)
    ea = (a >> 52) & 0x7FF; eb = (b >> 52) & 0x7FF
    return (ea == 0x7FF) | (eb == 0x7FF) | ((a << 1) == 0) | ((b << 1) == 0)
end
"the quotient in the special cases"
function f64_div_special(a::UInt64, b::UInt64)
    ea = Int64((a >> 52) & 0x7FF); eb = Int64((b >> 52) & 0x7FF)
    ma = a & 0x000FFFFFFFFFFFFF; mb = b & 0x000FFFFFFFFFFFFF
    s = (a ⊻ b) >> 63
    if ea == 0x7FF
        if ma != 0
            return f64_prop(a, b)
        end
        if eb == 0x7FF
            return mb != 0 ? f64_prop(a, b) : 0xFFF8000000000000
        end
        return f64_pack(s, Int64(0x7FF), UInt64(0))
    end
    if eb == 0x7FF
        return mb != 0 ? f64_prop(a, b) : s << 63
    end
    if (eb == 0) & (mb == 0)
        return (UInt64(ea) | ma) != 0 ? f64_pack(s, Int64(0x7FF), UInt64(0)) : 0xFFF8000000000000
    end
    return s << 63                                         # 0 / finite nonzero
end
function f64_div(a::UInt64, b::UInt64)                     # one return, at the end: it has a loop
    ea = Int64((a >> 52) & 0x7FF); eb = Int64((b >> 52) & 0x7FF)
    ma = a & 0x000FFFFFFFFFFFFF; mb = b & 0x000FFFFFFFFFFFFF
    s = (a ⊻ b) >> 63
    if (eb == 0) & (mb != 0)                               # subnormal: leading one to bit 52
        shb = f64_clz((mb)) - 11
        eb = 1 - shb
        mb = mb << ((shb & 63) % UInt8)
    end
    if (ea == 0) & (ma != 0)
        sha = f64_clz((ma)) - 11
        ea = 1 - sha
        ma = ma << ((sha & 63) % UInt8)
    end
    ez = ea - eb + 0x3FE
    ma = ma | 0x0010000000000000; mb = mb | 0x0010000000000000
    if ma < mb
        ez = ez - 1
        ma = ma << 1
    end
    q::UInt64 = 0
    r = ma                                                 # r in [mb, 2 mb): 63 quotient bits, the first 1
    k::UInt8 = 0
    while k != 63
        ge = r >= mb
        q = (q << 1) | UInt64(ge)
        r = ((ge ? r - mb : r) << 1)
        k += 1
    end
    rp = f64_round_pack(s, ez, q | UInt64(r != 0))
    sp = f64_div_special(a, b)
    z = f64_div_isspecial(a, b) ? sp : rp
    return z
end
function f64_lt(a::UInt64, b::UInt64)                      # a < b (false if either is NaN)
    nan = ((a << 1) > 0xFFE0000000000000) | ((b << 1) > 0xFFE0000000000000)
    eq = (a == b) | (((a | b) << 1) == 0)
    sa = (a >> 63) != 0; sb = (b >> 63) != 0
    lt = !eq & (sa != sb ? sa : (sa != (a < b)))
    return !nan & lt
end
f64_abs(a::UInt64) = a & 0x7FFFFFFFFFFFFFFF
f64_neg(a::UInt64) = a ⊻ 0x8000000000000000
