# Certified Arb enclosures for every row of python_values.csv, the comparison of the
# library's float and mp values with them, and the certified bound checks.
#
# Usage (from crosscheck/julia):
#     julia --project=. certify.jl [python_values.csv] [outdir]
#
# Outputs (in outdir, default ".") — all decisions are made in ball arithmetic:
#   arb_results.csv   one row per input row: enclosure, precision, certified relative
#                     error bounds of the float and mp values, pass flags
#   bounds_checks.csv one row per (n, m, s) point: D > 0, D' < 0, Corollary D,
#                     corrected Bound 1, quadrature self-check of Gamma(n, s)
#   past_checks.csv   past-measure points: D_past > 0, corrected Bound 2, self-check
#   special_checks.csv closed-form identities (H_tot(2,1) = 1 - gamma_E, ...)
#   run_info.txt      versions and timings

using Arblib
using Dates
include(joinpath(@__DIR__, "src", "KrecordArb.jl"))
using .KrecordArb

const INFILE = length(ARGS) >= 1 ? ARGS[1] : joinpath(@__DIR__, "python_values.csv")
const OUTDIR = length(ARGS) >= 2 ? ARGS[2] : @__DIR__
const PRECS = (256, 512, 1024, 2048)
const RELRAD_TARGET = 1e-50          # escalate precision until the relative radius is below this
const FLOAT_TOL = "1e-10"            # documented accuracy target of the float backend (docs/numerics.md)
mp_tol(dps) = "1e-$(dps - 5)"        # mp backend: at least dps - 5 correct significant digits

# ---------------------------------------------------------------- small helpers
function read_rows(path)
    lines = filter(!isempty, readlines(path))
    hdr = split(lines[1], ',')
    rows = Dict{String,String}[]
    for l in lines[2:end]
        f = split(l, ',')
        length(f) == length(hdr) || error("bad CSV line: $l")
        push!(rows, Dict(String(h) => String(v) for (h, v) in zip(hdr, f)))
    end
    return rows
end

pf(x::AbstractString) = parse(Float64, x)
astr(x::Arb) = replace(string(x), "\n" => " ")
const TARGET_BITS = ceil(Int, -log2(RELRAD_TARGET))

"""
True when x is finite, excludes 0 and has relative radius below RELRAD_TARGET.
Uses ball arithmetic only: x - x is the ball [0 +/- 2r] (r the radius of x), so
|x - x| < 2 tol |x| holds certainly only if 2r < 2 tol min|x|.
"""
function relrad_ok(x::Arb)
    isfinite(x) || return false
    (x > zero(x) || x < zero(x)) || return false
    return abs(x - x) < abs(x) * Arb(2 * RELRAD_TARGET; prec = precision(x))
end

"""Certified ball for |v - X|/|X|."""
relerr_ball(v::Arb, X::Arb) = abs(v - X) / abs(X)

function compare_float(X::Arb, fs::AbstractString, prec)
    isempty(fs) && return ("", "", "")
    f = pf(fs)
    if isinf(f)
        big = Arb(floatmax(Float64); prec = prec)
        ok = f > 0 ? (X > big) : (X < -big)
        return ("overflow", string(ok), "float value is $(fs); ball beyond the double range: $(ok)")
    end
    isnan(f) && return ("nan", "false", "float value is nan")
    E = relerr_ball(Arb(f; prec = prec), X)
    ok = E < Arb(FLOAT_TOL; prec = prec)
    return (astr(E), string(ok), "")
end

function compare_mp(X::Arb, ms::AbstractString, dps::AbstractString, prec)
    isempty(ms) && return ("", "", "", "")
    v = Arb(ms; prec = prec)
    E = relerr_ball(v, X)
    ok = E < Arb(mp_tol(parse(Int, dps)); prec = prec)
    literal = overlaps_ball(v, X)
    return (astr(E), string(ok), string(literal), "")
end

# ---------------------------------------------------------------- enclosures with precision escalation
const RES_CACHE = Dict{Tuple{Float64,Float64,String},Any}()
const PAST_CACHE = Dict{Tuple{Float64,Float64,Float64},Any}()

function residual_certified(n::Float64, m::Float64, skey::AbstractString, s_of_prec)
    key = (n, m, String(skey))
    haskey(RES_CACHE, key) && return RES_CACHE[key]
    t0 = time()
    R = nothing
    used = 0
    for prec in PRECS
        used = prec
        R = residual_point(n, m, s_of_prec(prec); prec = prec)
        all(relrad_ok, (R.D, R.Dp, R.lhr, R.corD)) && break
    end
    out = (R = R, prec = used, secs = time() - t0)
    RES_CACHE[key] = out
    return out
end

function past_certified(n::Float64, m::Float64, s::Float64)
    key = (n, m, s)
    haskey(PAST_CACHE, key) && return PAST_CACHE[key]
    t0 = time()
    P = nothing
    used = 0
    for prec in PRECS
        used = prec
        P = past_point(n, m, Arb(s; prec = prec); prec = prec)
        all(relrad_ok, (P.Dpast, P.lrhr)) && break
    end
    out = (P = P, prec = used, secs = time() - t0)
    PAST_CACHE[key] = out
    return out
end

function escalate(f)
    t0 = time()
    X = nothing
    used = 0
    for prec in PRECS
        used = prec
        X = f(prec)
        relrad_ok(X) && break
    end
    return X, used, time() - t0
end

"""The FLINT library's version string (run-time symbol lookup; \"unavailable\" on failure)."""
function flint_version_string()
    for getlib in (() -> Arblib.libflint, () -> Arblib.FLINT_jll.libflint)
        try
            h = Base.Libc.Libdl.dlopen(getlib())
            p = Base.Libc.Libdl.dlsym(h, :flint_version)
            return unsafe_string(Ptr{UInt8}(p))
        catch
        end
    end
    return "unavailable"
end

# ---------------------------------------------------------------- main
function main()
    rows = read_rows(INFILE)
    tstart = time()
    out = IOBuffer()
    println(out, "id,quantity,group,n,m,k,l,s,t_kind,regime,prec_bits,arb_ball,float_value,float_relerr_ball,float_ok,mp_relerr_ball,mp_ok,mp_ball_overlap,note,seconds")
    bounds = Dict{Tuple{Float64,Float64,String},String}()
    pasts = Dict{Tuple{Float64,Float64,Float64},String}()
    for r in rows
        q = r["quantity"]
        X = nothing
        prec = 0
        secs = 0.0
        note = ""
        if q in ("D", "Dprime", "log_hazard_ratio", "corollary_D_bound")
            n, m, s = pf(r["n"]), pf(r["m"]), pf(r["s"])
            c = residual_certified(n, m, r["s"], p -> Arb(s; prec = p))
            R = c.R
            prec, secs = c.prec, c.secs
            X = q == "D" ? R.D : q == "Dprime" ? R.Dp : q == "log_hazard_ratio" ? R.lhr : R.corD
            key = (n, m, r["s"])
            if !haskey(bounds, key)
                Dpos = R.D > zero(R.D)
                Dpneg = R.Dp < zero(R.Dp)
                corD = R.D < R.corD
                if n < m
                    b1 = "D <= ln(h_n/h_m) (n < m)"
                    b1rhs = R.lhr > zero(R.lhr)
                    b1holds = R.D < R.lhr
                    sharper = string(R.corD < R.lhr)
                else
                    b1 = "D >= ln(h_n/h_m) (n > m; right side <= 0)"
                    b1rhs = R.lhr < zero(R.lhr)
                    b1holds = R.D > R.lhr
                    sharper = "n/a"
                end
                selfchk = overlaps_ball(R.Gn, R.Gn_int)
                bounds[key] = join([r["group"], r["n"], r["m"], r["s"], prec, Dpos, Dpneg, corD,
                                    "\"" * b1 * "\"", b1rhs, b1holds, sharper, selfchk,
                                    astr(R.corD - R.D), astr(R.lhr - R.D), astr(R.J),
                                    astr(R.Gn_int / R.Gn),
                                    round(secs; digits = 3)], ",")
            end
        elseif q in ("D_past", "log_rev_hazard_ratio")
            n, m, s = pf(r["n"]), pf(r["m"]), pf(r["s"])
            c = past_certified(n, m, s)
            P = c.P
            prec, secs = c.prec, c.secs
            X = q == "D_past" ? P.Dpast : P.lrhr
            key = (n, m, s)
            if !haskey(pasts, key)
                pos = P.Dpast > zero(P.Dpast)
                if n > m
                    b2 = "Dpast <= ln(rho_n/rho_m) (n > m)"
                    rhs = P.lrhr > zero(P.lrhr)
                    holds = P.Dpast < P.lrhr
                else
                    b2 = "Dpast >= ln(rho_n/rho_m) (n < m; right side <= 0)"
                    rhs = P.lrhr < zero(P.lrhr)
                    holds = P.Dpast > P.lrhr
                end
                pasts[key] = join([r["n"], r["m"], r["s"], prec, pos, "\"" * b2 * "\"", rhs, holds,
                                   overlaps_ball(P.gn, P.gn_int), astr(P.lrhr - P.Dpast),
                                   round(secs; digits = 3)], ",")
            end
        elseif q == "D_kvl"
            n, k, l, s = pf(r["n"]), pf(r["k"]), pf(r["l"]), pf(r["s"])
            X, prec, secs = escalate(p -> kvl_ball(n, k, l, Arb(s; prec = p); prec = p))
        elseif q in ("H_tot", "D_at_zero")
            n, m = pf(r["n"]), pf(r["m"])
            X, prec, secs = escalate(p -> htot_ball(n, m; prec = p))
        elseif q in ("residual_kl", "residual_kl_derivative")
            # Exponential(rate) parent: s = -k ln Fbar(t) = k rate t, hazard = rate
            n, m, k = pf(r["n"]), pf(r["m"]), pf(r["k"])
            rate = pf(split(r["parent"], ':')[2])
            tk = r["t_kind"]
            tball = p -> tk == "decimal" ? Arb(r["t"]; prec = p) : Arb(pf(r["t"]); prec = p)
            sfun = p -> Arb(k; prec = p) * Arb(rate; prec = p) * tball(p)
            c = residual_certified(n, m, "exp" * r["parent"] * "_t" * r["t"] * "_" * tk, sfun)
            prec, secs = c.prec, c.secs
            X = q == "residual_kl" ? c.R.D : c.R.Dp * Arb(k; prec = prec) * Arb(rate; prec = prec)
            note = "s = k rate t with t the " * (tk == "decimal" ? "exact decimal " : "binary double ") * r["t"]
        elseif q == "bound3_threshold"
            n = pf(r["n"])
            X, prec, secs = escalate(p -> bound3_threshold_ball(n; prec = p))
        else
            error("unknown quantity $q")
        end
        fe, fok, fnote = compare_float(X, r["float_value"], prec)
        me, mok, mlit, _ = compare_mp(X, r["mp_value"], r["mp_dps"], prec)
        note = strip(join(filter(!isempty, [note, fnote]), "; "))
        println(out, join([r["id"], q, r["group"], r["n"], r["m"], r["k"], r["l"], r["s"], r["t_kind"],
                           r["regime"], prec, astr(X), r["float_value"], fe, fok, me, mok, mlit,
                           "\"" * note * "\"", round(secs; digits = 3)], ","))
        println(stdout, "row ", r["id"], " ", q, " (", r["n"], ", ", r["m"], ", ", r["s"], ") prec ", prec,
                " float_ok=", fok, " mp_ok=", mok)
        flush(stdout)
    end
    write(joinpath(OUTDIR, "arb_results.csv"), String(take!(out)))

    open(joinpath(OUTDIR, "bounds_checks.csv"), "w") do io
        println(io, "group,n,m,s,prec_bits,D_positive,Dprime_negative,corollary_D_holds,bound1_statement,bound1_rhs_sign_ok,bound1_holds,corollary_D_sharper_than_bound1,gamma_quadrature_overlaps_arb,corD_minus_D,lhr_minus_D,J_n,gamma_quadrature_over_arb,seconds")
        for v in values(bounds)
            println(io, v)
        end
    end
    open(joinpath(OUTDIR, "past_checks.csv"), "w") do io
        println(io, "n,m,s,prec_bits,Dpast_positive,bound2_statement,bound2_rhs_sign_ok,bound2_holds,lower_gamma_quadrature_overlaps_arb,lrhr_minus_Dpast,seconds")
        for v in values(pasts)
            println(io, v)
        end
    end

    # closed-form identities
    prec = 512
    g = euler_ball(prec = prec)
    H21 = htot_ball(2.0, 1.0; prec = prec)
    H31 = htot_ball(3.0, 1.0; prec = prec)
    v31 = 3 - 2 * g - log(Arb(2; prec = prec))
    k25 = log(Arb(2; prec = prec) / 5) + Arb(5; prec = prec) / 2 - 1     # n = 1 k-vs-l: ln(k/l) + l/k - 1
    s21 = Arb(2; prec = prec) * Arb(1.5; prec = prec) * Arb("0.7"; prec = prec)
    open(joinpath(OUTDIR, "special_checks.csv"), "w") do io
        println(io, "check,ball_a,ball_b,balls_overlap,difference_ball")
        println(io, join(["\"H_tot(2,1) = 1 - Euler gamma\"", astr(H21), astr(1 - g), overlaps_ball(H21, 1 - g), astr(H21 - (1 - g))], ","))
        println(io, join(["\"H_tot(3,1) = 3 - 2 Euler gamma - ln 2\"", astr(H31), astr(v31), overlaps_ball(H31, v31), astr(H31 - v31)], ","))
        Kv = kvl_ball(1.0, 2.0, 5.0, Arb(1.0; prec = prec); prec = prec)
        println(io, join(["\"D_kvl(n=1 k=2 l=5) = ln(2/5) + 5/2 - 1 at s = 1\"", astr(Kv), astr(k25), overlaps_ball(Kv, k25), astr(Kv - k25)], ","))
        println(io, join(["\"s = 2 * 1.5 * 0.7 (exact decimal) = 2.1\"", astr(s21), astr(Arb(21; prec = prec) / 10), overlaps_ball(s21, Arb(21; prec = prec) / 10), astr(s21 - Arb(21; prec = prec) / 10)], ","))
    end

    flintv = flint_version_string()
    open(joinpath(OUTDIR, "run_info.txt"), "w") do io
        println(io, "date_utc: ", Dates.format(now(UTC), "yyyy-mm-ddTHH:MM:SS"))
        println(io, "julia_version: ", VERSION)
        println(io, "arblib_version: ", pkgversion(Arblib))
        println(io, "flint_library_version: ", flintv)
        println(io, "machine: ", Sys.MACHINE, ", ", Sys.CPU_NAME, ", threads ", Threads.nthreads())
        println(io, "input: ", basename(INFILE), " (", length(rows), " rows)")
        println(io, "precisions_tried_bits: ", join(PRECS, " "))
        println(io, "relative_radius_target: ", RELRAD_TARGET)
        println(io, "float_tolerance_relative: ", FLOAT_TOL)
        println(io, "mp_tolerance_relative: 10^(5 - dps)")
        println(io, "wall_seconds: ", round(time() - tstart; digits = 1))
    end
    println("done in ", round(time() - tstart; digits = 1), " s")
end

main()
