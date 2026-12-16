"""
    KrecordArb

Certified ball enclosures (Arb, via Arblib.jl) of the gamma-scale quantities of
docs/theory.md, computed from their definitions:

* Gamma(a, s) and gamma(a, s): Arb's incomplete gamma functions.
* J_n(s) = int_s^inf u^(n-1) e^(-u) ln u du: rigorous integration (`Arblib.integrate`)
  after the substitution u = s e^x, which makes the integrand entire in x, with a
  rigorous bound on the truncated tail (log-concavity, see `upper_moments`).
* L_n(s) = int_0^s u^(n-1) e^(-u) ln u du: the same with u = s e^(-x).
* D, D', the corrected bounds, the past measure, the k-versus-l measure, H_tot.

Every function takes the working precision `prec` (bits). The returned balls are
guaranteed to contain the exact values for the inputs given as balls.
"""
module KrecordArb

using Arblib

export upper_gamma, lower_gamma, upper_moments, lower_moments, residual_point, past_point,
       kvl_ball, htot_ball, euler_ball, bound3_threshold_ball, zero_to, overlaps_ball

"""Upper incomplete gamma Gamma(a, s), unregularised."""
function upper_gamma(a::Arb, s::Arb; prec::Integer)
    res = Arb(prec = prec)
    Arblib.hypgeom_gamma_upper!(res, a, s, 0; prec = prec)
    return res
end

"""Lower incomplete gamma gamma(a, s), unregularised."""
function lower_gamma(a::Arb, s::Arb; prec::Integer)
    res = Arb(prec = prec)
    Arblib.hypgeom_gamma_lower!(res, a, s, 0; prec = prec)
    return res
end

"""A ball containing the interval [0, t] (t a non-negative ball)."""
function zero_to(t::Arb)
    h = t / 2
    r = copy(h)
    Arblib.add_error!(r, h)
    return r
end

"""True when the two balls intersect (neither lies certainly below the other)."""
overlaps_ball(x::Arb, y::Arb) = !(x < y) && !(y < x)

"""
Choose the truncation point X >= xs of a log-concave integrand with float log-density
`lw` (peak at xs) so that lw(X) - lw(xs) < -(prec + 30) ln 2 and `slope_ok(X)` holds.
The choice need not be rigorous: the tail beyond X is bounded rigorously by the caller.
"""
function cutoff(lw, xs::Float64, slope_ok; prec::Integer)
    L = lw(xs)
    target = -(prec + 30) * log(2.0)
    delta = 1e-14 * max(1.0, abs(xs))
    for _ in 1:4000
        X = xs + delta
        v = lw(X) - L
        if (isnan(v) || v < target) && slope_ok(X)
            return X, L
        end
        delta *= 2
    end
    error("cutoff search failed")
end

function _integrate(f, X::Arb; prec::Integer)
    a = Acb(0; prec = prec)
    b = Acb(X; prec = prec)
    J = Arblib.integrate(f, a, b; prec = prec, rtol = 2.0^(-prec),
                         atol = 2.0^(-min(2 * prec, 1000)), warn_on_no_convergence = false)
    return real(J)
end

"""
    upper_moments(n, s; prec) -> (I0, I1, L, X)

I_j = int_0^inf x^j w(x) dx (j = 0, 1), w(x) = exp(n x - s (e^x - 1) - L), so that
Gamma(n, s) = s^n e^(-s) e^L I0 and E[ln U | U > s] - ln s = I1/I0 for U ~ Gamma(n, 1)
(substitution u = s e^x). The integrand is entire in x; it is integrated on [0, X] with
`Arblib.integrate`. log w is concave (second derivative -s e^x < 0), so for x >= X,
log w(x) <= log w(X) - beta (x - X) with beta = s e^X - n > 0, and the tails are
in [0, w(X)/beta] and [0, w(X) (X/beta + 1/beta^2)].
"""
function upper_moments(n::Float64, s::Arb; prec::Integer)
    sf = Float64(s)
    lw = x -> n * x - sf * expm1(x)
    xs = n > sf ? log(n / sf) : 0.0
    X, L = cutoff(lw, xs, x -> sf * exp(x) - n >= 1.0; prec = prec)
    nA = Arb(n; prec = prec)
    LA = Arb(L; prec = prec)
    XA = Arb(X; prec = prec)
    beta = s * exp(XA) - nA
    beta > zero(beta) || error("upper tail bound: beta not certainly positive")
    wX = exp(nA * XA - s * (exp(XA) - 1) - LA)
    t0 = wX / beta
    t1 = wX * (XA / beta + 1 / (beta * beta))
    nC = Acb(nA; prec = prec)
    sC = Acb(s; prec = prec)
    LC = Acb(LA; prec = prec)
    f0 = x -> exp(nC * x - sC * (exp(x) - 1) - LC)
    f1 = x -> x * exp(nC * x - sC * (exp(x) - 1) - LC)
    I0 = _integrate(f0, XA; prec = prec) + zero_to(t0)
    I1 = _integrate(f1, XA; prec = prec) + zero_to(t1)
    return I0, I1, L, X
end

"""
    lower_moments(n, s; prec) -> (K0, K1, L, X)

K_j = int_0^inf x^j exp(q(x) - L) dx with q(x) = -n x - s (e^(-x) - 1), so that
gamma(n, s) = s^n e^(-s) e^L K0 and E[ln U | U < s] = ln s - K1/K0 (substitution
u = s e^(-x)). q is concave (q'' = -s e^(-x) < 0); for x >= X the tails are bounded with
beta = n - s e^(-X) > 0 as in `upper_moments`.
"""
function lower_moments(n::Float64, s::Arb; prec::Integer)
    sf = Float64(s)
    lq = x -> -n * x - sf * expm1(-x)
    xs = sf > n ? log(sf / n) : 0.0
    X, L = cutoff(lq, xs, x -> n - sf * exp(-x) >= 0.5 * n; prec = prec)
    nA = Arb(n; prec = prec)
    LA = Arb(L; prec = prec)
    XA = Arb(X; prec = prec)
    beta = nA - s * exp(-XA)
    beta > zero(beta) || error("lower tail bound: beta not certainly positive")
    wX = exp(-nA * XA - s * (exp(-XA) - 1) - LA)
    t0 = wX / beta
    t1 = wX * (XA / beta + 1 / (beta * beta))
    nC = Acb(nA; prec = prec)
    sC = Acb(s; prec = prec)
    LC = Acb(LA; prec = prec)
    f0 = x -> exp(-nC * x - sC * (exp(-x) - 1) - LC)
    f1 = x -> x * exp(-nC * x - sC * (exp(-x) - 1) - LC)
    K0 = _integrate(f0, XA; prec = prec) + zero_to(t0)
    K1 = _integrate(f1, XA; prec = prec) + zero_to(t1)
    return K0, K1, L, X
end

"""
    residual_point(n, m, s; prec)

Enclosures at one gamma-scale point s > 0 (docs/theory.md sections 2 and 4-6):

* D  = ln Gamma(m, s) - ln Gamma(n, s) + (n - m) J_n(s)/Gamma(n, s)
* Dp = h_n - h_m + (n - m) h_n (mu - ln s),  h_a = s^(a-1) e^(-s)/Gamma(a, s),  mu = J_n/Gamma(n, s)
* lhr  = ln(h_n/h_m) = (n - m) ln s + ln Gamma(m, s) - ln Gamma(n, s)   (corrected Bound 1)
* corD = r - 1 - ln r,  r = h_m/h_n                                     (Corollary D)
* Gn_int: Gamma(n, s) recomputed from the quadrature (self-check against Arb's Gamma)
"""
function residual_point(n::Float64, m::Float64, s::Arb; prec::Integer)
    nA = Arb(n; prec = prec)
    mA = Arb(m; prec = prec)
    d = nA - mA
    Gn = upper_gamma(nA, s; prec = prec)
    Gm = upper_gamma(mA, s; prec = prec)
    I0, I1, L, X = upper_moments(n, s; prec = prec)
    M = I1 / I0
    lns = log(s)
    lGn = log(Gn)
    lGm = log(Gm)
    D = lGm - lGn + d * (lns + M)
    hn = exp((nA - 1) * lns - s - lGn)
    hm = exp((mA - 1) * lns - s - lGm)
    Dp = hn - hm + d * hn * M
    lhr = d * lns + lGm - lGn
    r = exp(-lhr)
    corD = r - 1 + lhr
    Gn_int = exp(nA * lns - s + Arb(L; prec = prec)) * I0
    J = Gn * (lns + M)
    return (D = D, Dp = Dp, lhr = lhr, corD = corD, Gn = Gn, Gm = Gm, Gn_int = Gn_int, J = J,
            hn = hn, X = X)
end

"""
    past_point(n, m, s; prec)

* Dpast = ln gamma(m, s) - ln gamma(n, s) + (n - m) L_n(s)/gamma(n, s)
* lrhr  = ln(rho_n/rho_m) = (n - m) ln s + ln gamma(m, s) - ln gamma(n, s)   (corrected Bound 2)
* gn_int: gamma(n, s) from the quadrature (self-check)
"""
function past_point(n::Float64, m::Float64, s::Arb; prec::Integer)
    nA = Arb(n; prec = prec)
    mA = Arb(m; prec = prec)
    d = nA - mA
    gn = lower_gamma(nA, s; prec = prec)
    gm = lower_gamma(mA, s; prec = prec)
    K0, K1, L, X = lower_moments(n, s; prec = prec)
    lns = log(s)
    Dpast = log(gm) - log(gn) + d * (lns - K1 / K0)
    lrhr = d * lns + log(gm) - log(gn)
    gn_int = exp(nA * lns - s + Arb(L; prec = prec)) * K0
    return (Dpast = Dpast, lrhr = lrhr, gn = gn, gn_int = gn_int, X = X)
end

"""k-versus-l measure: ln Gamma(n, r s) - ln Gamma(n, s) - n ln r + (r - 1) Gamma(n+1, s)/Gamma(n, s), r = l/k."""
function kvl_ball(n::Float64, k::Float64, l::Float64, s::Arb; prec::Integer)
    nA = Arb(n; prec = prec)
    r = Arb(l; prec = prec) / Arb(k; prec = prec)
    G1 = upper_gamma(nA, s; prec = prec)
    G2 = upper_gamma(nA, r * s; prec = prec)
    G3 = upper_gamma(nA + 1, s; prec = prec)
    return log(G2) - log(G1) - nA * log(r) + (r - 1) * G3 / G1
end

"""H_tot = ln Gamma(m) - ln Gamma(n) + (n - m) psi(n), with Arb's rigorous lgamma and digamma."""
function htot_ball(n::Float64, m::Float64; prec::Integer)
    nA = Arb(n; prec = prec)
    mA = Arb(m; prec = prec)
    lgn = Arb(prec = prec)
    lgm = Arb(prec = prec)
    psi = Arb(prec = prec)
    Arblib.lgamma!(lgn, nA; prec = prec)
    Arblib.lgamma!(lgm, mA; prec = prec)
    Arblib.digamma!(psi, nA; prec = prec)
    return lgm - lgn + (nA - mA) * psi
end

"""Euler's constant."""
function euler_ball(; prec::Integer)
    g = Arb(prec = prec)
    Arblib.const_euler!(g; prec = prec)
    return g
end

"""Bound 3 threshold e^(psi(n))."""
function bound3_threshold_ball(n::Float64; prec::Integer)
    psi = Arb(prec = prec)
    Arblib.digamma!(psi, Arb(n; prec = prec); prec = prec)
    return exp(psi)
end

end # module
