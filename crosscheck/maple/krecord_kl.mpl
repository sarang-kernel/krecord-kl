# krecord_kl.mpl -- independent evaluation in Maple of the gamma-scale quantities of the residual
# Kullback-Leibler measure of k-record values.
#
# Every formula is taken from docs/theory.md; no code of the Python library or of the R/MPFR
# cross-check is translated. The numerical method differs from both on purpose:
#
#   Gamma(a, s)            Maple's GAMMA(a, s) (upper incomplete gamma function)
#   ln Gamma(a), psi(a)    Maple's lnGAMMA and Psi
#   mu_a(s)  = E[ln U | U > s]  = int_0^inf (s+v)^(a-1) e^-v ln(s+v) dv / int_0^inf (s+v)^(a-1) e^-v dv
#   lam_a(s) = E[ln U | U < s]  = ln s + int_0^1 (1-z)^(a-1) e^(s z) ln(1-z) dz / int_0^1 (1-z)^(a-1) e^(s z) dz
#                                 (s <= a + 1), or (Gamma(a) psi(a) - mu Gamma(a, s)) / gamma(a, s) beyond
#   gamma(a, s) = s^a e^-s int_0^1 (1-z)^(a-1) e^(s z) dz (s <= a + 1), or Gamma(a) - Gamma(a, s) beyond
#
# with U ~ Gamma(a, 1). The integrals are evaluated by evalf(Int(...)) at the current Digits, split at break
# points around the peak of each integrand (kr_breaks_upper, kr_breaks_lower): without them a quadrature can
# miss a peak of width 0.01 at the end of the interval and agree with itself at two precisions. Then
#
#   D_{n,m}(s)    = ln Gamma(m, s) - ln Gamma(n, s) + (n - m) mu_n(s)            (Proposition A)
#   D'_{n,m}(s)   = h_n - h_m + (n - m) h_n (mu_n - ln s),  h_a = s^(a-1) e^-s / Gamma(a, s)
#   Dbar_{n,m}(s) = ln gamma(m, s) - ln gamma(n, s) + (n - m) lam_n(s)           (past measure)
#   Dbar'(s)      = rho_m - rho_n + (n - m) rho_n (ln s - lam_n),  rho_a = s^(a-1) e^-s / gamma(a, s)
#   D_kvl(s)      = ln Gamma(n, r s) - ln Gamma(n, s) - n ln r + (r - 1)(n + s h_n(s)),  r = l/k
#   H_tot         = ln Gamma(m) - ln Gamma(n) + (n - m) psi(n)
#
# Precision control: each quantity is evaluated at two settings of Digits, d and d + 25; when the two
# agree to 10^(-KR_TARGET) relative the second is returned, with the relative difference as an error
# estimate; otherwise d is doubled (at most four times).
#
# Read by run_maple.mpl; see README.md. Written without access to a licensed Maple: the algorithm was
# dry-run in Python (dryrun_mpmath.py, the same formulas and branches with mpmath quadrature), but
# this file has not been run in Maple.

KR_TARGET := 40:

kr_breaks_upper := proc(a, s)
    # break points of the upper integral over v in [0, infinity): the integrand (s+v)^(a-1) e^-v peaks
    # at v* = max(0, a-1-s), with a width of about sqrt(a)
    local vs, w;
    vs := max(0, evalf(a - 1 - s)); w := evalf(sqrt(max(a - 1, 1))) + 1;
    [0, op(sort(convert(select(x -> evalb(x > 0), {vs - 4*w, vs, vs + 4*w, vs + 20*w}), list))), infinity]
end proc:

kr_breaks_lower := proc(a, s)
    # break points of the lower integral over z in [0, 1] (u = s (1 - z)): the integrand
    # (1-z)^(a-1) e^(s z) falls from z = 0 on the scale L = 1/(a-1-s) when a - 1 > s, and peaks inside at
    # z = 1 - (a-1)/s otherwise; the variable is normalised to [0, 1] so that the integral is of order 1
    # whatever s is
    local L, zs, w, P;
    if a - 1 > s then
        L := evalf(1/(a - 1 - s));
        P := select(x -> evalb(x < 1), {L, 4*L, 16*L, 64*L, 256*L});
    elif a > 1 then
        zs := evalf(1 - (a - 1)/s); w := evalf((sqrt(a) + 1)/s);
        P := select(x -> evalb(0 < x and x < 1), {zs - 4*w, zs, zs + 4*w});
    else
        P := {1/2};
    end if;
    [0, op(sort(convert(P, list))), 1]
end proc:

kr_quad := proc(f, B)
    # sum of evalf(Int(f(x), x = B[i] .. B[i+1])) over consecutive break points
    local i, x;
    # method = _Dexp: the double-exponential (tanh-sinh) rule, the method of the Python dry run
    add(evalf(Int(f(x), x = B[i] .. B[i + 1], method = _Dexp)), i = 1 .. nops(B) - 1)
end proc:

kr_ig := proc(a0, s0)
    # [ln Gamma(a, s), ln gamma(a, s), mu_a(s), lam_a(s)] at the current Digits; s > 0
    local I0, I1, K0, K1, lnG, lng, mu, lam, Gs, g, bu, bl, a, s;
    a := evalf(a0); s := evalf(s0);          # floats at the working precision (exact to about 10^-Digits)
    lnG := evalf(ln(GAMMA(a, s)));
    bu := kr_breaks_upper(a, s);
    I0 := kr_quad(v -> (s + v)^(a - 1)*exp(-v), bu);
    I1 := kr_quad(v -> (s + v)^(a - 1)*exp(-v)*ln(s + v), bu);
    mu := I1/I0;
    if s <= a + 1 then
        # u = s (1 - z): gamma(a, s) = s^a e^-s int_0^1 (1 - z)^(a-1) e^(s z) dz
        bl := kr_breaks_lower(a, s);
        if a < 1 then
            # the integrand is singular at z = 1: integrate in y = 1 - z, so that the singular end is y = 0,
            # where y is exact, and ln(1 - z) = ln y needs no subtraction
            K0 := kr_quad(y -> y^(a - 1)*exp(s*(1 - y)), bl);
            K1 := kr_quad(y -> y^(a - 1)*exp(s*(1 - y))*ln(y), bl);
        else
            K0 := kr_quad(z -> (1 - z)^(a - 1)*exp(s*z), bl);
            K1 := kr_quad(z -> (1 - z)^(a - 1)*exp(s*z)*ln(1 - z), bl);
        end if;
        lng := evalf(a*ln(s) - s + ln(K0));
        lam := evalf(ln(s) + K1/K0);
    else
        Gs := evalf(GAMMA(a, s));
        g := evalf(GAMMA(a) - Gs);
        lng := evalf(ln(g));
        lam := evalf((GAMMA(a)*Psi(a) - mu*Gs)/g);
    end if;
    [lnG, lng, mu, lam]
end proc:

kr_htot := proc(n, m) evalf(lnGAMMA(m) - lnGAMMA(n) + (n - m)*Psi(n)) end proc:

kr_h := proc(a, s)
    if s = 0 then
        if a > 1 then return 0 elif a = 1 then return 1 else return infinity end if;
    end if;
    evalf(exp((a - 1)*ln(s) - s - kr_ig(a, s)[1]))
end proc:

kr_rho := proc(a, s) evalf(exp((a - 1)*ln(s) - s - kr_ig(a, s)[2])) end proc:

kr_D := proc(n, m, s)
    local In, Im;
    if n = m then return 0 end if;
    if s = 0 then return kr_htot(n, m) end if;
    In := kr_ig(n, s); Im := kr_ig(m, s);
    evalf(Im[1] - In[1] + (n - m)*In[3])
end proc:

kr_Dprime := proc(n, m, s)
    local In, hn, hm;
    In := kr_ig(n, s);
    hn := evalf(exp((n - 1)*ln(s) - s - In[1]));
    hm := kr_h(m, s);
    evalf(hn - hm + (n - m)*hn*(In[3] - ln(s)))
end proc:

kr_Dpast := proc(n, m, s)
    local In, Im;
    In := kr_ig(n, s); Im := kr_ig(m, s);
    evalf(Im[2] - In[2] + (n - m)*In[4])
end proc:

kr_Dpast_prime := proc(n, m, s)
    local In, rn, rm;
    In := kr_ig(n, s);
    rn := evalf(exp((n - 1)*ln(s) - s - In[2]));
    rm := kr_rho(m, s);
    evalf(rm - rn + (n - m)*rn*(ln(s) - In[4]))
end proc:

kr_Dpast0 := proc(n, m) evalf(ln(n/m) + m/n - 1) end proc:

kr_Dkvl := proc(n, k, l, s)
    local r, I1, I2;
    r := l/k;
    if s = 0 then return evalf(n*(r - 1 - ln(r))) end if;
    I1 := kr_ig(n, s); I2 := kr_ig(n, r*s);
    evalf(I2[1] - I1[1] - n*ln(r) + (r - 1)*(n + s*exp((n - 1)*ln(s) - s - I1[1])))
end proc:

kr_loghr := proc(n, m, s) evalf((n - m)*ln(s) - kr_ig(n, s)[1] + kr_ig(m, s)[1]) end proc:
kr_logrhr := proc(n, m, s) evalf((n - m)*ln(s) - kr_ig(n, s)[2] + kr_ig(m, s)[2]) end proc:

# ----------------------------------------------------------------- parents on the t scale
# P = [type, q1, q2]: exp (rate q1), weibull (shape q1, scale q2), finite (q1, end point q2),
# power (q1, end point q2); Lambda(t) = -ln Fbar(t) and the hazard lambda_F(t)
kr_Lambda := proc(P, t)
    local q1, q2;
    q1 := P[2]; q2 := P[3];
    if P[1] = "exp" then evalf(q1*t)
    elif P[1] = "weibull" then evalf((t/q2)^q1)
    elif P[1] = "finite" then evalf(-q1*ln(1 - t/q2))
    elif P[1] = "power" then evalf(-ln(1 - (t/q2)^q1))
    else error "unknown parent %1", P[1] end if
end proc:

kr_lamF := proc(P, t)
    local q1, q2, u;
    q1 := P[2]; q2 := P[3];
    if P[1] = "exp" then evalf(q1)
    elif P[1] = "weibull" then evalf((q1/q2)*(t/q2)^(q1 - 1))
    elif P[1] = "finite" then evalf(q1/(q2 - t))
    elif P[1] = "power" then u := (t/q2)^q1; evalf((q1/t)*u/(1 - u))
    else error "unknown parent %1", P[1] end if
end proc:

# ----------------------------------------------------------------- precision control
kr_at := proc(f, d)
    Digits := d;            # Digits is an environment variable: restored when the procedure returns
    evalf(f())
end proc:

kr_adapt := proc(f, guard)
    local d, v1, v2, rel, tries;
    d := KR_TARGET + guard;
    for tries to 4 do
        v1 := kr_at(f, d);
        v2 := kr_at(f, d + 25);
        if v2 = 0 and v1 = 0 then return [0, 0, d + 25] end if;
        if type(v2, infinity) then return [v2, 0, d + 25] end if;
        # the relative difference is formed at the higher working precision: inside evalf[10] the two
        # floats would first be rounded to 10 digits, and the difference would vanish
        rel := kr_at(proc() abs(v1 - v2)/abs(v2) end proc, d + 25);
        if rel <= 10^(-KR_TARGET) then return [v2, rel, d + 25] end if;
        if tries < 4 then d := 2*d end if;
    end do;
    [v2, rel, d + 25, "not converged"]
end proc:

kr_dguard := proc(s)
    # extra digits for a derivative at small s, whose terms are of order 1/s and cancel
    if s <> FAIL and s > 0 and s < 1 then ceil(-log10(evalf(s))) + 5 else 0 end if
end proc:

kr_guard := proc(s, d, maxorder)
    # a-priori guard digits: scale of s, closeness of two orders, size of the orders
    local g;
    g := 10;
    if s <> FAIL and s > 1 then g := g + 2*ceil(log10(evalf(s))) end if;
    if s <> FAIL and s > 0 and s < 1 then g := g + 2*ceil(log10(1 + abs(evalf(ln(s))))) end if;
    if d <> FAIL and d <> 0 and abs(d) < 1 then g := g + 2*ceil(-log10(evalf(abs(d)))) end if;
    if maxorder <> FAIL then g := g + 2*ceil(log10(1 + evalf(abs(maxorder)))) end if;
    g
end proc:
