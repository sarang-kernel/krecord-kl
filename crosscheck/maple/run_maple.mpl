# run_maple.mpl -- evaluate every covered point of crosscheck/maple/points_maple.mpl in Maple and write
# crosscheck/maple/maple_values.csv. Run from the repository root, for example
#
#   cmaple -q crosscheck/maple/run_maple.mpl                      (Linux, macOS)
#   "C:\Program Files\Maple 2025\bin.X86_64_WINDOWS\cmaple.exe" -q crosscheck\maple\run_maple.mpl
#
# or, in the Maple GUI with the repository root as current directory, read "crosscheck/maple/run_maple.mpl";
# points_maple.mpl is written by `python crosscheck/maple/make_points.py`; the comparison with the
# library and with the R/MPFR values is `python crosscheck/maple/compare_maple.py`.

interface(warnlevel = 0):
read "crosscheck/maple/krecord_kl.mpl":
read "crosscheck/maple/points_maple.mpl":     # defines KR_POINTS, a list of point records

# A point record: [id, quantity, n, m, k, l, s, parent, t, extra]; absent fields are FAIL;
# parent = [type, q1, q2] or FAIL; numbers are exact rationals (n, m, k, l, s are the binary doubles
# of the inputs, as the library and the R check read them; t is the decimal input, or sqrt(...)).

kr_eval := proc(p)
    local q, n, m, k, l, s, P, t, extra, st, d, mo, f;
    q := p[2]; n := p[3]; m := p[4]; k := p[5]; l := p[6]; s := p[7]; P := p[8]; t := p[9]; extra := p[10];
    d := `if`(n <> FAIL and m <> FAIL, n - m, FAIL);
    mo := max(op(remove(type, [n, m, 1], identical(FAIL))));
    if q = "D" then
        return kr_adapt(proc() kr_D(n, m, s) end proc, kr_guard(s, d, mo));
    elif q = "Dprime" then
        if s = 0 then
            if n > 1 and m > 1 then return [0, 0, 0] elif m = 1 and n > 1 then return [-1, 0, 0]
            else return [-infinity, 0, 0] end if;
        end if;
        return kr_adapt(proc() kr_Dprime(n, m, s) end proc, kr_guard(s, d, mo) + 10 + kr_dguard(s));
    elif q = "Dpast" then
        if s = 0 then return kr_adapt(proc() kr_Dpast0(n, m) end proc, kr_guard(FAIL, d, mo)) end if;
        return kr_adapt(proc() kr_Dpast(n, m, s) end proc, kr_guard(s, d, mo));
    elif q = "Dpast_prime" then
        return kr_adapt(proc() kr_Dpast_prime(n, m, s) end proc, kr_guard(s, d, mo) + 10 + kr_dguard(s));
    elif q = "Dpast0" then
        return kr_adapt(proc() kr_Dpast0(n, m) end proc, kr_guard(FAIL, d, mo));
    elif q = "Dkvl" then
        return kr_adapt(proc() kr_Dkvl(n, k, l, s) end proc, kr_guard(s, l/k - 1, n));
    elif q = "Htot" then
        return kr_adapt(proc() kr_htot(n, m) end proc, kr_guard(FAIL, d, mo));
    elif q = "hazard" then
        return kr_adapt(proc() kr_h(n, s) end proc, kr_guard(s, FAIL, n));
    elif q = "rhazard" then
        return kr_adapt(proc() kr_rho(n, s) end proc, kr_guard(s, FAIL, n));
    elif q = "kappa" then
        return kr_adapt(proc() kr_D(n, m, s)/(k*abs(kr_Dprime(n, m, s))) end proc, kr_guard(s, d, mo) + 10 + kr_dguard(s));
    elif q = "s2D" then
        return kr_adapt(proc() s^2*kr_D(n, m, s) end proc, kr_guard(s, d, mo));
    elif q = "exp_psi" then
        return kr_adapt(proc() exp(Psi(n)) end proc, 10);
    elif q = "bound3_margin" then
        return kr_adapt(proc() lnGAMMA(m) - lnGAMMA(n) + (n - m)*ln(extra*exp(Psi(n))) - kr_htot(n, m) end proc, 20);
    elif q = "thr51" then
        return kr_adapt(proc() exp(Psi(n))/(k*P[2]) end proc, 10);
    elif q = "thr52" then
        return kr_adapt(proc() sqrt(1 - exp(-exp(Psi(n))/k)) end proc, 10);
    end if;
    # quantities on the t scale: s = k Lambda(t)
    if P = FAIL then return FAIL end if;
    st := k*kr_Lambda(P, t);          # evaluated again at each precision inside the closures below
    if q = "s_of_t" then
        return kr_adapt(proc() k*kr_Lambda(P, t) end proc, 10);
    elif q = "residual_kl" then
        return kr_adapt(proc() kr_D(n, m, k*kr_Lambda(P, t)) end proc, kr_guard(evalf[20](st), d, mo));
    elif q = "past_kl" then
        return kr_adapt(proc() kr_Dpast(n, m, k*kr_Lambda(P, t)) end proc, kr_guard(evalf[20](st), d, mo));
    elif q = "k_vs_l_kl" then
        return kr_adapt(proc() kr_Dkvl(n, k, l, k*kr_Lambda(P, t)) end proc, kr_guard(evalf[20](st), l/k - 1, n));
    elif q = "dHdt" then
        return kr_adapt(proc() kr_Dprime(n, m, k*kr_Lambda(P, t))*k*kr_lamF(P, t) end proc,
                        kr_guard(evalf[20](st), d, mo) + 10 + kr_dguard(evalf[20](st)));
    elif q = "record_hazard" then
        return kr_adapt(proc() k*kr_lamF(P, t)*kr_h(n, k*kr_Lambda(P, t)) end proc, 20);
    elif q = "record_rhazard" then
        return kr_adapt(proc() k*kr_lamF(P, t)*kr_rho(n, k*kr_Lambda(P, t)) end proc, 20);
    elif q = "loghr_t" then
        return kr_adapt(proc() kr_loghr(n, m, k*kr_Lambda(P, t)) end proc, 20);
    elif q = "logrhr_t" then
        return kr_adapt(proc() kr_logrhr(n, m, k*kr_Lambda(P, t)) end proc, 20);
    elif q = "bound3_t" then
        return kr_adapt(proc() lnGAMMA(m) - lnGAMMA(n) + (n - m)*ln(k*kr_Lambda(P, t)) end proc, 20);
    end if;
    FAIL                               # not covered by the Maple check
end proc:

fd := fopen("crosscheck/maple/maple_values.csv", WRITE, TEXT):
fprintf(fd, "id,maple_value,maple_rel_err_est,maple_digits,maple_status,maple_seconds\n"):
cnt := 0:
for p in KR_POINTS do
    t0 := time():
    try
        res := kr_eval(p);
        if res = FAIL then
            fprintf(fd, "%s,,,,not covered,0\n", p[1]);
        else
            fprintf(fd, "%s,%s,%s,%d,%s,%.3f\n", p[1], convert(evalf[KR_TARGET + 10](res[1]), string),
                    convert(evalf[4](res[2]), string), res[3], `if`(nops(res) > 3, res[4], "ok"), time() - t0);
        end if;
    catch:
        fprintf(fd, "%s,,,,error: %s,%.3f\n", p[1], StringTools:-SubstituteAll(StringTools:-FormatMessage(lastexception[2 .. -1]), ",", ";"), time() - t0);
    end try;
    cnt := cnt + 1:
    if cnt mod 25 = 0 then printf("%d/%d\n", cnt, nops(KR_POINTS)) end if:
end do:
fclose(fd):
printf("wrote crosscheck/maple/maple_values.csv: %d points\n", nops(KR_POINTS)):
