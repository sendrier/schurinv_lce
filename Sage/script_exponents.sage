# give asymptotic exponents for solving linear code equivalence for
# various parameters / algorithms / decoders

# execute display_exponents(k) for 0<k<=0.5
# obtain exponents for all alphabet size in the range, 3 decoders,
# bound for type 1, exponent for this work, bound for type 2

# tau_shur(k, q), 0<k<=0.5, returns the asymptotic exponent of the LCE
# solver, using the best of three algorithms. When Algorithm 2 is
# used, each of the two levels of the framework is optimized
# independently, and correspond to the statements of the paper

# tau_shur_opt(k, q) does the same but the optimization is global

# tau_async_BE26(k, q) computes the asymptotic exponent for the IACR
# ePrint paper 2026/268

load('asymptotic_analysis.sage')

min_q = 5
max_q = 127

def display_exponents(k):
    print ("# asymptotic exponents for rate %g\n# q\t\tPrange\t\t\tDumer\t\t\tMMText" % k)
    print ("#\ttype 1 this work type2\ttype 1 this work type2\ttype 1 this work type2")
    for q in range(min_q, max_q+1):
        if is_prime(q) or is_prime_power(q):
            print ("%d\t%.5g\t%.5g\t%.5g\t%.5g\t%.5g\t%.5g\t%.5g\t%.5g\t%.5g" %
                   (q, tau_async_1_1(k, q),
                    tau_schur(k, q),
                    tau_async_1_2(k, q),
                    tau_async_1_1(k, q, tau_dumer),
                    tau_schur(k, q, tau_dumer),
                    tau_async_1_2(k, q, tau_dumer),
                    tau_async_1_1(k, q, tau_mmte),
                    tau_schur(k, q, tau_mmte),
                    tau_async_1_2(k, q, tau_mmte)))

def display_exponents_opt(k, tau_isd=tau_prange):
    print ("# asymptotic exponents for rate %g\n with Prange decoder" % k)
    print ("#\t type 1\t\t paper\t\t  opt\t\t type2")
    for q in range(min_q, max_q+1):
        if is_prime(q) or is_prime_power(q):
            print ("%d\t%8.8g\t%8.8g\t%8.8g\t%8.8g" %
                   (q, tau_async_1_1(k, q, tau_isd=tau_isd),
                    tau_schur(k, q, tau_isd=tau_isd),
                    tau_schur_opt(k, q, tau_isd=tau_isd),
                    tau_async_1_2(k, q, tau_isd=tau_isd)))

# asymptotic exponent from IACR ePrint 2026/268
def tau_async_BE26(k, q, tau_isd=tau_prange, full_output=False):
    def g(w):
        T = tau_isd(k, w, q)
        kr = k / (1 - w)
        wr = delta_gv(kr, q)
        Tr = tau_isd(kr, wr, q)
        return nu(k, w, q) / 2 + max(T, (1 - w) * Tr)
    w, T = gss(g, delta_gv(k, q), 1 - k)
    if full_output:
        return w, T
    else:
        return T

def display_exponents_BE26(k, q, tau_isd=tau_prange):
    if tau_isd == tau_prange:
        s = "Prange"
    elif tau_isd == tau_dumer:
        s = "Dumer"
    elif tau_isd == tau_mmte:
        s = "MMT"
    print ("# asymptotic exponents for q=%d and rate %g with %s decoder\nlower bound / schur inverse / 2026-268" % (q, k, s))
    T = tau_async_BE26(k, q, tau_isd=tau_isd)
    if k != 0.5:
        T = min(T, tau_async_BE26(1 - k, q, tau_isd=tau_isd))
    print ("%8.8g\t%8.8g\t%8.8g" %
           (tau_async_1_1(k, q, tau_isd=tau_isd),
            tau_schur_opt(min(k, 1 - k), q, tau_isd=tau_isd),T))
