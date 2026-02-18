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

def display_exponents_opt(k):
    print ("# asymptotic exponents for rate %g\n with Prange decoder" % k)
    print ("#\t type 1\t\t paper\t\t  opt\t\t type2")
    for q in range(min_q, max_q+1):
        if is_prime(q) or is_prime_power(q):
            print ("%d\t%8.8g\t%8.8g\t%8.8g\t%8.8g" %
                   (q, tau_async_1_1(k, q),
                    tau_schur(k, q),
                    tau_schur_opt(k, q),
                    tau_async_1_2(k, q)))
