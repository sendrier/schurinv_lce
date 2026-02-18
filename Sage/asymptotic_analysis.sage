# used as a library to be loaded either by "less_attack_estimate.sage"
# or "script_exponents.sage"


def gss(f, a, b, tol=1e-6):
    T = {}
    gr = float(sqrt(5) + 1) / 2 # golden ratio gr = 1.6180...
    epsilon = tol / 10
    def myround(x):
        return round(x / epsilon) * epsilon
    c = myround(b - (b - a) / gr)
    d = myround(a + (b - a) / gr)
    while abs(d - c) > tol:
        fc = T[c] if c in T else f(c)
        fd = T[d] if d in T else f(d)
        T[c] = fc
        T[d] = fd
        if fc < fd:  # f(c) > f(d) to find the maximum
            b = d
        else:
            a = c
        c = myround(b - (b - a) / gr)
        d = myround(a + (b - a) / gr)
    return (a + b) / 2, f((a + b) / 2.0)

def find_root(f, a, b, tol=1e-6):
    fa = f(a)
    fb = f(b)
    c = (a + b) / 2.0
    fc = f(c)
    while (b - a) > tol:
        if fa * fc > 0:
            a = c
            fa = fc
        else:
            b = c
            fb = fc
        c = (a + b) / 2.0
        fc = f(c)
    return c

def h(x, q=2):
    if x == 0:
        return 0
    elif x == 1:
        return float(log(q - 1, 2))
    else:
        return float(-x * log(x / (q - 1), 2) - (1 - x) * log(1 - x, 2))

def nu(k, w, q):
    return float(h(w, q) - (1 - k) * log(q, 2))

def delta_gv(k, q):
    def f(w):
        return float(h(w, q)/log(q, 2) - (1 - k))
    return find_root(f, 0, (q - 1) / q)

def tau_prange(k, w, q):
    return float(min(h(w, q), (1 - k) * log(q, 2)) - (1 - k) * h(w / (1 - k), q))

def log_proba(k, w, q, p, l):
    P = (1 - k - l) * h((w - p) / (1 - k - l), q) + (k + l) * h(p / (k + l), q) - min(h(w, q), (1 - k) * log(q, 2))
    return min(P, 0)
    

def lopt_dumer(k, w, p, q):
    l = 0
    l = float(1 / log(q,2) * (k + l) / 2 * h(p / (k + l), q))
    l = float(1 / log(q,2) * (k + l) / 2 * h(p / (k + l), q))
    return float(1 / log(q,2) * (k + l) / 2 * h(p / (k + l), q))

def tau_dumer(k, w, q, full_output=False):
    def g(p):
        l = lopt_dumer(k, w, p, q)
        return float((k + l) * h(p / (k + l), q) - l * log(q, 2) - log_proba(k, w, q, p, l))
    if full_output:
        return gss(g, 0, min(k, w / 2))
    else:
        return gss(g, 0, min(k, w / 2))[1]

def lopt_mmte(k, w, p, q):
    e = 0
    l = 0
    e = (p/2 + e)^2 / q / 2 / (k + l)
    l = float(1 / log(q,2) * (k + l) * h((p / 2 + e) / (k + l), q))
    e = (p/2 + e)^2 / q / 2 / (k + l)
    l = float(1 / log(q,2) * (k + l) * h((p / 2 + e) / (k + l), q))
    e = (p/2 + e)^2 / q / 2 / (k + l)
    return float(1 / log(q,2) * (k + l) * h((p / 2 + e) / (k + l), q))

def tau_mmte(k, w, q, full_output=False):
    def g(p):
        l = lopt_mmte(k, w, p, q)
        return float((k + l) * h(p / (k + l), q) - l * log(q, 2) - log_proba(k, w, q, p, l))
    if full_output:
        return gss(g, 0, min(k, w / 2))
    else:
        return gss(g, 0, min(k, w / 2))[1]

def tau_lce(k, w, q, tau_isd=tau_prange):
    return tau_isd(k, w, q) + nu(k, w, q) / 2

def tau_lce_2(k, w, wp, q, tau_isd=tau_prange):
    kp = (k - w) / (1 - w)
    Tp = nu(kp, wp, q) / 2 + tau_isd(kp, wp, q)
    return nu(k, w, q) / 2 + max(tau_isd(k, w, q), (1 - w) * Tp)

def omega_opt(k, q, deg, tau_isd):
    x = delta_gv(k, q)
    def g(w):
        y = nu(k, w, q)
        T = tau_isd(k, w, q)
        return max(T + y / 2, y / 2 * deg)
    return gss(g, x, (q - 1) / q * (1 - k))

# asynchronous / one level / one pair
def tau_async_1_1(k, q, tau_isd=tau_prange, full_output=False):
    w, T = omega_opt(k, q, 1, tau_isd)
    if full_output:
        return w, T
    else:
        return T

# asynchronous / two levels / one pair
def tau_async_2_1(k, q, tau_isd=tau_prange, full_output=False):
    w, T = omega_opt(k, q, 1, tau_isd)
    # w1, T1 are relative to "length" 1 - w
    w1, T1 = omega_opt((k - w) / (1 - w), q, 1, tau_isd)
    if full_output:
        return w, w1, max(T, (1 - w) * T1 + nu(k, w, q) / 2)
    else:
        return max(T, (1 - w) * T1 + nu(k, w, q) / 2)

# this work, as in the paper
def tau_schur(k, q, tau_isd=tau_prange, full_output=False):
    w, T = omega_opt(k, q, 1, tau_isd)
    if w > k:
        if full_output:
            return w, T
        else:
            return T
    else:
        w1, T1 = omega_opt((k - w) / (1 - w), q, 1, tau_isd)
        Tfinal = max(T, (1 - w) * T1 + nu(k, w, q) / 2)
        w2, T2 = omega_opt(k, q, 2, tau_isd)
        if 2 * w2 - (q + 1) / q * w2^2 > k and T2 < Tfinal:
            if full_output:
                return (w2, w2), T2
            else:
                return T2
        if full_output:
            return w, w1, Tfinal
        else:
            return Tfinal

# this work, with full optimization
def tau_schur_opt(k, q, tau_isd=tau_prange, full_output=False):
    w, T = omega_opt(k, q, 1, tau_isd)
    if w > k:
        if full_output:
            return w, T
        else:
            return T
    w1, T1 = omega_opt((k - w) / (1 - w), q, 1, tau_isd)
    T1 = nu(k, w, q) / 2 + (1 - w) * T1
    if T1 <= T:
        if full_output:
            return w, w1, T
        else:
            return T
    def g(w):
        w1, T1 = omega_opt((k - w) / (1 - w), q, 1, tau_isd)
        return nu(k, w, q) / 2 + max(tau_isd(k, w, q), (1 - w) * T1)
    w2, T2 = gss(g, delta_gv(k, q), w)
    w3, T3 = omega_opt(k, q, 2, tau_isd)
    if 2 * w3 - (q + 1) / q * w3^2 > k and T3 <= T2:
        if full_output:
            return (w3, w3), T3
        else:
            return T3
    w1, T1 = omega_opt((k - w2) / (1 - w2), q, 1, tau_isd)
    if full_output:
        return w2, w1, T2
    else:
        return T2

# asynchronous / one level / two pairs
def tau_async_1_2(k, q, tau_isd=tau_prange, full_output=False):
    w, T = omega_opt(k, q, 2, tau_isd)
    if full_output:
        return w, T
    else:
        return T

# synchronous / one level / two pairs
def tau_sync_1_2(k, q, tau_isd=tau_prange, full_output=False):
    w, T = omega_opt(k, q, 4, tau_isd)
    if full_output:
        return w, T
    else:
        return T
