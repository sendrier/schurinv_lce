# get optimization parameters and the corresponding bitcomplexities
# for attacks on LESS

# execute either
# optimize_LESS_attack(1)
# optimize_LESS_attack(3)
# optimize_LESS_attack(5)
# obtain (w, w', log_2(L), log_2(L'), bit complexity of the attack)



load('asymptotic_analysis.sage')

# from LESS specification, also in [BEFN25] - derives from Peters, PQCrypto 2010
# iteration cost
def Citer(n, k, q, w, a, u):
    return float(u*((k/2-a+1)+(q-1)^a*(binomial(ceil(k/2),a)+binomial(floor(k/2),a)))+(2*a*q*(w-2*a+1)/(q-1)*(1+(q-2)/q)*binomial(ceil(k/2),a)*binomial(floor(k/2),a)*(q-1)^(2*a))/q^u+(n-k)^2*(n+k)/2)

# success probability
def Psucc(n, k, q, w, a, u):
    return min(1, float(binomial(ceil(k/2),a)*binomial(floor(k/2),a)*binomial(n-k-u,w-2*a)*(q-1)^w/q^(n-k)))

def Tisd_aux(n, k, q, w, a, u):
    return Citer(n, k, q, w, a, u) / Psucc(n, k, q, w, a, u)

# minimize over parameters a and u
def Tisd(n, k, q, w):
    wf = Infinity
    amin, umin = 0, 0
    for a in range(ceil(k/4)):
        x = Infinity
        uminl = 0
        for u in range(n-k):
            y = Tisd_aux(n, k, q, w, a, u)
            if y < x:
                x = y
                uminl = u
            else:
                break
        if x < wf:
            wf = x
            amin, umin = a, uminl
        else:
            break
    return wf

def N(n, k, q, w):
    return float(binomial(n, w) * (q - 1)^w / q^(n - k))

def P(n, k, q, w, L):
    return 1 - exp(-(q - 1) * L^2 / N(n, k, q, w))

def P2(n, k, q, w, L):
    return 1 - exp(-(q - 1) * L^2 / 2 / N(n, k, q, w))

def Tinv(n, k, q, w):
    return n^3

def logT_async_1_1(n, k, q, w, L):
    return float(log(2 * L * (Tisd(n, k, q, w) + Tinv(n, k, q, w)) / P(n, k, q, w, L), 2))

def logT_async_2_1(n, k, q, w1, L1, w2, L2):
    return float(log(2 * L1 * (Tisd(n, k, q, w1) + L2 * (Tisd(n - w1, k - w1, q, w2) + Tinv(n - w1, k - w1, q, w2))) / P(n, k, q, w1, L1) / P(n - w1, k - w1, q, w2, L2), 2))

def logT_async_1_2(n, k, q, w, L):
    return float(log(2 * L * (Tisd(n, k, q, w) + (L - 1) / 2 * Tinv(n, k, q, w)) / P2(n, k, q, w, L), 2))

def wopt_estimate(n, k, q, deg=1):
    return omega_opt(k / n, q, deg, tau_dumer)[0] * n

# assumes a convex function
# find the minimum of f() for an integer near x
def min_int_convex(f, x):
    x = round(x)
    T = f(x)
    T1 = f(x - 1)
    if T1 < T:
        x -= 1
        T = T1
        while True:
            T1 = f(x - 1)
            if T1 > T:
                break
            x -= 1
            T = T1
    else:
        while True:
            T1 = f(x + 1)
            if T1 > T:
                break
            x += 1
            T = T1
    return x

# optimize an asynchronous instance with two levels and a single couple of codewords
def optimize2(n, k, q):
    def f(x):
        L1 = float(sqrt(N(n, k, q, x) / (q - 1)))
        w2 = round(wopt_estimate(n - x, k - x, q))
        L2 = float(sqrt(N(n - x, k - x, q, w2) / (q - 1)))
        return logT_async_2_1(n, k, q, x, L1, w2, L2)
    w1 = wopt_estimate(n, k, q)
    w1 = min_int_convex(f, w1)
    L1 = float(sqrt(N(n, k, q, w1) / (q - 1)))
    def f(x):
        L2 = float(sqrt(N(n - w1, k - w1, q, x) / (q - 1)))
        return logT_async_2_1(n, k, q, w1, L1, x, L2)
    w2 = wopt_estimate(n - w1, k - w1, q)
    w2 = min_int_convex(f, w2)
    L2 = float(sqrt(N(n - w1, k - w1, q, w2) / (q - 1)))
    def f(x):
        return logT_async_2_1(n, k, q, w1, x, w2, L2)
    L1, T = gss(f, L1, 10 * L1) # minimum search range is empiric
    def f(x):
        return logT_async_2_1(n, k, q, w1, L1, w2, x)
    L2, T = gss(f, L2, 10 * L2) # minimum search range is empiric
    return w1, w2, log(L1, 2.), log(L2, 2.), T

# optimize an asynchronous instance with one level with deg couples (default is 1)
def optimize1(n, k, q, deg=1):
    if deg == 1:
        cost_fct = logT_async_1_1
    else:
        cost_fct = logT_async_1_2
        deg = 2
    def f(x):
        L = float(sqrt(deg * N(n, k, q, x) / (q - 1)))
        return cost_fct(n, k, q, x, L)
    w = wopt_estimate(n, k, q, deg)
    w = min_int_convex(f, w)
    L = float(sqrt(N(n, k, q, w) / (q - 1)))
    def f(x):
        return cost_fct(n, k, q, w, x)
    L, T = gss(f, L, 10 * L) # minimum search range is empiric
    return w, log(L, 2.), T

# optimize an asynchronous instance with two levels and a single couple of codewords
# forces the first level weight (for time/memory trade-offs)
def optimize2_w1(n, k, q, w1):
    L1 = float(sqrt(N(n, k, q, w1) / (q - 1)))
    def f(x):
        L2 = float(sqrt(N(n - w1, k - w1, q, x) / (q - 1)))
        return logT_async_2_1(n, k, q, w1, L1, x, L2)
    w2 = wopt_estimate(n - w1, k - w1, q)
    w2 = min_int_convex(f, w2)
    L2 = float(sqrt(N(n - w1, k - w1, q, w2) / (q - 1)))
    def f(x):
        return logT_async_2_1(n, k, q, w1, x, w2, L2)
    L1, T = gss(f, L1, 10 * L1) # minimum search range is empiric
    def f(x):
        return logT_async_2_1(n, k, q, w1, L1, w2, x)
    L2, T = gss(f, L2, 10 * L2) # minimum search range is empiric
    return w1, w2, log(L1, 2.), log(L2, 2.), T

def optimize_LESS_attack(level):
    if level == 1:
        n, k, q = 252, 126, 127
    elif level == 3:
        n, k, q = 400, 200, 127
    elif level == 5:
        n, k, q = 548, 274, 127
    else:
        print ("unknow level ", level)
        return
    return optimize2(n, k, q)
