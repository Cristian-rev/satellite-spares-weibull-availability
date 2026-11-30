"""Satellite slot availability: analytical (Maral-Bousquet) vs discrete-event Monte Carlo.
Slot model: up-time = min(X, U); X ~ lifetime distribution. If X < U (random failure) the slot
is down for D = t_r * G, G ~ Geometric(p) launch attempts. End-of-life (X >= U) replacements are
pre-planned and cause no outage (assumption of Maral & Bousquet / chapter 6). Each attempt = one launch.
System with k in-orbit spares: service down only when all k+1 slots are down simultaneously."""
import numpy as np

def life_exp(rng, n, T):          return rng.exponential(T, n)
def life_weib(rng, n, beta, theta): return theta * rng.weibull(beta, n)

def slot_history(rng, H, U, tr, p, life):
    """Return (down_intervals [m,2], launches) over horizon H for one slot."""
    t, downs, launches = 0.0, [], 1/ p * 0  # initial deployment not counted
    launches = 0
    while t < H:
        x = life(rng, 1)[0]
        if x >= U:
            t += U; launches += 1          # planned replacement (attempts until success)
            launches += rng.geometric(p) - 1
        else:
            t += x
            g = rng.geometric(p); d = tr * g
            downs.append((t, min(t + d, H))); t += d; launches += g
    return np.array(downs).reshape(-1, 2), launches

def intersect(a, b):
    i = j = 0; out = []
    while i < len(a) and j < len(b):
        lo, hi = max(a[i,0], b[j,0]), min(a[i,1], b[j,1])
        if lo < hi: out.append((lo, hi))
        if a[i,1] < b[j,1]: i += 1
        else: j += 1
    return np.array(out).reshape(-1, 2)

def simulate(U, tr, p, life, spares=0, H=3000.0, n_hist=1000, seed=20261129):
    rng = np.random.default_rng(seed)
    A, NL = np.empty(n_hist), np.empty(n_hist)
    for h in range(n_hist):
        downs, L = slot_history(rng, H, U, tr, p, life)
        for _ in range(spares):
            d2, l2 = slot_history(rng, H, U, tr, p, life)
            downs, L = intersect(downs, d2), L + l2
        A[h] = 1 - (downs[:,1] - downs[:,0]).sum() / H
        NL[h] = L / H
    ci = lambda x: (x.mean(), 1.96 * x.std(ddof=1) / np.sqrt(len(x)))
    return ci(A), ci(NL)

def maral(U, T, tr, p, spares=0):
    tau = T * (1 - np.exp(-U / T)); B = tr / (p * T)
    A = 1 - B if spares == 0 else 1 - 2 * B**2
    return tau, 1 - np.exp(-U / T), (spares + 1) / (p * tau), A

def renewal_exact_exp(U, T, tr, p):
    """Exact steady-state single-slot availability and launch rate (renewal-reward)."""
    tau = T * (1 - np.exp(-U / T)); Pa = 1 - np.exp(-U / T); cyc = tau + Pa * tr / p
    return tau / cyc, (1 / p) / cyc
