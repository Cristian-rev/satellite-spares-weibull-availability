"""RQ3: one-at-a-time sensitivity (tornado). Output: outage in hours per year.
(a) GEO slot without spares (exact renewal solution). (b) LEO plane N=22, k=1 (Monte Carlo)."""
import sys, json, numpy as np
sys.path.insert(0, sys.argv[1]); from sim_core import *
from scipy.integrate import quad
HY = 8766
def B_geo(beta, theta, U, p, tr):
    Rf = lambda t: np.exp(-(t/theta)**beta)
    tau = quad(Rf, 0, U, limit=200)[0]; Pa = 1 - Rf(U); dn = Pa*tr/p
    return dn/(tau+dn)*HY
def B_leo(beta, theta, U, p, tr, N=22, k=1, H=1000.0, NH=200, seed=7):
    rng = np.random.default_rng(seed); out = []
    for _ in range(NH):
        S, E = [], []
        for s in range(N+k):
            n = int(H)+50; x = theta*rng.weibull(beta, n); up = np.minimum(x, U); f = x < U
            d = np.where(f, tr*rng.geometric(p, n), 0.0)
            st = np.concatenate(([0.0], np.cumsum(up+d)[:-1])) + up; kp = f & (st < H)
            S.append(st[kp]); E.append(np.minimum(st[kp]+d[kp], H))
        st, en = np.concatenate(S), np.concatenate(E)
        t = np.concatenate((st, en)); w = np.concatenate((np.ones_like(st), -np.ones_like(en)))
        o = np.argsort(t, kind='stable'); c = np.cumsum(w[o]); dt = np.diff(np.append(t[o], H))
        out.append(dt[c > k].sum()/H)
    return np.mean(out)*HY
cases = {'GEO (k=0)': (B_geo, dict(beta=0.4521, theta=2607, U=15, p=0.95, tr=0.5), dict(U=(10, 20))),
         'LEO plane 22+1': (B_leo, dict(beta=0.4521, theta=2607, U=5, p=0.95, tr=0.5), dict(U=(3, 7)))}
common = dict(p=(0.90, 0.98), tr=(0.25, 1.0), beta=(0.4521*0.8, 0.4521*1.2), theta=(2607*0.5, 2607*1.5))
res = {}
for name, (f, base, extra) in cases.items():
    b0 = f(**base); rng_ = {**common, **extra}; rows = []
    for par, (lo, hi) in rng_.items():
        ylo, yhi = f(**{**base, par: lo}), f(**{**base, par: hi})
        rows.append((par, lo, hi, ylo, yhi, abs(yhi-ylo)))
    rows.sort(key=lambda r: -r[5]); res[name] = dict(base=b0, rows=rows)
    print(f"\n{name}: baseline = {b0:.2f} h/y  ({base})")
    for par, lo, hi, ylo, yhi, span in rows:
        print(f"  {par:<6} [{lo:g} → {hi:g}]   {ylo:8.2f} → {yhi:8.2f} h/y   range = {span:7.2f}  ({span/b0*100:5.0f}% of baseline)")
json.dump(res, open(sys.argv[1] + '/rq3_sensitivity_results.json', 'w'), indent=1)
