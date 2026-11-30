"""Scenario E4: small-satellite LEO sensitivity. Weibull lifetimes calibrated to the Starlink survival point
S(3.82 y) = 0.83 reported by Ali et al. (2026), for several shape values beta; compared with an exponential model
with the same truncated mean life. Plane: N = 22 active satellites, k = 0..4 ageing spares, U = 5 y, p = 0.95."""
import sys, json, numpy as np
from scipy.integrate import quad; from scipy.optimize import brentq
D = sys.argv[1]; U, N, KMAX, H, NH, p, HY = 5.0, 22, 4, 600.0, 1000, 0.95, 8766
T0, S0 = 1395/365.25, 0.83
def plane(rng, life, tr):
    S, E = [], []
    for s in range(N+KMAX):
        n = int(H)+50; x = life(rng, n); up = np.minimum(x, U); f = x < U
        d = np.where(f, tr*rng.geometric(p, n), 0.0); st = np.concatenate(([0.], np.cumsum(up+d)[:-1]))+up; kp = f & (st < H)
        S.append(st[kp]); E.append(np.minimum(st[kp]+d[kp], H))
    out = []
    for k in range(KMAX+1):
        st, en = np.concatenate(S[:N+k]), np.concatenate(E[:N+k]); t = np.concatenate((st, en)); w = np.concatenate((np.ones_like(st), -np.ones_like(en)))
        o = np.argsort(t, kind='stable'); c = np.cumsum(w[o]); dt = np.diff(np.append(t[o], H)); out.append(dt[c > k].sum()/H)
    return np.array(out)
def B1(Rf, tr):
    tau = quad(Rf, 0, U, limit=200)[0]; dn = (1-Rf(U))*tr/p; return dn/(tau+dn)
res = []
for beta in (0.3, 0.45, 0.6, 0.8, 1.0):
    theta = T0/(-np.log(S0))**(1/beta); Rw = lambda t, b=beta, th=theta: np.exp(-(t/th)**b)
    tau = quad(Rw, 0, U)[0]; Teq = brentq(lambda T: T*(1-np.exp(-U/T))-tau, 1e-2, 1e7)
    for tr in (0.25, 0.5):
        ratio = B1(lambda t: np.exp(-t/Teq), tr)/B1(Rw, tr)
        row = dict(beta=beta, theta=theta, Teq=Teq, tr=tr, slot_ratio=ratio, R5=Rw(U))
        for name, life in (('weib', lambda r, n, b=beta, th=theta: th*r.weibull(b, n)), ('exp', lambda r, n, T=Teq: r.exponential(T, n))):
            rng = np.random.default_rng(20261129); Bk = np.mean([plane(rng, life, tr) for _ in range(NH)], 0)
            row[name] = (Bk*HY).tolist()
            row[name+'_k'] = {str(t): next((k for k in range(KMAX+1) if 1-Bk[k] >= t), KMAX+1) for t in (0.99, 0.999)}
        res.append(row)
        print(f"beta={beta:.2f} theta={theta:8.1f} Teq={Teq:6.1f} R(U)={row['R5']:.3f} tr={tr} slot ratio={ratio:.2f} | "
              f"k needed W/E 99%: {row['weib_k']['0.99']}/{row['exp_k']['0.99']}  99.9%: {row['weib_k']['0.999']}/{row['exp_k']['0.999']} | "
              f"k=1 outage W/E: {row['weib'][1]:.1f}/{row['exp'][1]:.1f} h/y", flush=True)
json.dump(res, open(D+'/e4_smallsat_results.json', 'w'), indent=1)
