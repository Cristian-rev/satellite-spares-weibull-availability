"""Decision map: minimum spares per plane for A >= 99% and 99.9% over (t_r, U); on-orbit Weibull vs exponential with equal truncated mean life."""
import sys, json, numpy as np
sys.path.insert(0, sys.argv[1]); from sim_core import *
from scipy.integrate import quad; from scipy.optimize import brentq
b1, t1 = 0.4521, 2607; N, KMAX, H, NH, p = 22, 4, 600.0, 1000, 0.95
R1 = lambda t: np.exp(-(t/t1)**b1)
def plane(rng, life, U, tr):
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
TR = [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0]; US = [3, 4, 5, 6, 7, 8, 10, 12]
res = {'TR': TR, 'US': US}
for tgt in (0.99, 0.999):
  for name in ('weib', 'exp'):
    M = np.zeros((len(US), len(TR)), int)
    for i, U in enumerate(US):
        Teq = brentq(lambda T: T*(1-np.exp(-U/T)) - quad(R1, 0, U)[0], 1e-2, 1e7)
        life = (lambda r, n: t1*r.weibull(b1, n)) if name == 'weib' else (lambda r, n, T=Teq: r.exponential(T, n))
        for j, tr in enumerate(TR):
            rng = np.random.default_rng(1000*i+j); A = 1 - np.mean([plane(rng, life, U, tr) for _ in range(NH)], 0)
            M[i, j] = next((k for k in range(KMAX+1) if A[k] >= tgt), KMAX+1)
    res[f'{name}_{tgt}'] = M.tolist(); print(tgt, name, '\n', M, flush=True)
json.dump(res, open(sys.argv[1]+'/e3_decision_map.json', 'w'))
