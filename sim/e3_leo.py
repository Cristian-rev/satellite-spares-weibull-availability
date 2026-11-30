"""Scenario E3: LEO orbital plane with N active satellites and k in-orbit spares (k = 0..3).
The plane is available while at least N satellites operate. Random failure -> a spare takes over
immediately and a replacement is launched (t_r*G, G~Geom(p)); end of life U -> planned replacement, no outage."""
import sys, json, time, numpy as np
sys.path.insert(0, sys.argv[1]); from sim_core import *
P = json.load(open(sys.argv[1] + '/weibull_parameters.json'))
b1, t1 = P['M1_single_weibull']['beta'], P['M1_single_weibull']['theta_y']; m = P['M2_mixture']
def life_mix(rng, n):
    c = rng.random(n) < m['a1']
    return np.where(c, m['theta1_y']*rng.weibull(m['beta1'], n), m['theta2_y']*rng.weibull(m['beta2'], n))
U, N, KMAX, H, NH = 5.0, 22, 3, 1000.0, 1500
MODELS = {'M1 Weibull': lambda r, n: life_weib(r, n, b1, t1), 'M2 Mixture': life_mix,
          'M0a Exp equal tau (T=61.1)': lambda r, n: life_exp(r, n, 61.1),
          'M0b Exp textbook (T=10)': lambda r, n: life_exp(r, n, 10.0)}
def slot_downs(rng, life, tr, p):
    n = int(H / 1.0) + 50                       # spare cycles (cycle >= ~1 year in all models)
    x = life(rng, n); up = np.minimum(x, U); fail = x < U
    g = rng.geometric(p, n); d = np.where(fail, tr * g, 0.0)
    start = np.concatenate(([0.0], np.cumsum(up + d)[:-1])) + up
    keep = fail & (start < H)
    return start[keep], np.minimum(start[keep] + d[keep], H), (g.sum() if True else 0)
def plane_unavail(rng, life, tr, p):
    S, E = [], []
    for s in range(N + KMAX):
        a, b, _ = slot_downs(rng, life, tr, p); S.append(a); E.append(b)
    out = []
    for k in range(KMAX + 1):
        st = np.concatenate(S[:N+k]); en = np.concatenate(E[:N+k])
        t = np.concatenate((st, en)); w = np.concatenate((np.ones_like(st), -np.ones_like(en)))
        o = np.argsort(t, kind='stable'); t, w = t[o], w[o]
        cnt = np.cumsum(w); dt = np.diff(np.append(t, H))
        out.append(dt[cnt > k].sum() / H)     # time with more than k units down
    return np.array(out)
rng = np.random.default_rng(20261129); res = {}
for tr in (0.25, 0.5):
  for p in (0.95,):
    for name, life in MODELS.items():
        B = np.array([plane_unavail(rng, life, tr, p) for _ in range(NH)])
        mu, ci = B.mean(0), 1.96 * B.std(0, ddof=1) / np.sqrt(NH)
        res[f'{name} | tr={tr}'] = dict(A=(1-mu).tolist(), ci=ci.tolist())
        print(f"t_r={tr:<5}{name:<30}" + "".join(f"  k={k}: A={1-mu[k]:.5f}±{ci[k]:.5f}" for k in range(KMAX+1)), flush=True)
json.dump(res, open(sys.argv[1] + '/e3_results.json', 'w'), indent=1)
print('\nMinimum spares per target (plane availability):')
for key, v in res.items():
    need = {tgt: next((k for k in range(KMAX+1) if v['A'][k] >= tgt), '>3') for tgt in (0.99, 0.995, 0.999)}
    print(f"  {key:<45} 99%: {need[0.99]}   99,5%: {need[0.995]}   99,9%: {need[0.999]}")
