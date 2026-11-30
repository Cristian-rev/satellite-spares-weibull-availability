"""Scenario E1: single GEO slot without and with one in-orbit spare. M0 (exponential) vs M1 (Weibull) vs M2 (mixture)."""
import sys, json, numpy as np
sys.path.insert(0, sys.argv[1]); from sim_core import *
from scipy.integrate import quad; from scipy.optimize import brentq
P = json.load(open(sys.argv[1] + '/weibull_parameters.json'))
b1, t1 = P['M1_single_weibull']['beta'], P['M1_single_weibull']['theta_y']
m = P['M2_mixture']
R = {'M1': lambda t: np.exp(-(t/t1)**b1),
     'M2': lambda t: m['a1']*np.exp(-(t/m['theta1_y'])**m['beta1']) + (1-m['a1'])*np.exp(-(t/m['theta2_y'])**m['beta2'])}
def life_mix(rng, n):
    c = rng.random(n) < m['a1']
    return np.where(c, m['theta1_y']*rng.weibull(m['beta1'], n), m['theta2_y']*rng.weibull(m['beta2'], n))
LIFE = {'M1': lambda r, n: life_weib(r, n, b1, t1), 'M2': life_mix}
def single_exact(Rf, U, tr, p):
    tau = quad(Rf, 0, U, limit=200)[0]; Pa = 1 - Rf(U); cyc = tau + Pa*tr/p
    return tau, Pa, tau/cyc, (1/p)/cyc
tr = 0.25; rows = []
for p in (0.90, 0.95):
  for U in (5, 7, 10, 15):
    for mod in ('M1', 'M2'):
        tau, Pa, A0, nl = single_exact(R[mod], U, tr, p)
        # M0a: exponencial con la misma vida media truncada tau
        Teq = brentq(lambda T: T*(1-np.exp(-U/T)) - tau, 1e-3, 1e7)
        _, Pa_e, A0_e, nl_e = single_exact(lambda t: np.exp(-t/Teq), U, tr, p)
        (A1, e1), _ = simulate(U, tr, p, LIFE[mod], 1, n_hist=4000)
        (A1e, e1e), _ = simulate(U, tr, p, lambda r, n: life_exp(r, n, Teq), 1, n_hist=4000)
        rows.append(dict(p=p, U=U, model=mod, tau=tau, Pa=Pa, A0=A0, nL=nl, Teq=Teq, Pa_exp=Pa_e, A0_exp=A0_e,
                         A1=A1, A1_ci=e1, A1_exp=A1e, A1_exp_ci=e1e))
json.dump(rows, open(sys.argv[1] + '/e1_results.json', 'w'), indent=1)
print(f"{'p':>5}{'U':>4} {'mod':>4}{'tau':>7}{'Pa':>7}{'T_eq':>8} | {'B0 real h/a':>11}{'B0 exp h/a':>11}{'Pa_exp':>7} | {'B1 real h/a':>11}{'B1 exp h/a':>11}")
for r in rows:
    h = 8766
    print(f"{r['p']:>5}{r['U']:>4} {r['model']:>4}{r['tau']:>7.2f}{r['Pa']:>7.3f}{r['Teq']:>8.1f} | {(1-r['A0'])*h:>11.1f}{(1-r['A0_exp'])*h:>11.1f}{r['Pa_exp']:>7.3f} | {(1-r['A1'])*h:>8.2f}±{r['A1_ci']*h:<4.2f}{(1-r['A1_exp'])*h:>8.2f}±{r['A1_exp_ci']*h:.2f}")
