import sys, json, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from scipy.integrate import quad; from scipy.optimize import brentq
D, OUT = sys.argv[1], sys.argv[2]
P = json.load(open(D+'/weibull_parameters.json')); b1, t1 = P['M1_single_weibull']['beta'], P['M1_single_weibull']['theta_y']; m = P['M2_mixture']
C = dict(M1='#257de0', M2='#f47230', M0a='#00b894', M0b='#f2a600'); INK, INK2, GRID, AX = '#191919', '#666666', '#e7e7e7', '#c2c2c2'
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 8, 'axes.edgecolor': AX, 'axes.labelcolor': INK2, 'xtick.color': INK2,
    'ytick.color': INK2, 'axes.grid': True, 'grid.color': GRID, 'grid.linewidth': .5, 'axes.spines.top': False, 'axes.spines.right': False,
    'legend.frameon': False, 'lines.linewidth': 1.6, 'axes.titlesize': 8.5, 'axes.titlecolor': INK})
def save(fig, name):
    for ext, kw in (('tiff', dict(dpi=800, pil_kwargs={'compression': 'tiff_lzw'})), ('png', dict(dpi=200))):
        fig.savefig(f'{OUT}/{name}.{ext}', bbox_inches='tight', facecolor='white', **kw)
    plt.close(fig)
R1 = lambda t: np.exp(-(t/t1)**b1)
R2 = lambda t: m['a1']*np.exp(-(t/m['theta1_y'])**m['beta1']) + (1-m['a1'])*np.exp(-(t/m['theta2_y'])**m['beta2'])
# ---------- Fig 1: reliability vs KM data
km = np.loadtxt(D+'/km_castet_saleh_2010.csv', delimiter=',', skiprows=1); t = np.linspace(0, 15, 600)
fig, ax = plt.subplots(figsize=(3.5, 2.6))
ax.step(np.r_[0, km[:,0]], np.r_[1, km[:,1]], where='post', color=INK, lw=1.0, label='On-orbit data (Kaplan–Meier, n = 1584)')
ax.plot(t, R1(t), color=C['M1'], label='M1: Weibull, β = 0.452')
ax.plot(t, R2(t), color=C['M2'], ls='--', label='M2: 2-Weibull mixture')
ax.plot(t, np.exp(-t/61.1), color=C['M0a'], ls='-.', label='M0a: exponential, equal mean life (T = 61.1 y)')
ax.plot(t, np.exp(-t/10), color=C['M0b'], ls=':', lw=2, label='M0b: exponential, textbook (T = 10 y)')
ax.set(xlim=(0, 15), ylim=(0.5, 1.005), xlabel='Time after orbit insertion (years)', ylabel='Reliability R(t)')
ax.legend(loc='lower left', fontsize=6.5, handlelength=2.6); save(fig, 'Fig2_reliability_models')
# ---------- Fig 2: overestimation factor of exponential model vs real (M1), single GEO slot
p, tr = 0.95, 0.5
def B(Rf, U):
    tau = quad(Rf, 0, U, limit=200)[0]; dn = (1-Rf(U))*tr/p; return dn/(tau+dn)
Us = np.linspace(3, 20, 69); Ts = np.geomspace(5, 300, 80)
BW = np.array([B(R1, U) for U in Us])
Z = np.array([[B(lambda s, T=T: np.exp(-s/T), U)/bw for U, bw in zip(Us, BW)] for T in Ts])
cmap = LinearSegmentedColormap.from_list('div', ['#1757ac', '#84b9f3', '#efefef', '#f6a57c', '#b3470f'])
fig, ax = plt.subplots(figsize=(3.5, 2.7)); ax.grid(False)
pc = ax.pcolormesh(Us, Ts, np.log10(Z), cmap=cmap, norm=TwoSlopeNorm(0, -1, 1.5), shading='auto', rasterized=True)
cs = ax.contour(Us, Ts, Z, levels=[1, 2, 5], colors=INK, linewidths=.6); ax.clabel(cs, fmt=lambda v: f'{v:g}×', fontsize=6)
Teq = [brentq(lambda T: T*(1-np.exp(-U/T)) - quad(R1, 0, U)[0], 1e-2, 1e7) for U in Us]
ax.plot(Us, Teq, color=INK, ls='--', lw=1, label='Exponential with equal mean life')
for U, T in ((5, 10), (7, 20), (10, 20)): ax.plot(U, T, 'o', ms=4, mfc='white', mec=INK, mew=1)
ax.plot([], [], 'o', ms=4, mfc='white', mec=INK, label='Textbook cases (Maral & Bousquet)')
ax.set(yscale='log', xlabel='Design lifetime U (years)', ylabel='Assumed MTTF of exponential model (years)')
cb = fig.colorbar(pc, ax=ax, pad=.02); cb.set_ticks(np.log10([.1, .2, .5, 1, 2, 5, 10, 30])); cb.set_ticklabels(['0.1', '0.2', '0.5', '1', '2', '5', '10', '30'])
cb.set_label('Unavailability ratio: exponential / on-orbit Weibull', color=INK2); cb.outline.set_visible(False)
for (U,T),lb in zip(((5,10),(7,20),(10,20)),('U5/T10','U7/T20','U10/T20')): ax.annotate(lb,(U,T),xytext=(4,-7),textcoords='offset points',fontsize=5.5,color=INK)
ax.legend(loc='upper center', bbox_to_anchor=(.5,-.2), fontsize=6, ncol=1); save(fig, 'Fig3_error_heatmap')
# ---------- Fig 3: LEO plane spares
E3 = json.load(open(D+'/e3_results.json')); HY = 8766
lab = {'M1 Weibull': ('M1: Weibull', 'M1', '-', 'o'), 'M2 Mixture': ('M2: mixture', 'M2', '--', 's'),
       'M0a Exp equal tau (T=61.1)': ('M0a: exp., equal mean life', 'M0a', '-.', '^'), 'M0b Exp textbook (T=10)': ('M0b: exp., textbook', 'M0b', ':', 'D')}
fig, axs = plt.subplots(1, 2, figsize=(7.0, 2.6), sharey=True)
for ax, tr_ in zip(axs, ('0.25', '0.5')):
    for key, (lb, c, ls, mk) in lab.items():
        v = E3[f'{key} | tr={tr_}']; u = np.maximum(1-np.array(v['A']), 1e-7)*HY
        ax.plot(range(4), u, color=C[c], ls=ls, marker=mk, ms=4.5, mec='white', mew=.8, label=lb)
    for tgt, nm in ((.99, '99%'), (.995, '99.5%'), (.999, '99.9%')):
        ax.axhline((1-tgt)*HY, color=INK2, lw=.6, ls=(0, (4, 3))); ax.text(3.33, (1-tgt)*HY*1.12, nm, ha='right', va='bottom', fontsize=6, color=INK2)
    ax.set(yscale='log', xticks=range(4), xlim=(-.15, 3.35), ylim=(0.05, 8000), xlabel='In-orbit spares per plane (k)', title=f'Replacement time t$_r$ = {tr_} y')
axs[0].set_ylabel('Plane outage (hours/year)'); axs[0].legend(loc='lower left', fontsize=6.3)
save(fig, 'Fig4_leo_spares')
# ---------- Fig 4: tornado
S = json.load(open(D+'/rq3_sensitivity_results.json'))
nm = {'tr': 'Replacement time t$_r$', 'beta': 'Weibull shape β (±20%)', 'theta': 'Weibull scale θ (±50%)', 'U': 'Design lifetime U', 'p': 'Launch success p'}
fig, axs = plt.subplots(1, 2, figsize=(7.0, 2.3))
for ax, (case, title) in zip(axs, (('GEO (k=0)', 'GEO slot, no spare (U = 15 y)'), ('LEO plane 22+1', 'LEO plane 22 + 1 spare (U = 5 y)'))):
    base, rows = S[case]['base'], S[case]['rows'][::-1]; ax.grid(axis='y', visible=False)
    for i, (par, lo, hi, ylo, yhi, _) in enumerate(rows):
        for y, col in ((ylo, C['M1']), (yhi, C['M2'])):
            ax.barh(i, y-base, left=base, height=.62, color=col, edgecolor='white', linewidth=1)
        fl = lambda v: f'{v:.2f}' if par=='beta' else (f'{v:.0f}' if par=='theta' else f'{v:g}')
        ax.text(min(ylo, yhi)-base*0.03, i, fl(lo if ylo < yhi else hi), ha='right', va='center', fontsize=6, color=INK2)
        ax.text(max(ylo, yhi)+base*0.03, i, fl(hi if ylo < yhi else lo), ha='left', va='center', fontsize=6, color=INK2)
    ax.axvline(base, color=INK, lw=.8); ax.set(yticks=range(len(rows)), yticklabels=[nm[r[0]] for r in rows], title=title, xlabel='Outage (hours/year)')
    ax.margins(x=.18)
from matplotlib.patches import Patch
fig.tight_layout(); fig.legend(handles=[Patch(color=C['M1'],label='Parameter at low end of range'),Patch(color=C['M2'],label='Parameter at high end of range')], loc='lower center', ncol=2, fontsize=6.5, bbox_to_anchor=(.5,-.06)); save(fig, 'Fig6_tornado')
print('ok')
