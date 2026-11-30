import sys, json, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm
from matplotlib.patches import Patch
D, OUT = sys.argv[1], sys.argv[2]; r = json.load(open(D+'/e3_decision_map.json')); TR, US = r['TR'], r['US']
INK, INK2 = '#191919', '#666666'
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 8, 'axes.labelcolor': INK2, 'xtick.color': INK2, 'ytick.color': INK2})
cmap = ListedColormap(['#efefef', '#f6a57c', '#b3470f']); norm = BoundaryNorm([-.5, .5, 1.5, 2.5], 3)
fig, axs = plt.subplots(1, 2, figsize=(7.0, 3.0), sharey=True)
for ax, tgt in zip(axs, ('0.99', '0.999')):
    W, E = np.array(r[f'weib_{tgt}']), np.array(r[f'exp_{tgt}']); Dd = E - W
    ax.imshow(Dd, cmap=cmap, norm=norm, origin='lower', aspect='auto')
    for i in range(len(US)):
        for j in range(len(TR)):
            txt = f'{W[i,j]}' if Dd[i,j] == 0 else f'{W[i,j]}→{E[i,j]}'
            ax.text(j, i, txt, ha='center', va='center', fontsize=6.5, color='white' if Dd[i,j] >= 2 else INK, weight='bold' if Dd[i,j] else 'normal')
    ax.set_xticks(range(len(TR)), [f'{t:g}' for t in TR]); ax.set_yticks(range(len(US)), US)
    ax.set_xticks(np.arange(-.5, len(TR)), minor=True); ax.set_yticks(np.arange(-.5, len(US)), minor=True)
    ax.grid(which='minor', color='white', lw=1.5); ax.tick_params(which='minor', length=0)
    for s in ax.spines.values(): s.set_visible(False)
    pct = 100*(Dd > 0).mean()
    ax.set_title(f'Target plane availability {float(tgt)*100:g}%  ({pct:.0f}% of cells change)', fontsize=8.5, color=INK)
    ax.set_xlabel('Replacement time t$_r$ (years)')
axs[0].set_ylabel('Design lifetime U (years)')
fig.legend(handles=[Patch(color='#efefef', label='Same decision (k from on-orbit Weibull)'), Patch(color='#f6a57c', label='Exponential model asks for +1 spare (k$_W$→k$_E$)')],
           loc='lower center', ncol=2, fontsize=6.8, frameon=False, bbox_to_anchor=(.5, -.07))
fig.tight_layout()
for ext, kw in (('tiff', dict(dpi=800, pil_kwargs={'compression': 'tiff_lzw'})), ('png', dict(dpi=200))):
    fig.savefig(f'{OUT}/Fig5_decision_map.{ext}', bbox_inches='tight', facecolor='white', **kw)
