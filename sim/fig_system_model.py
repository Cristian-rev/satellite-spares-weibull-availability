import sys, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Circle, FancyArrowPatch
OUT = sys.argv[1]; INK, INK2, AX = '#191919', '#666666', '#c2c2c2'
UP, DOWN, PLAN, SP = '#257de0', '#f47230', '#00b894', '#9dc8f7'
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 7.5})
fig = plt.figure(figsize=(7.0, 3.3))
# (a) timeline of one orbital slot
ax = fig.add_axes([0.04, 0.50, 0.92, 0.45]); ax.set_xlim(0, 30); ax.set_ylim(-1.7, 2.2); ax.axis('off')
ax.set_title('(a) Renewal cycle of one orbital slot', loc='left', fontsize=8.5, color=INK)
segs = [(0, 9.5, 'up', 'Satellite 1 operating\nlife X₁ ~ R(t), X₁ ≥ U'), (9.5, 0.0, 'plan', ''),
        (9.5, 4.0, 'up', 'Satellite 2\nX₂ < U'), (13.5, 4.6, 'down', 'Outage D = t$_r$·G\nG ~ Geometric(p)'),
        (18.1, 8.5, 'up', 'Satellite 3 operating'), (26.6, 3.2, 'up', '…')]
for x, w, k, lab in segs:
    if k == 'plan': continue
    col = {'up': UP, 'down': DOWN}[k]
    ax.add_patch(FancyBboxPatch((x+.05, 0), w-.1, 1, boxstyle='round,pad=0,rounding_size=0.15', fc=col, ec='white', lw=1.5))
    ax.text(x+w/2, .5, lab, ha='center', va='center', color='white' if k != 'down' else INK, fontsize=6.6)
ax.annotate('', (30, -.25), (0, -.25), arrowprops=dict(arrowstyle='->', color=AX, lw=1)); ax.text(30, -.6, 'time', ha='right', color=INK2, fontsize=6.5)
ax.plot([9.5, 9.5], [-.25, 1.55], color=PLAN, lw=1.6); ax.text(9.3, 1.65, 'End of design life U:\nplanned replacement, no outage', ha='right', va='bottom', color=INK, fontsize=6.3)
ax.plot([13.5, 13.5], [-.25, 1.55], color=DOWN, lw=1.6); ax.text(13.7, 1.65, 'Random failure:\nreplacement launched', ha='left', va='bottom', color=INK, fontsize=6.3)
ax.annotate('', (0, -1.05), (9.5, -1.05), arrowprops=dict(arrowstyle='<->', color=INK2, lw=.8)); ax.text(4.75, -1.45, 'up-time = min(X, U)', ha='center', color=INK2, fontsize=6.3)
ax.annotate('', (13.5, -1.05), (18.1, -1.05), arrowprops=dict(arrowstyle='<->', color=INK2, lw=.8)); ax.text(15.8, -1.45, 'down-time', ha='center', color=INK2, fontsize=6.3)
# (b) LEO plane with spares
bx = fig.add_axes([0.04, 0.0, 0.92, 0.44]); bx.set_xlim(0, 30); bx.set_ylim(-0.7, 2.6); bx.axis('off')
bx.set_title('(b) Orbital plane: N active slots + k in-orbit spares (service available while ≥ N satellites operate)', loc='left', fontsize=8.5, color=INK)
xs = [1.2 + i*1.5 for i in range(11)]
for i, x in enumerate(xs):
    if i == 8: bx.text(x, .7, '…', ha='center', va='center', fontsize=10, color=INK2); continue
    failed = i == 4
    bx.scatter([x],[.7], s=340, c=DOWN if failed else UP, edgecolors='white', linewidths=1.2, zorder=3)
    bx.text(x, .7, '×' if failed else {9:'N−1',10:'N'}.get(i, str(i+1)), ha='center', va='center', zorder=4, color=INK if failed else 'white', fontsize=5.6 if i == 9 else 7, weight='bold')
for j, x in enumerate((19.5, 21.0, 22.5)):
    bx.scatter([x],[.7], s=340, c=SP, edgecolors=UP, linewidths=1.2, linestyle='--', zorder=3); bx.text(x, .7, f's{j+1}', ha='center', va='center', zorder=4, color=INK, fontsize=6.8)
bx.text(8.7, -.35, 'N active satellites', ha='center', color=INK2, fontsize=6.5); bx.text(21.0, -.35, 'k spares (age in orbit)', ha='center', color=INK2, fontsize=6.5)
bx.add_patch(FancyArrowPatch((19.5, 1.25), (xs[4], 1.25), connectionstyle='arc3,rad=.25', arrowstyle='->', mutation_scale=9, color=INK, lw=.9))
bx.text(12.6, 2.25, 'spare takes over immediately', ha='center', color=INK, fontsize=6.4)
bx.text(24.2, .95, 'Plane outage occurs only when\nmore than k satellites are\ndown simultaneously; each\nfailed unit is replaced after\nD = t$_r$·G', ha='left', va='center', color=INK, fontsize=6.4)
for ext, kw in (('tiff', dict(dpi=800, pil_kwargs={'compression': 'tiff_lzw'})), ('png', dict(dpi=200))):
    fig.savefig(f'{OUT}/Fig1_system_model.{ext}', bbox_inches='tight', facecolor='white', **kw)
