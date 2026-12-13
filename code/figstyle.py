"""Shared figure style: 160 mm wide figures (Word text width), >= 8 pt text, colour-blind-safe palette."""
import os, numpy as np, matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

fams = {f.name for f in fm.fontManager.ttflist}
FONT = next((f for f in ('Times New Roman', 'Liberation Serif', 'Nimbus Roman', 'DejaVu Serif') if f in fams), 'serif')
mpl.rcParams.update({
    'font.family': 'serif', 'font.serif': [FONT], 'font.size': 8, 'axes.labelsize': 8.5, 'axes.titlesize': 8.5,
    'xtick.labelsize': 8, 'ytick.labelsize': 8, 'legend.fontsize': 8, 'legend.frameon': False,
    'axes.linewidth': 0.7, 'xtick.major.width': 0.7, 'ytick.major.width': 0.7, 'xtick.minor.width': 0.45,
    'ytick.minor.width': 0.45, 'xtick.major.size': 3.2, 'ytick.major.size': 3.2, 'xtick.minor.size': 1.8,
    'ytick.minor.size': 1.8, 'xtick.top': True, 'ytick.right': True, 'xtick.direction': 'in', 'ytick.direction': 'in',
    'xtick.minor.visible': False, 'ytick.minor.visible': False, 'lines.linewidth': 1.3, 'lines.markersize': 4.6,
    'lines.markeredgewidth': 0.7, 'pdf.fonttype': 42, 'ps.fonttype': 42, 'savefig.dpi': 600, 'mathtext.fontset': 'stix',
    'figure.dpi': 150, 'axes.labelpad': 2.5, 'legend.handlelength': 2.0, 'legend.labelspacing': 0.35})

# Okabe-Ito colour-blind-safe palette; semantic use: blue = lithiation / bounded, vermillion = delithiation / constant flux
BL = '#0072B2'; VM = '#D55E00'; GN = '#009E73'; SK = '#56B4E9'; YL = '#E69F00'; PU = '#CC79A7'
GY = '#595959'; BK = '#000000'
T_GY = '#E6E6E6'; T_GN = '#CFEBE1'; T_BL = '#D4E6F4'
MM = 1 / 25.4
W = 160  # mm


def newfig(w, h):
    f = plt.figure(figsize=(w * MM, h * MM)); f._W, f._H = w, h; return f


def axmm(f, x, y, w, h, **kw):
    """axes from lower-left corner (x, y) in mm"""
    return f.add_axes([x / f._W, y / f._H, w / f._W, h / f._H], **kw)


def PL(f, s, x, y):
    """panel label at position (mm) from lower-left"""
    f.text(x / f._W, y / f._H, f'({s})', fontsize=10, fontweight='bold', family='serif', ha='left', va='bottom')


def log_ticks(ax, axis, ticks, labels=None):
    labels = labels or [str(t) for t in ticks]
    if axis == 'x': ax.set_xticks(ticks); ax.set_xticklabels(labels); ax.xaxis.set_minor_locator(plt.NullLocator())
    else: ax.set_yticks(ticks); ax.set_yticklabels(labels); ax.yaxis.set_minor_locator(plt.NullLocator())


def audit(f, name):
    """report text/text, text/legend, text-or-legend/data and out-of-figure overlaps"""
    f.canvas.draw(); r = f.canvas.get_renderer(); issues = []
    items = []
    for ax in f.axes:
        for t in ax.texts:
            if t.get_text().strip() and t.get_visible(): items.append((f'text "{t.get_text()[:28]}"', t.get_window_extent(r), ax))
        lg = ax.get_legend()
        if lg is not None: items.append(('legend', lg.get_window_extent(r), ax))
        for t in getattr(ax, '_clab_texts', []): items.append((f'clabel "{t.get_text()}"', t.get_window_extent(r), ax))
    for t in f.texts:
        if t.get_text().strip(): items.append((f'figtext "{t.get_text()[:20]}"', t.get_window_extent(r), None))
    for lg in f.legends: items.append(('figure legend', lg.get_window_extent(r), None))
    fb = f.bbox
    for n, b, ax in items:
        if b.x0 < fb.x0 - 1 or b.y0 < fb.y0 - 1 or b.x1 > fb.x1 + 1 or b.y1 > fb.y1 + 1: issues.append(f'{n} outside figure')
    for i in range(len(items)):
        for j in range(i + 1, len(items)):
            a, b = items[i][1], items[j][1]
            if a.x0 < b.x1 - 1 and b.x0 < a.x1 - 1 and a.y0 < b.y1 - 1 and b.y0 < a.y1 - 1:
                issues.append(f'overlap: {items[i][0]} / {items[j][0]}')
    # data lines / markers under text or legend
    for n, b, ax in items:
        if ax is None: continue
        bb = b.expanded(1.0, 1.0)
        for ln in ax.lines:
            xy = ln.get_xydata()
            if len(xy) < 1: continue
            try:
                tr = ln.get_transform()
                pts = tr.transform(xy)
            except Exception: continue
            dense = []
            for k in range(len(pts) - 1):
                if ln.get_linestyle() in ('None', '', ' ') : break
                dense.append(np.linspace(pts[k], pts[k + 1], 40))
            if dense: pts = np.vstack([pts] + dense)
            if not np.all(np.isfinite(pts)): pts = pts[np.all(np.isfinite(pts), axis=1)]
            if ln.get_label().startswith('_') is False and False: pass
            inside = (pts[:, 0] > bb.x0) & (pts[:, 0] < bb.x1) & (pts[:, 1] > bb.y0) & (pts[:, 1] < bb.y1)
            # ignore the axes-spanning reference lines drawn by axhline/axvline only when text sits beside them (still reported)
            if inside.any(): issues.append(f'data line crosses {n}')
        for col in ax.collections:
            try: off = col.get_offsets()
            except Exception: continue
            if len(off) and hasattr(col, 'get_offset_transform') and col.__class__.__name__ == 'PathCollection':
                pts = col.get_offset_transform().transform(off)
                inside = (pts[:, 0] > bb.x0) & (pts[:, 0] < bb.x1) & (pts[:, 1] > bb.y0) & (pts[:, 1] < bb.y1)
                if inside.any(): issues.append(f'scatter points under {n}')
    print(f'[{name}] ' + ('no overlaps found' if not issues else f'{len(issues)} issue(s)'))
    for s in sorted(set(issues)): print('   -', s)
    return issues


def save(f, name, outdir='figures'):
    from PIL import Image
    os.makedirs(outdir, exist_ok=True)
    f.savefig(f'{outdir}/{name}.pdf'); f.savefig(f'{outdir}/{name}.png', dpi=300)
    f.savefig(f'{outdir}/{name}_600.png', dpi=600)
    Image.open(f'{outdir}/{name}_600.png').convert('RGB').save(f'{outdir}/{name}.tif', dpi=(600, 600), compression='tiff_lzw')
    os.remove(f'{outdir}/{name}_600.png'); plt.close(f)
