from figstyle import *
import json, sys
from matplotlib.patches import Circle, FancyArrowPatch
from matplotlib.colors import LogNorm
from scipy.interpolate import RegularGridInterpolator
AUDIT = '--audit' in sys.argv
Rz = json.load(open('results.json')); S = json.load(open('stats.json')); F1 = Rz['fig1']
def done(f, name):
    if AUDIT: audit(f, name)
    save(f, name)

# =============================================================== Figure 1: model and saturation bound
f = newfig(W, 122)
a0 = axmm(f, 0, 78, W, 44); a0.axis('off')
n = 500; xg = np.linspace(-1, 1, n); X, Y = np.meshgrid(xg, xg); Rr = np.hypot(X, Y)
cprof = np.interp(Rr, np.array(F1['rc']), np.array(F1['c_bd']))
im = a0.imshow(cprof, extent=(-1, 1, -1, 1), origin='lower', cmap='Blues', vmin=0, vmax=1.05, zorder=1, interpolation='bilinear')
im.set_clip_path(Circle((0, 0), 1, transform=a0.transData))
a0.add_patch(Circle((0, 0), 1, fill=False, ec=BK, lw=1.2, zorder=3))
rp = F1['rp']
a0.add_patch(Circle((0, 0), rp, fill=False, ec=BK, lw=0.9, ls=(0, (4, 2)), zorder=3))
for th in np.deg2rad(22.5 + 45 * np.arange(8)):
    a0.add_patch(FancyArrowPatch((1.50 * np.cos(th), 1.50 * np.sin(th)), (1.08 * np.cos(th), 1.08 * np.sin(th)),
                                 arrowstyle='-|>', mutation_scale=8, color=VM, lw=1.2, zorder=4))
a0.text(0, 1.74, 'lithium flux $j_n$', ha='center', va='center', color=VM, fontsize=8.5)
tha = np.deg2rad(180)
a0.add_patch(FancyArrowPatch((0, 0), (np.cos(tha), np.sin(tha)), arrowstyle='-|>', mutation_scale=7, color=BK, lw=0.9, zorder=5, shrinkA=0, shrinkB=0))
a0.text(1.26 * np.cos(tha), 1.26 * np.sin(tha), '$R$', fontsize=9.5, ha='center', va='center')
thp = np.deg2rad(125)
a0.add_patch(FancyArrowPatch((0, 0), (rp * np.cos(thp), rp * np.sin(thp)), arrowstyle='-|>', mutation_scale=6, color=BK, lw=0.9, zorder=5, shrinkA=0, shrinkB=0))
a0.text((rp + 0.17) * np.cos(thp), (rp + 0.17) * np.sin(thp), '$r_p$', fontsize=9.5, ha='center', va='center', zorder=6)
a0.plot([0], [0], 'o', color=BK, ms=2.4, zorder=6)
def leader(ang, r0, txt):
    a = np.deg2rad(ang); p0 = (r0 * np.cos(a), r0 * np.sin(a)); p1 = (1.75 * np.cos(a), 1.75 * np.sin(a)); p2 = (2.4, p1[1])
    a0.plot([p0[0], p1[0], p2[0]], [p0[1], p1[1], p2[1]], color=BK, lw=0.7, zorder=7, solid_capstyle='butt')
    a0.plot([p0[0]], [p0[1]], 'o', color=BK, ms=2.4, zorder=8)
    a0.text(2.55, p2[1], txt, fontsize=8.5, va='center', ha='left')
leader(45, 0.2, 'elastic core ($r<r_p$): $\\sigma_\\theta>0$ (tension)')
leader(0, 0.68, 'plastic shell ($r_p<r<R$): $|\\sigma_\\theta-\\sigma_r|=\\sigma_Y$')
leader(-45, 1.0, 'surface ($r=R$): $c_s\\leq c_{max}$ (saturation bound)')
cb = a0.inset_axes([0.78, 0.40, 0.19, 0.09])
cb.imshow(np.linspace(0, 1.05, 100)[None, :], aspect='auto', cmap='Blues', vmin=0, vmax=1.05, extent=(0, 1.05, 0, 1))
cb.set_yticks([]); cb.set_xticks([0, 1]); cb.set_xticklabels(['0', '$c_{max}$']); cb.tick_params(length=2.5, top=False, which='both')
cb.text(0.5, 1.35, 'concentration $c$', transform=cb.transAxes, ha='center', va='bottom', fontsize=8.5)
a0.set_xlim(-2.0, 11.56); a0.set_ylim(-1.9, 1.9); a0.set_aspect('equal', adjustable='box')
PL(f, 'a', 1, 118)

b = axmm(f, 15, 11, 62, 38); c = axmm(f, 94, 11, 62, 38)
x = np.array(F1['rc']); xs = np.append(x, 1.0)
b.axhspan(1, 1.65, color=T_GY, lw=0); b.axhline(1, color=GY, lw=0.6, ls=':')
b.plot(xs, np.append(F1['c_cf'], F1['cs_cf']), color=VM, ls='--', label='constant flux')
b.plot(xs, np.append(F1['c_bd'], F1['cs_bd']), color=BL, label='saturation-bounded')
b.plot([1], [F1['cs_cf']], 'o', color=VM, ms=4.2); b.plot([x[-1]], [F1['cell_cf']], 'o', mfc='w', color=VM, ms=4.2)
b.plot([1], [1.0], 'o', color=BL, ms=4.2); b.plot([x[-1]], [F1['cell_bd']], 'o', mfc='w', color=BL, ms=4.2)
b.set_xlim(0, 1.02); b.set_ylim(0, 1.65); b.set_xlabel('radius $r/R$'); b.set_ylabel('concentration $c/c_{max}$')
b.text(0.04, 1.54, 'unphysical region, $c>c_{max}$', color=GY, fontsize=8)
b.text(0.04, 1.37, f"constant flux: surface {F1['cs_cf']:.2f}, cell {F1['cell_cf']:.2f}", color=VM, fontsize=8)
b.text(0.04, 1.20, f"bounded: surface {1.0:.2f}, cell {F1['cell_bd']:.2f}", color=BL, fontsize=8)
hs = [Line2D([], [], color=VM, ls='--'), Line2D([], [], color=BL),
      Line2D([], [], color=BK, marker='o', ls='', ms=4.2), Line2D([], [], color=BK, marker='o', mfc='w', ls='', ms=4.2)]
b.legend(hs, ['constant flux', 'saturation-bounded', 'surface value, $r=R$', 'last cell centre'], loc='lower left', bbox_to_anchor=(0, 1.03), ncol=1)
PL(f, 'b', 2, 70)
r = np.array(F1['r'])
c.axhspan(-F1['sY'], F1['sY'], color=T_GY, lw=0); c.axhline(F1['E'], color=GY, ls=':', lw=0.9); c.axhline(-F1['E'], color=GY, ls=':', lw=0.9)
c.plot(r, F1['st_cf'], color=VM, ls='--'); c.plot(r, F1['st_el_bd'], color=BL); c.plot(r, F1['st_cs_bd'], color=GN)
c.set_xlim(0, 1); c.set_ylim(-125, 110); c.set_xlabel('radius $r/R$'); c.set_ylabel('hoop stress $\\sigma_\\theta$ (GPa)')
hs = [Line2D([], [], color=VM, ls='--'), Line2D([], [], color=BL), Line2D([], [], color=GN), Line2D([], [], color=GY, ls=':'), Patch(color=T_GY)]
c.legend(hs, ['elastic, constant flux', 'elastic, bounded', 'core–shell, bounded', '$\\pm E$ (Young’s modulus)', 'yield band $\\pm\\sigma_Y$'],
         loc='lower left', bbox_to_anchor=(0, 1.03), ncol=1)
PL(f, 'c', 81, 70)
done(f, 'Fig01_model_saturation')

# =============================================================== Figure 2: dynamics and convergence
f = newfig(W, 64)
a = axmm(f, 13, 11, 38, 34); b = axmm(f, 69, 11, 38, 34); c = axmm(f, 121, 11, 38, 34)
t = np.array(F1['hist_t']); J = np.array(F1['hist_J']); ts = F1['t_switch'] / 60
a.axvspan(ts, t.max(), color=T_GY, lw=0); a.axhline(1, color=GY, ls='--', lw=0.9)
a.plot(t, J, color=BL); a.set_xlim(0, t.max()); a.set_ylim(0, 1.5); a.set_xlabel('time (min)'); a.set_ylabel('delivered / nominal flux')
a.legend([Line2D([], [], color=BL), Line2D([], [], color=GY, ls='--'), Patch(color=T_GY)], ['delivered flux', 'nominal 1C', 'surface at bound'],
         loc='lower left', bbox_to_anchor=(-0.02, 1.03), ncol=1)
cv = Rz['conv']; Ns = [50, 100, 200, 400]; cen = [cv[str(k)]['centre'] for k in Ns]
p = np.log2((cen[0] - cen[1]) / (cen[1] - cen[2]))
b.plot(Ns, cen, 'o-', color=BL); b.set_xscale('log', base=2); log_ticks(b, 'x', Ns); b.set_xlim(40, 520); b.set_ylim(4.0288, 4.0475)
b.set_xlabel('grid cells $N$'); b.set_ylabel('centre hoop stress (GPa)')
offs = {50: (0, 5, 'center'), 100: (6, 3, 'left'), 200: (0, 6, 'center'), 400: (0, -12, 'center')}
for k, v in zip(Ns, cen):
    dx, dy, ha = offs[k]; b.annotate(f'{v:.4f}', (k, v), textcoords='offset points', xytext=(dx, dy), fontsize=8, ha=ha, va='bottom')
b.text(0.97, 0.97, f'observed order\n$p$ = {p:.2f}', transform=b.transAxes, fontsize=8.5, ha='right', va='top')
err = [abs(cv[str(k)]['cell_delith'] - 1.5) * 1e3 for k in Ns]
c.loglog(Ns, err, 's-', color=VM); c.loglog(Ns, [0.55 * err[0] * Ns[0] / k for k in Ns], ':', color=GY)
c.set_xlim(40, 520); log_ticks(c, 'x', Ns); log_ticks(c, 'y', [2, 5, 10, 20, 40]); c.set_ylim(1.8, 45)
c.set_xlabel('grid cells $N$'); c.set_ylabel('$|\\sigma_\\theta-\\sigma_Y|$ (MPa)')
c.legend([Line2D([], [], color=VM, marker='s'), Line2D([], [], color=GY, ls=':')], ['last-cell value', 'slope $\\propto N^{-1}$'],
         loc='lower left', bbox_to_anchor=(-0.02, 1.03), ncol=1)
PL(f, 'a', 1, 57); PL(f, 'b', 57, 57); PL(f, 'c', 109, 57)
done(f, 'Fig02_convergence')

# =============================================================== Figure 3: silicon critical size
f = newfig(W, 112)
a = axmm(f, 17, 64, 58, 42); b = axmm(f, 113, 64, 43, 42); c = axmm(f, 17, 12, 58, 34)
Cs = np.array([0.5, 1, 2, 3, 5]); Ds = np.array([1e-17, 3e-17, 1e-16, 3e-16, 1e-15]); Z = np.array(S['grid_Dc'])
interp = RegularGridInterpolator((np.log(Cs), np.log(Ds)), np.log(Z), method='linear')
cc = np.linspace(np.log(0.5), np.log(5), 220); dd = np.linspace(np.log(1e-17), np.log(1e-15), 220)
CC, DD = np.meshgrid(cc, dd, indexing='ij'); ZZ = np.exp(interp(np.stack([CC, DD], -1)))
pm = a.pcolormesh(np.exp(CC), np.exp(DD), ZZ, shading='auto', cmap='viridis', norm=LogNorm(Z.min(), Z.max()), rasterized=True)
cs = a.contour(np.exp(CC), np.exp(DD), ZZ, levels=[300, 500, 1200], colors='w', linewidths=0.8)
a.clabel(cs, fmt='%d nm', fontsize=8, inline=True, inline_spacing=6)
c8 = a.contour(np.exp(CC), np.exp(DD), ZZ, levels=[870], colors='k', linewidths=1.3, linestyles='--')
a.clabel(c8, fmt='870 nm', fontsize=8, inline=True, inline_spacing=6, manual=[(2.0, 4.1e-16)])
a.set_xscale('log'); a.set_yscale('log'); a.minorticks_off(); log_ticks(a, 'x', [0.5, 1, 2, 5]); log_ticks(a, 'y', [1e-17, 1e-16, 1e-15], ['$10^{-17}$', '$10^{-16}$', '$10^{-15}$'])
a.set_xlabel('nominal C-rate'); a.set_ylabel('$D$ (m$^2$ s$^{-1}$)')
cax = axmm(f, 79, 64, 3.2, 42); cb = f.colorbar(pm, cax=cax); cb.set_label('lithiation $D_c$ (nm)', fontsize=8.5)
cb.set_ticks([300, 500, 1000, 2000]); cb.set_ticklabels(['300', '500', '1000', '2000']); cb.ax.minorticks_off()
rates = np.array([r_ for r_, _ in S['si_tab']]); Dc = np.array([d_ for _, d_ in S['si_tab']])
fit = S['si_lith']; xx = np.geomspace(0.22, 5.5, 50); Rst = 2 * S['Rstar'] * 1e9
b.axhspan(150, 200, color=T_GN, lw=0); b.axhline(870, color=BK, ls='--', lw=1.0); b.axhline(Rst, color=VM, ls=':', lw=1.4)
b.plot(xx, fit['kappa'] * xx ** fit['n'], color=BL, lw=1.2); b.plot(rates, Dc, 'o', color=BL)
b.set_xscale('log'); b.set_yscale('log'); b.set_xlim(0.22, 5.8); b.set_ylim(100, 2600); log_ticks(b, 'x', [0.25, 0.5, 1, 2, 5]); log_ticks(b, 'y', [100, 200, 500, 1000, 2000])
b.set_xlabel('nominal C-rate'); b.set_ylabel('critical diameter $D_c$ (nm)')
A = json.load(open('job_A.json')); soc = [0.25, 0.5, 0.75]; dv = [2e9 * A['soc'][str(s)] for s in soc]
c.plot(soc, dv, 'o-', color=BL); c.axhline(Rst, color=VM, ls=':', lw=1.4)
c.set_ylim(0, 1600); c.set_xlim(0.2, 0.8); c.set_xticks(soc); c.set_xlabel('state of charge'); c.set_ylabel('$D_c$ (nm)')
hs = [Line2D([], [], color=BL, marker='o'), Line2D([], [], color=BL), Line2D([], [], color=VM, ls=':', lw=1.4),
      Line2D([], [], color=BK, ls='--'), Patch(color=T_GN)]
f.legend(hs, ['lithiation, simulation', 'power-law fit, $D_c\\propto C^{%.3f}$' % fit['n'], 'delithiation (surface mode), $2R^{*}$',
              'a-Si: no fracture up to 870 nm', 'c-Si fracture onset'], loc='center left', bbox_to_anchor=(90 / W, 28 / 112),
         title='key to (b) and (c)', title_fontsize=8, alignment='left', frameon=False)
PL(f, 'a', 1, 106); PL(f, 'b', 97, 106); PL(f, 'c', 1, 50)
done(f, 'Fig03_silicon_critical_size')

# =============================================================== Figure 4: graphite
f = newfig(W, 66)
a = axmm(f, 15, 11, 60, 38); b = axmm(f, 95, 11, 60, 38)
g = np.array(S['gr_tab']); a.axhspan(5, 20, color=T_GY, lw=0)
a.plot(g[:, 0], g[:, 1], 'o-', color=BL); a.plot(g[:, 0], g[:, 2], 's-', color=VM)
a.set_xscale('log'); a.set_yscale('log'); log_ticks(a, 'x', [0.25, 0.5, 1, 2, 5]); a.set_ylim(4, 110); log_ticks(a, 'y', [5, 10, 20, 50, 100])
a.set_xlabel('nominal C-rate'); a.set_ylabel('critical diameter $D_c$ (µm)')
a.text(0.27, 9.0, 'commercial range, 5–20 µm', fontsize=8, color=GY)
a.legend([Line2D([], [], color=BL, marker='o'), Line2D([], [], color=VM, marker='s'), Patch(color=T_GY)],
         ['lithiation', 'delithiation, $D_c\\propto C^{%.3f}$' % S['gr_delith']['n'], 'commercial diameter range'], loc='lower left', bbox_to_anchor=(-0.02, 1.03), ncol=1)
ratio = np.array(S['gr_ratio']); b.axhspan(0.6, 1.0, color=T_GY, lw=0); b.axhline(1, color=GY, ls=':', lw=0.9)
b.plot(g[:, 0], ratio, 'o-', color=BK); b.set_xscale('log'); log_ticks(b, 'x', [0.25, 0.5, 1, 2, 5]); b.set_ylim(0.6, 1.08)
b.annotate(f'{ratio[0]:.2f}', (g[0, 0], ratio[0]), textcoords='offset points', xytext=(2, -11), fontsize=8, ha='left')
b.annotate(f'{ratio[-1]:.2f}', (g[-1, 0], ratio[-1]), textcoords='offset points', xytext=(-3, -11), fontsize=8, ha='right')
b.text(0.04, 0.05, 'delithiation governs', transform=b.transAxes, fontsize=8, color=GY)
b.set_xlabel('nominal C-rate'); b.set_ylabel('$R_c^{\\,\\mathrm{delith}}\\,/\\,R_c^{\\,\\mathrm{lith}}$')
PL(f, 'a', 1, 61); PL(f, 'b', 81, 61)
done(f, 'Fig04_graphite')
print('figs 1-4 ok')
