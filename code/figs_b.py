from figstyle import *
import json, sys
from matplotlib.colors import LogNorm
from scipy.stats import gaussian_kde
AUDIT = '--audit' in sys.argv
Rz = json.load(open('results.json')); S = json.load(open('stats.json')); A = json.load(open('job_A.json'))
def done(f, name):
    if AUDIT: audit(f, name)
    save(f, name)

# =============================================================== Figure 5: heat transfer
F = 96485.33
mats = {'graphite': dict(R=8e-6, D=3.9e-14, cmax=26390, Om=3.17e-6, jn5=26390 * 8e-6 * 5 / 10800, rcp=1.8e6),
        'silicon': dict(R=3e-6, D=1e-16, cmax=278000, Om=1.08e-5, jn5=278000 * 3e-6 * 5 / 10800, rcp=1.7e6)}
f = newfig(W, 112)
a = axmm(f, 17, 62, 58, 42); b = axmm(f, 113, 62, 43, 42); c = axmm(f, 17, 12, 58, 34)
dT = np.linspace(10, 100, 200); al = np.geomspace(1e-6, 1e-5, 200); X, Y = np.meshgrid(dT, al); g = mats['graphite']
Z = 3 * Y * X / (g['Om'] * g['cmax'])
pm = a.pcolormesh(X, Y, Z, shading='auto', cmap='viridis', norm=LogNorm(1e-3, 1e-1), rasterized=True)
c1 = a.contour(X, Y, Z, levels=[0.0036], colors='w', linewidths=1.3, linestyles='--')
c2 = a.contour(X, Y, Z, levels=[0.01], colors='w', linewidths=1.0)
a.clabel(c1, fmt={0.0036: '0.36%'}, fontsize=8, inline=True, manual=[(75, 1.45e-6)])
a.clabel(c2, fmt={0.01: '1%'}, fontsize=8, inline=True, manual=[(40, 7e-6)])
a.plot([50], [2e-6], 'o', mfc='w', mec=BK, ms=5.5, mew=0.9)
a.set_yscale('log'); a.set_xlabel('temperature difference $\\Delta T$ (K)'); a.set_ylabel('$\\alpha$ (K$^{-1}$)')
log_ticks(a, 'y', [1e-6, 3e-6, 1e-5], ['$10^{-6}$', '$3\\times10^{-6}$', '$10^{-5}$'])
cax = axmm(f, 79, 62, 3.2, 42); cb = f.colorbar(pm, cax=cax); cb.set_label('thermal / chemical eigenstrain', fontsize=8.5)
cb.set_ticks([1e-3, 1e-2, 1e-1]); cb.set_ticklabels(['0.1%', '1%', '10%']); cb.ax.minorticks_off()
k = np.geomspace(1, 150, 60)
for nm, col in (('graphite', BL), ('silicon', VM)):
    m = mats[nm]; q = 3 * F * m['jn5'] * 0.1 / m['R']
    b.loglog(k, q * m['R'] ** 2 / (6 * k), color=col); c.loglog(k, m['rcp'] * m['D'] / k, color=col)
b.set_xlabel('conductivity $k$ (W m$^{-1}$ K$^{-1}$)'); b.set_ylabel('$\\Delta T_{\\mathrm{centre}}$ at 5C (K)')
log_ticks(b, 'x', [1, 10, 100]); log_ticks(b, 'y', [1e-8, 1e-7, 1e-6], ['$10^{-8}$', '$10^{-7}$', '$10^{-6}$'])
c.axhline(1, color=GY, ls='--', lw=1.0); c.set_ylim(1e-13, 10); c.set_xlabel('conductivity $k$ (W m$^{-1}$ K$^{-1}$)'); c.set_ylabel('$\\tau_{th}/\\tau_D$')
log_ticks(c, 'x', [1, 10, 100]); log_ticks(c, 'y', [1e-12, 1e-9, 1e-6, 1e-3, 1], ['$10^{-12}$', '$10^{-9}$', '$10^{-6}$', '$10^{-3}$', '$1$'])
f.legend([Line2D([], [], color=BL), Line2D([], [], color=VM), Line2D([], [], color=GY, ls='--'),
          Line2D([], [], color='k', ls='--', lw=1.3, alpha=0.0)],
         ['graphite', 'silicon', '$\\tau_{th}=\\tau_D$ (panel c)', ''], loc='center left', bbox_to_anchor=(95 / W, 29 / 112),
         title='key to (b) and (c)', title_fontsize=8, alignment='left')
PL(f, 'a', 1, 106); PL(f, 'b', 97, 106); PL(f, 'c', 1, 50)
done(f, 'Fig05_heat_transfer')

# =============================================================== Figure 6: temperature and sensitivity
f = newfig(W, 74)
a = axmm(f, 15, 12, 66, 56); b = axmm(f, 106, 12, 50, 56)
Tc = np.array([10, 25, 40, 60])
lo = [2 * A['temp'][f'0.3_{t}'] * 1e9 for t in Tc]; mid = [2 * A['temp'][f'0.4_{t}'] * 1e9 for t in Tc]; hi = [2 * A['temp'][f'0.6_{t}'] * 1e9 for t in Tc]
Tf = np.linspace(8, 62, 80); TK = Tf + 273.15
def Dc_pl(Ea):
    Dd = 1e-16 * np.exp(-Ea / 8.617333e-5 * (1 / TK - 1 / 298.15)); return 2 * 331.15 * (Dd / 1e-16) ** S['Dexp']['m']
a.fill_between(Tf, Dc_pl(0.3), Dc_pl(0.6), color=T_BL, lw=0); a.plot(Tf, Dc_pl(0.4), color=BL)
a.plot(Tc, mid, 'o', color=BL); a.plot(Tc, lo, '^', mfc='w', color=BL); a.plot(Tc, hi, 'v', mfc='w', color=BL)
a.axhline(870, color=BK, ls='--', lw=1.0)
a.set_xlabel('temperature (°C)'); a.set_ylabel('critical diameter $D_c$ (nm)'); a.set_xlim(8, 62); a.set_ylim(300, 2300)
hs = [Line2D([], [], color=BL), Patch(color=T_BL), Line2D([], [], color=BL, marker='o', ls=''), Line2D([], [], color=BL, marker='^', mfc='w', ls=''),
      Line2D([], [], color=BL, marker='v', mfc='w', ls=''), Line2D([], [], color=BK, ls='--')]
a.legend(hs, ['power law, $E_a$ = 0.4 eV', '$E_a$ = 0.3–0.6 eV', 'simulation, 0.4 eV', 'simulation, 0.3 eV', 'simulation, 0.6 eV', 'a-Si: no fracture up to 870 nm'],
         loc='upper left', ncol=1, handlelength=1.6)
sens = S['sens']; order = ['KIC', 'D', 'af', 'sY', 'E']; names = {'KIC': '$K_{IC}$', 'D': '$D$', 'af': '$a_f$', 'sY': '$\\sigma_Y$', 'E': '$E\\Omega$'}
for i, kk in enumerate(order[::-1]):
    e = sens[kk]['eps']; b.barh(i, e, color=BL if e > 0 else VM, height=0.6)
    b.text(e + (0.02 if e > 0 else -0.02), i, f'{e:+.2f}'.replace('-', '\u2212'), va='center', ha='left' if e > 0 else 'right', fontsize=8.5)
b.set_yticks(range(5)); b.set_yticklabels([names[k_] for k_ in order[::-1]], fontsize=9); b.axvline(0, color=BK, lw=0.7); b.set_xlim(-0.7, 0.75)
b.set_xlabel('elasticity $\\partial\\ln R_c/\\partial\\ln p$'); b.tick_params(axis='y', which='both', length=0)
PL(f, 'a', 1, 68); PL(f, 'b', 92, 68)
done(f, 'Fig06_temperature_sensitivity')

# =============================================================== Figure 7: uncertainty
mc = S['mc']; Dc = np.array(mc['Dc'])
Xs = []
for s_ in ('20260601', '20260602'): Xs += json.load(open(f'job_L128_{s_}.json'))['X']
Xs = np.array(Xs)
f = newfig(W, 76)
a = axmm(f, 14, 11, 28, 44); b = axmm(f, 57, 11, 36, 44); c = axmm(f, 108, 11, 34, 44)
kde = gaussian_kde(Dc); yy = np.linspace(Dc.min() * 0.95, Dc.max() * 1.02, 200); dens = kde(yy); dens = dens / dens.max() * 0.4
a.fill_betweenx(yy, -dens, dens, color=T_BL, lw=0); rng = np.random.default_rng(3)
a.plot(rng.uniform(-0.28, 0.28, len(Dc)), Dc, '.', color=BL, ms=3.0, alpha=0.7, mew=0)
a.plot([-0.16, 0.16], [mc['median']] * 2, color=BK, lw=1.8); a.plot([0, 0], [mc['p5'], mc['p95']], color=BK, lw=0.9)
a.axhline(870, color=BK, ls='--', lw=1.0); a.axhspan(150, 200, color=T_GN, lw=0)
a.set_xlim(-0.5, 0.5); a.set_xticks([]); a.set_ylim(0, 1400); a.set_ylabel('critical diameter $D_c$ (nm)')
sd = np.sort(Dc); b.step(sd, np.arange(1, len(sd) + 1) / len(sd), color=BL, where='post'); b.axvline(870, color=BK, ls='--', lw=1.0)
for q in (mc['p5'], mc['p95']): b.axvline(q, color=GY, ls=':', lw=0.9)
b.text(1000, 0.45, f"{100 * mc['frac870']:.0f}% of\nsamples\n< 870 nm", fontsize=8.5, va='center', ha='left')
b.set_xlim(300, 1500); b.set_ylim(0, 1.02); log_ticks(b, 'x', [500, 1000, 1500]); b.set_xlabel('critical diameter $D_c$ (nm)'); b.set_ylabel('cumulative probability')
sc = c.scatter(Xs[:, 0], Dc, c=Xs[:, 2], s=8, cmap='viridis', edgecolors='none'); c.axhline(870, color=BK, ls='--', lw=1.0)
c.set_xlabel('$\\log_{10}D$ (m$^2$ s$^{-1}$)'); c.set_ylabel('$D_c$ (nm)'); c.set_xticks([-16.5, -16.0, -15.5]); c.set_xticklabels(['−16.5', '−16.0', '−15.5'])
cax = axmm(f, 146, 11, 3.2, 44); cb = f.colorbar(sc, cax=cax); cb.set_label('flaw ratio $a_f$', fontsize=8.5); cb.ax.minorticks_off()
hs = [Line2D([], [], color=BL, marker='.', ls='', ms=7), Patch(color=T_BL), Line2D([], [], color=BK, lw=1.8), Line2D([], [], color=BK, lw=0.9),
      Line2D([], [], color=GY, ls=':'), Line2D([], [], color=BK, ls='--'), Patch(color=T_GN)]
f.legend(hs, ['Latin-hypercube sample', 'kernel density (a)', 'median', '5–95% range (a)', '5th / 95th percentile (b)', '870 nm, a-Si survival', 'c-Si fracture onset'],
         loc='upper center', bbox_to_anchor=(0.5, 1.0), ncol=4, columnspacing=1.2, handlelength=1.6)
PL(f, 'a', 1, 57); PL(f, 'b', 44, 57); PL(f, 'c', 95, 57)
done(f, 'Fig07_uncertainty')

# =============================================================== Figure 8: statistical analysis
f = newfig(W, 182)
ax_a = axmm(f, 16, 128, 54, 36); ax_b = axmm(f, 100, 128, 40, 36); ax_c = axmm(f, 28, 72, 36, 36); ax_d = axmm(f, 100, 72, 45, 36)
ax_e = axmm(f, 22, 11, 48, 36); ax_f = axmm(f, 100, 11, 54, 36)
rates = np.array([0.25, 0.5, 0.75, 1, 1.5, 2, 3, 4, 5])
a = ax_a
for key, col, mk, lb, nd in (('si_lith', BL, 'o', 'Si lithiation', 4), ('gr_lith', SK, 's', 'graphite lithiation', 4), ('gr_delith', VM, '^', 'graphite delithiation', 5)):
    a.plot(rates, S[key]['resid'], marker=mk, color=col, ms=4.2, label=f"{lb}, $R^2$ = {S[key]['r2']:.{nd}f}")
a.axhline(0, color=GY, lw=0.6); a.set_xscale('log'); log_ticks(a, 'x', [0.25, 0.5, 1, 2, 5]); a.set_xlabel('nominal C-rate'); a.set_ylabel('log-space residual (%)'); a.set_ylim(-8, 10)
a.legend(loc='lower left', bbox_to_anchor=(-0.02, 1.03), ncol=1)
b = ax_b; Pd = np.array(S['resp']['pred']); Od = np.array(S['resp']['obs']); Cg = np.repeat([0.5, 1, 2, 3, 5], 5)
sc = b.scatter(Od, Pd, c=np.log10(Cg), cmap='viridis', s=14, edgecolors='none'); lim = [min(Od.min(), Pd.min()) * 0.9, max(Od.max(), Pd.max()) * 1.1]
b.plot(lim, lim, color=GY, lw=0.8, ls=':'); b.set_xscale('log'); b.set_yscale('log'); b.set_xlim(lim); b.set_ylim(lim)
log_ticks(b, 'x', [200, 500, 1000, 2000]); log_ticks(b, 'y', [200, 500, 1000, 2000]); b.set_xlabel('simulated $D_c$ (nm)'); b.set_ylabel('regression $D_c$ (nm)')
b.text(0.05, 0.93, f"$R^2$ = {S['resp']['r2']:.4f}", transform=b.transAxes, fontsize=8.5, va='top')
cb = f.colorbar(sc, cax=axmm(f, 144, 128, 3.2, 36)); cb.set_label('$\\log_{10}C$', fontsize=8.5); cb.ax.minorticks_off()
c = ax_c; res = np.array(S['resp']['resid']); im = c.imshow(res.T[::-1], cmap='RdBu_r', vmin=-8, vmax=8, aspect='auto')
for i in range(5):
    for j in range(5): c.text(i, 4 - j, f'{res[i][j]:+.1f}'.replace('-', '−'), ha='center', va='center', fontsize=8, color='w' if abs(res[i][j]) > 5 else BK)
c.set_xticks(range(5)); c.set_xticklabels(['0.5', '1', '2', '3', '5']); c.set_yticks(range(5))
c.set_yticklabels(['$10^{-15}$', '$3{\\times}10^{-16}$', '$10^{-16}$', '$3{\\times}10^{-17}$', '$10^{-17}$'])
c.set_xlabel('nominal C-rate'); c.set_ylabel('$D$ (m$^2$ s$^{-1}$)'); c.tick_params(which='both', length=0)
cb = f.colorbar(im, cax=axmm(f, 67, 72, 3.2, 36)); cb.set_label('residual (%)', fontsize=8.5); cb.ax.minorticks_off()
d = ax_d; T = np.array(S['temp']['T']) + 273.15; lnR = np.log(np.array(S['temp']['Rc']) * 1e9)
d.plot(1000 / T, lnR, 'o', color=BL); xx = np.linspace(2.95, 3.6, 10)
slope = -S['arr']['Eapp'] / 8.617333e-5 / 1000; icpt = np.polyfit(1000 / T, lnR, 1)[1]; d.plot(xx, icpt + slope * xx, color=BK, lw=1.0)
d.text(0.05, 0.06, f"$E_{{\\mathrm{{app}}}}$ = {S['arr']['Eapp']:.3f} eV\n$R^2$ = {S['arr']['r2']:.5f}", transform=d.transAxes, fontsize=8.5, va='bottom')
d.set_xlabel('1000 / $T$ (K$^{-1}$)'); d.set_ylabel('$\\ln R_c$ ($R_c$ in nm)')
e = ax_e; sp = mc['sp']; keys = ['log10D', 'KIC', 'af', 'sY', 'E']; lbl = ['$\\log_{10}D$', '$K_{IC}$', '$a_f$', '$\\sigma_Y$', '$E$']
for i, kk in enumerate(keys[::-1]):
    s_ = sp[kk]; sig = (s_['lo'] > 0 or s_['hi'] < 0); col = BL if sig else GY
    e.errorbar(s_['rho'], i, xerr=[[s_['rho'] - s_['lo']], [s_['hi'] - s_['rho']]], fmt='o', color=col, ms=4.2, capsize=2.2, lw=1.0)
    e.plot(s_['src'], i, 'D', color=VM, ms=4.6, mfc='none', mew=1.0)
e.axvline(0, color=BK, lw=0.6); e.set_yticks(range(5)); e.set_yticklabels(lbl[::-1], fontsize=9); e.set_xlim(-0.6, 1.05); e.set_ylim(-0.6, 4.6)
e.set_xlabel('rank correlation $\\rho_S$'); e.tick_params(axis='y', which='both', length=0)
e.legend([Line2D([], [], color=BL, marker='o', ms=4.2), Line2D([], [], color=GY, marker='o', ms=4.2), Line2D([], [], color=VM, marker='D', mfc='none', ls='', ms=4.6)],
         ['$\\rho_S$ with 95% CI excluding 0', '$\\rho_S$ with 95% CI including 0', 'standardised regression coeff.'], loc='lower left', bbox_to_anchor=(-0.2, 1.03), ncol=1, handlelength=1.6)
g_ = ax_f; cv = np.array(mc['conv']); g_.fill_between(cv[:, 0], cv[:, 2], cv[:, 3], color=T_BL, lw=0); g_.plot(cv[:, 0], cv[:, 1], color=BL)
g_.plot(cv[:, 0], cv[:, 4], color=GY, ls=':', lw=1.0); g_.plot(cv[:, 0], cv[:, 5], color=GY, ls=':', lw=1.0); g_.axhline(870, color=BK, ls='--', lw=1.0)
g_.set_xlabel('sample size $n$'); g_.set_ylabel('$D_c$ (nm)'); g_.set_ylim(300, 1100)
g_.legend([Patch(color=T_BL), Line2D([], [], color=GY, ls=':'), Line2D([], [], color=BK, ls='--')],
          ['median with 95% bootstrap CI', '5th / 95th percentile', '870 nm, a-Si survival'], loc='lower left', bbox_to_anchor=(-0.02, 1.03), ncol=1)
PL(f, 'a', 1, 166); PL(f, 'b', 85, 166); PL(f, 'c', 1, 110); PL(f, 'd', 85, 110); PL(f, 'e', 1, 49); PL(f, 'f', 85, 49)
done(f, 'Fig08_statistics')

# =============================================================== Figure S1: stress-to-strength maps
f = newfig(W, 126)
pos = {(0, 0): (17, 77), (0, 1): (84, 77), (1, 0): (17, 12), (1, 1): (84, 12)}
for row, (mat, fn, unit, sc_) in enumerate((('silicon', 'job_Msi.json', 'nm', 1e9), ('graphite', 'job_Mgr.json', 'µm', 1e6))):
    M = json.load(open(fn)); Rr = np.array(M['R']) * sc_; Cc = np.array(M['C'])
    for col, mode in enumerate(('lith', 'delith')):
        x0, y0 = pos[(row, col)]; a = axmm(f, x0, y0, 50, 38); Zm = np.log10(np.array(M[mode]))
        im = a.pcolormesh(Rr, Cc, Zm, shading='gouraud', cmap='RdBu_r', vmin=-1, vmax=1, rasterized=True); a.contour(Rr, Cc, Zm, levels=[0], colors='k', linewidths=1.2)
        a.set_xscale('log'); a.set_yscale('log'); log_ticks(a, 'y', [0.25, 0.5, 1, 2, 5])
        ticks = [150, 300, 600, 1000, 2000] if row == 0 else [2, 5, 10, 20, 40]; log_ticks(a, 'x', ticks)
        a.set_xlabel(f'particle radius $R$ ({unit})'); a.set_ylabel('nominal C-rate'); a.set_title(f"{mat}, {'lithiation' if mode == 'lith' else 'delithiation'}", fontsize=8.5, pad=4)
        PL(f, 'abcd'[row * 2 + col], x0 - 15, y0 + 39.5)
cb = f.colorbar(im, cax=axmm(f, 141, 12, 3.2, 103)); cb.set_label('$\\log_{10}(\\sigma_\\theta^{\\max}/\\sigma_f)$', fontsize=8.5); cb.ax.minorticks_off()
done(f, 'FigS1_stress_to_strength')
print('figs 5-8, S1 ok')
