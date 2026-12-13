"""Verification tests for the DIS solver (run: python verify.py)."""
import numpy as np, json
from disfrac import *
p=dict(SI); R=p['R']; K=p['E']*p['Om']/(3*(1-p['nu'])); N=200; dr=R/N; rc=(np.arange(N)+.5)*dr
out={}
def mk(c,cs): return dict(c=c,cs=cs,rc=rc,rf=np.arange(N+1)*dr)
# T1 uniform concentration -> zero stress
res=mk(np.full(N,0.5*p['cmax']),0.5*p['cmax']); s=stress(res,p,plastic=False)
out['T1_uniform_max_abs_stress_Pa']=float(np.max(np.abs(s['st_el']))); out['T1_sr']=float(np.max(np.abs(s['sr_el'])))
# T2 linear profile c=a r  (analytic: sr=K a (R-r)/2 ; st=K a (R/2-3r/4))
a=p['cmax']/R; res=mk(a*rc,a*R); s=stress(res,p,plastic=False); r=s['r']
sr_an=K*a*(R-r)/2; st_an=K*a*(R/2-3*r/4)
out['T2_linear_rel_err_sr']=float(np.max(np.abs(s['sr_el']-sr_an))/np.max(np.abs(sr_an))); out['T2_linear_rel_err_st']=float(np.max(np.abs(s['st_el']-st_an))/np.max(np.abs(st_an)))
out['T2_traction_free']=float(abs(s['sr_el'][-1])/np.max(np.abs(sr_an)))
# T3 core-shell consistency on the bounded 1C silicon profile
res=run(p,1.0,0.5,'lith',N=N); s=stress(res,p); r=s['r']; sr=s['sr']; st=s['st']; rp=s['rp']
# equilibrium d sr/dr = 2(st-sr)/r (central differences on interior)
d=np.gradient(sr,r); eq=2*(st-sr)/r; msk=(r>0.05*R)&(np.abs(r-rp)>3*dr)&(r<0.97*R)
out['T3_equilibrium_resid_rel']=float(np.max(np.abs(d-eq)[msk])/np.max(np.abs(eq[msk])))
out['T3_traction_free']=float(abs(sr[-1]))
out['T3_yield_in_shell_max_dev_Pa']=float(np.max(np.abs(np.abs(st[r>rp]-sr[r>rp])-p['sY'])))
i=np.searchsorted(r,rp); out['T3_sr_continuity_jump_rel']=float(abs(sr[i]-sr[i-1])/p['sY'])
# T4 closed-form surface radius vs numerical delithiation radius from stored table
T=json.load(open('tables.json')); out['T4_Rstar_formula_nm']=float(p['KIC']**2/(np.pi*p['af']*p['sY']**2)*1e9); out['T4_numerical_nm']=float(T['si']['1'][1]*1e9)
# T5 lithium conservation both modes
out['T5_conservation']=float(max(run(p,1.0,0.5,'lith')['cons'],run(p,1.0,0.5,'delith')['cons'],run(GR,2.0,0.5,'lith')['cons'],run(GR,5.0,0.5,'delith')['cons']))
# T6 saturation bound inactive => identical to constant flux when q small
q=dict(p); q['R']=0.2e-6; a1=stress(run(q,1.0,0.5,'lith',bounded=True),q)['st'][0]; a2=stress(run(q,1.0,0.5,'lith',bounded=False),q)['st'][0]; out['T6_bound_inactive_diff']=float(abs(a1-a2))
# T7 bounds respected: surface in [0,cmax] for bounded runs
res=run(p,5.0,0.5,'lith'); out['T7_max_c_over_cmax_bounded_5C']=float(max(res['c'].max(),res['cs'])/p['cmax'])
res=run(p,5.0,0.5,'delith'); out['T7_min_c_over_cmax_bounded_5C_delith']=float(min(res['c'].min(),res['cs'])/p['cmax'])
json.dump(out,open('verify.json','w'),indent=1)
for k,v in out.items(): print(k,v)
