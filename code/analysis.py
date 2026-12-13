import json, numpy as np, time
from disfrac import *
from jobs_lib import Rc, peak, with_, Dof, kB
from scipy import stats
t0=time.time(); R={}
# ---- Fig 1 data: profiles, flux history, stress profiles (Si, 1C, SOC 0.5)
p=dict(SI)
cf=run(p,1.0,0.5,'lith',bounded=False); bd=run(p,1.0,0.5,'lith',bounded=True)
scf=stress(cf,p); sbd=stress(bd,p)
sbd_el=stress(bd,p,plastic=False)
R['fig1']=dict(
  rc=(cf['rc']/p['R']).tolist(), c_cf=(cf['c']/p['cmax']).tolist(), c_bd=(bd['c']/p['cmax']).tolist(),
  cs_cf=cf['cs']/p['cmax'], cs_bd=bd['cs']/p['cmax'],
  r=(scf['r']/p['R']).tolist(), st_cf=(scf['st_el']/1e9).tolist(), st_el_bd=(sbd_el['st_el']/1e9).tolist(), st_cs_bd=(sbd['st']/1e9).tolist(),
  rp=sbd['rp']/p['R'], sY=p['sY']/1e9, E=p['E']/1e9,
  hist_t=(bd['hist'][:,0]/60).tolist(), hist_J=bd['hist'][:,2].tolist(), hist_pin=bd['hist'][:,3].tolist(),
  min_cf_cell=float(scf['st_el'][-2]/1e9), min_cf_surf=float(scf['st_el'][-1]/1e9),
  min_bd_cell=float(sbd_el['st_el'][-2]/1e9), min_bd_surf=float(sbd_el['st_el'][-1]/1e9),
  cell_cf=float(cf['c'][-1]/p['cmax']), cell_bd=float(bd['c'][-1]/p['cmax']),
  centre_cf=float(scf['st'][0]/1e9), centre_bd=float(sbd['st'][0]/1e9), rp_cf=scf['rp']/p['R'],
  t_cf=cf['t'], t_bd=bd['t'], effC=0.5*3600/bd['t'])
h=bd['hist']; pin=h[:,3]>0
tsw=h[pin,0][0]; R['fig1']['t_switch']=float(tsw); R['fig1']['frac_limited']=float((bd['t']-tsw)/bd['t'])
print('fig1 ok',round(time.time()-t0),R['fig1']['frac_limited'],R['fig1']['min_cf_cell'],R['fig1']['min_cf_surf'])
# ---- convergence
conv={}
for N in (50,100,200,400):
    r1=run(p,1.0,0.5,'lith',N=N); s1=stress(r1,p)
    r2=run(p,1.0,0.5,'delith',N=N); s2=stress(r2,p)
    conv[N]=dict(centre=float(s1['st'][0]/1e9), cell_delith=float(s2['st'][-2]/1e9), surf_delith=float(s2['st'][-1]/1e9),
                 mass_err=float(abs(r1['hist'][-1,1]-0.5)))
R['conv']=conv
ts={}
for ns in (500,1000,2000,4000,8000):
    def g(lnR,ns=ns):
        q=dict(p); q['R']=np.exp(lnR); res=run(q,1.0,0.5,'lith',nsteps=ns); s=stress(res,q); return s['st'][0]-sigf(q,q['R'])
    ts[ns]=float(np.exp(brentq(g,np.log(0.2e-6),np.log(0.6e-6),xtol=1e-7)))
R['timestep']=ts
print('conv ok',round(time.time()-t0),conv,ts)
# ---- geometry factor Y
def RcY(Y):
    import disfrac
    def g(lnR):
        q=dict(p); q['R']=np.exp(lnR); res=run(q,1.0,0.5,'lith'); s=stress(res,q); return s['st'][0]-sigf(q,q['R'],Y)
    return float(np.exp(brentq(g,np.log(0.2e-6),np.log(0.6e-6),xtol=1e-7)))
R['Y112']=RcY(1.12)
# ---- baseline Rc and mass balance check
# ---- heat transfer analytic table
F=96485.33
def heat(mat,k,C=5.0):
    pp=SI if mat=='si' else GR
    jn=pp['cmax']*pp['R']*C/(3*3600); q=3*F*jn*0.1/pp['R']
    rho_cp={'si':1.6e6,'gr':1.6e6}[mat]  # volumetric heat capacity, J m-3 K-1 (order-of-magnitude)
    return q
R['heat']={}
Fa=96485.33
for mat,ks in (('gr',(5,20)),('si',(1,150))):
    pp=SI if mat=='si' else GR
    for k in ks:
        jn=pp['cmax']*pp['R']*5/(3*3600); q=3*Fa*jn*0.1/pp['R']
        dT=q*pp['R']**2/(6*k)
        Bi=(10*pp['R']/k, 1e4*pp['R']/k)
        # thermal/diffusion time ratio  (rho cp = 1.6e6 assumed)
        rcp=1.6e6; ratio=(rcp*pp['R']**2/k)/(pp['R']**2/pp['D'])
        alpha=2e-6 if mat=='gr' else 5e-6
        eig=3*alpha*50/(pp['Om']*pp['cmax'])
        R['heat'][f'{mat}_{k}']=dict(q=q,dT=dT,Bi=Bi,ratio=ratio,eig=eig)
print('heat',R['heat'])
json.dump(R,open('results.json','w'),default=float)
print('done',round(time.time()-t0))
