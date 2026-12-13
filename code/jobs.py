import sys, json, time, numpy as np
from disfrac import *
from scipy.optimize import brentq
from scipy.stats import qmc

def peak(p,R,C,mode,target=0.5,N=100):
    q=dict(p); q['R']=R
    res=run(q,C,target,mode,bounded=True,N=N)
    s=stress(res,q)
    return (s['st'][0] if mode=='lith' else s['st'][-1])
def Rc(p,C=1.0,mode='lith',lo=0.08e-6,hi=4e-6,target=0.5,N=100,n=9):
    g=lambda lnR: peak(p,np.exp(lnR),C,mode,target,N)-sigf(p,np.exp(lnR))
    xs=np.linspace(np.log(lo),np.log(hi),n); prev=g(xs[0])
    if prev>=0: return np.nan
    for a,b in zip(xs[:-1],xs[1:]):
        fb=g(b)
        if fb>=0: return float(np.exp(brentq(g,a,b,xtol=1e-6)))
    return np.nan
kB=8.617333e-5
def Dof(T,Ea,Dref=1e-16): return Dref*np.exp(-Ea/kB*(1/T-1/298.15))
def with_(**kw):
    q=dict(SI); q.update(kw); return q

job=sys.argv[1]; t0=time.time(); out={}
if job.startswith('M'): pass
if job=='A':
    # convergence of centre hoop stress and surface hoop stress (delith) at N=50,100,200
    conv={}
    for N in (50,100,200):
        res=run(SI,1.0,0.5,'lith',N=N); s=stress(res,SI); 
        resd=run(SI,1.0,0.5,'delith',N=N); sd=stress(resd,SI)
        conv[N]=(float(s['st'][0]),float(sd['st'][-1]))
    out['conv']=conv
    # SOC dependence
    out['soc']={str(s):(Rc(SI,1.0,'lith',target=s)) for s in (0.25,0.5,0.75)}
    # temperature
    T={}
    for Ea in (0.3,0.4,0.6):
        for Tc in (10,25,40,60):
            T[f'{Ea}_{Tc}']=Rc(with_(D=Dof(273.15+Tc,Ea)))
    out['temp']=T
    out['t45']={str(Ea):Rc(with_(D=Dof(318.15,Ea))) for Ea in (0.3,0.4,0.6)}
    # sensitivity
    sens={}
    for k in ('E','Om','KIC','sY','D'):
        sens[k]=[Rc(with_(**{k:SI[k]*f})) for f in (0.8,1.2)]
    sens['af']=[Rc(with_(af=0.05)),Rc(with_(af=0.2))]
    out['sens']=sens
    # geometry factor Y
    q=dict(SI); 
    out['base']=Rc(SI)
elif job=='B':
    Cs=[0.5,1,2,3,5]; Ds=[1e-17,3e-17,1e-16,3e-16,1e-15]
    out['grid']={f'{C}_{D}':Rc(with_(D=D),C) for C in Cs for D in Ds}
elif job.startswith('L'):
    n,seed=[int(v) for v in job[1:].split('_')]
    smp=qmc.LatinHypercube(d=5,seed=seed).random(n)
    lo=np.array([-16.5,0.56e6,0.05,1.4e9,70e9]); hi=np.array([-15.5,0.84e6,0.20,1.8e9,110e9])
    X=lo+smp*(hi-lo)
    vals=[]
    for x in X:
        vals.append(Rc(with_(D=10**x[0],KIC=x[1],af=x[2],sY=x[3],E=x[4])))
    out['X']=X.tolist(); out['Rc']=vals
if job.startswith('M'):
    mat=job[1:]; p=SI if mat=='si' else GR
    Rs=np.geomspace(0.15e-6,3e-6,12) if mat=='si' else np.geomspace(2e-6,40e-6,12)
    Cs=[0.25,0.5,1,2,3,5]
    out={'R':Rs.tolist(),'C':Cs,'lith':[],'delith':[]}
    for mode in ('lith','delith'):
        for C in Cs:
            row=[]
            for R in Rs:
                q=dict(p); q['R']=float(R)
                res=run(q,C,0.5,mode); s_=stress(res,q)
                pk=s_['st'][0] if mode=='lith' else s_['st'][-1]
                row.append(float(pk/sigf(q,R)))
            out[mode].append(row)
json.dump(out,open(f'job_{job}.json','w'))
print(job,'done',round(time.time()-t0))
