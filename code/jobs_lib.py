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

