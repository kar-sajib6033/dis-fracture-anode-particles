from disfrac import *
import numpy as np, time, json
from scipy.optimize import brentq
def peak(p,R,C,mode,target=0.5,N=100):
    q=dict(p); q['R']=R
    res=run(q,C,target,mode,bounded=True,N=N)
    s=stress(res,q)
    return (s['st'][0] if mode=='lith' else s['st'][-1])
def Rc(p,C,mode,lo,hi,target=0.5,N=100):
    g=lambda lnR: peak(p,np.exp(lnR),C,mode,target,N)-sigf(p,np.exp(lnR))
    xs=np.linspace(np.log(lo),np.log(hi),14); vals=[g(x) for x in xs]
    for a,b,fa,fb in zip(xs[:-1],xs[1:],vals[:-1],vals[1:]):
        if fa<0<=fb: return np.exp(brentq(g,a,b,xtol=1e-6))
    return np.nan
t0=time.time()
rates=[0.25,0.5,0.75,1,1.5,2,3,4,5]
out={'si':{}, 'gr':{}}
for C in rates:
    out['si'][C]=(Rc(SI,C,'lith',0.05e-6,5e-6), Rc(SI,C,'delith',0.05e-6,5e-6))
    out['gr'][C]=(Rc(GR,C,'lith',1e-6,100e-6), Rc(GR,C,'delith',1e-6,100e-6))
    print(C, 'Si', [round(x*1e9,1) for x in out['si'][C]], 'Gr', [round(x*1e6,2) for x in out['gr'][C]], round(time.time()-t0))
json.dump({k:{str(c):v for c,v in d.items()} for k,d in out.items()},open('tables.json','w'))
