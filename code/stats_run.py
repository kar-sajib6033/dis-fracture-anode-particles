import json, numpy as np
from scipy import stats
rng=np.random.default_rng(20260601)
T=json.load(open('tables.json')); T={m:{float(k):v for k,v in d.items()} for m,d in T.items()}; A=json.load(open('job_A.json')); B=json.load(open('job_B.json'))
rates=np.array([0.25,0.5,0.75,1,1.5,2,3,4,5])
S={}
def powfit(x,y,nb=5000):
    lx,ly=np.log(x),np.log(y); res=stats.linregress(lx,ly)
    n=len(x); tcrit=stats.t.ppf(0.975,n-2)
    bs=[]
    for _ in range(nb):
        i=rng.integers(0,n,n)
        if len(set(i))<3: continue
        bs.append(stats.linregress(lx[i],ly[i]).slope)
    resid=(ly-(res.intercept+res.slope*lx))*100
    return dict(n=res.slope,lo=res.slope-tcrit*res.stderr,hi=res.slope+tcrit*res.stderr,
                blo=float(np.percentile(bs,2.5)),bhi=float(np.percentile(bs,97.5)),r2=res.rvalue**2,
                kappa=float(np.exp(res.intercept)),resid=resid.tolist())
si_l=np.array([T['si'][float(c)][0] for c in rates]); gr_l=np.array([T['gr'][float(c)][0] for c in rates]); gr_d=np.array([T['gr'][float(c)][1] for c in rates])
S['si_lith']=powfit(rates,2*si_l*1e9); S['gr_lith']=powfit(rates,2*gr_l*1e6); S['gr_delith']=powfit(rates,2*gr_d*1e6)
S['Rstar']=float((0.7e6)**2/(np.pi*0.1*(1.5e9)**2))
S['si_tab']=[(float(c),2*float(a)*1e9) for c,a in zip(rates,si_l)]
S['gr_tab']=[(float(c),2*float(a)*1e6,2*float(b)*1e6) for c,a,b in zip(rates,gr_l,gr_d)]
S['gr_ratio']=(gr_d/gr_l).tolist()
# response surface
G=B['grid']; Cs=[0.5,1,2,3,5]; Ds=[1e-17,3e-17,1e-16,3e-16,1e-15]
rows=[(C,D,2*G[f'{C}_{D}']*1e9) for C in Cs for D in Ds]
X=np.array([[1,np.log(C),np.log(D)] for C,D,_ in rows]); y=np.log([r[2] for r in rows])
beta,res,rk,sv=np.linalg.lstsq(X,y,rcond=None)
yh=X@beta; ssr=np.sum((y-yh)**2); dof=len(y)-3; s2=ssr/dof; cov=s2*np.linalg.inv(X.T@X); se=np.sqrt(np.diag(cov)); tc=stats.t.ppf(.975,dof)
S['resp']=dict(beta=beta.tolist(),se=se.tolist(),ci=[(b-tc*e,b+tc*e) for b,e in zip(beta,se)],r2=1-ssr/np.sum((y-y.mean())**2),dof=dof,
               resid=(((y-yh))*100).reshape(5,5).tolist(),pred=np.exp(yh).tolist(),obs=[r[2] for r in rows])
S['grid_Dc']=np.array([r[2] for r in rows]).reshape(5,5).tolist()
# temperature
Tc=np.array([10,25,40,60]); TK=Tc+273.15
Rt=np.array([A['temp'][f'0.4_{t}'] for t in Tc]); Dt=1e-16*np.exp(-0.4/8.617333e-5*(1/TK-1/298.15))
f=stats.linregress(np.log(Dt),np.log(Rt)); tcc=stats.t.ppf(.975,2)
S['Dexp']=dict(m=f.slope,ci=tcc*f.stderr,r2=f.rvalue**2)
g=stats.linregress(1/TK,np.log(Rt)); S['arr']=dict(Eapp=-g.slope*8.617333e-5,r2=g.rvalue**2,resid=((np.log(Rt)-(g.intercept+g.slope/TK))*1e3).tolist())
S['temp']={'Rc':Rt.tolist(),'D':Dt.tolist(),'T':Tc.tolist()}
S['t45']={k:2*v*1e9 for k,v in A['t45'].items()}
# sensitivity elasticity
base=A['base']; sens={}
for k,(lo,hi) in A['sens'].items():
    den=np.log(1.5) if k!='af' else np.log(4.0)
    sens[k]=dict(lo=lo*1e9,hi=hi*1e9,eps=float(np.log(hi/lo)/den))
S['sens']=sens; S['base_nm']=base*1e9
# LHS pooled
Xs=[];Rs=[]
for s in ('20260601','20260602'):
    d=json.load(open(f'job_L128_{s}.json')); Xs+=d['X']; Rs+=d['Rc']
Xs=np.array(Xs); Dc=2e9*np.array(Rs); n=len(Dc)
S['mc']=dict(n=n,median=float(np.median(Dc)),mean=float(Dc.mean()),sd=float(Dc.std(ddof=1)),p5=float(np.percentile(Dc,5)),p95=float(np.percentile(Dc,95)),
             frac870=float((Dc<870).mean()),min=float(Dc.min()),max=float(Dc.max()),Dc=Dc.tolist())
names=['log10D','KIC','af','sY','E']; sp={}
for j,nm in enumerate(names):
    r=stats.spearmanr(Xs[:,j],Dc)[0]; bs=[]
    for _ in range(3000):
        i=rng.integers(0,n,n); bs.append(stats.spearmanr(Xs[i,j],Dc[i])[0])
    sp[nm]=dict(rho=float(r),lo=float(np.percentile(bs,2.5)),hi=float(np.percentile(bs,97.5)))
# SRC on ln Dc
Z=(Xs-Xs.mean(0))/Xs.std(0); yy=np.log(Dc); yy=(yy-yy.mean())/yy.std()
src=np.linalg.lstsq(np.c_[np.ones(n),Z],yy,rcond=None)[0][1:]
for j,nm in enumerate(names): sp[nm]['src']=float(src[j])
S['mc']['sp']=sp
# convergence: bootstrap median band vs n
ns=list(range(10,n+1,10)); band=[]
for m in ns:
    sub=Dc[:m]; meds=[np.median(sub[rng.integers(0,m,m)]) for _ in range(500)]
    band.append((m,float(np.median(sub)),float(np.percentile(meds,2.5)),float(np.percentile(meds,97.5)),float(np.percentile(sub,5)),float(np.percentile(sub,95))))
S['mc']['conv']=band
# R2 of variance explained
S['mc']['r2_src']=float(np.sum(src**2))
json.dump(S,open('stats.json','w'),default=float)
print(json.dumps({k:S[k] for k in ('si_lith','gr_lith','gr_delith','Rstar','Dexp','arr','t45','sens')},default=float,indent=0)[:3500])
print({k:v for k,v in S['resp'].items() if k in('beta','se','ci','r2')})
print({k:v for k,v in S['mc'].items() if k not in('Dc','conv','sp')}); print(S['mc']['sp'])
