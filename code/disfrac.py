import numpy as np
from scipy.linalg import solve_banded
from scipy.optimize import brentq

SI = dict(R=3e-6, D=1e-16, E=90e9, nu=0.22, Om=1.08e-5, cmax=278000., KIC=0.7e6, sY=1.5e9, af=0.1)
GR = dict(R=8e-6, D=3.9e-14, E=15e9, nu=0.30, Om=3.17e-6, cmax=26390., KIC=0.5e6, sY=None, af=0.1)

def run(p, C, target=0.5, mode='lith', bounded=True, N=100, nsteps=4000, maxfac=60):
    """Cell-centred FV, backward Euler. returns dict with profile at target mean SOC."""
    R, D, cmax = p['R'], p['D'], p['cmax']
    dr = R/N
    rf = np.arange(N+1)*dr
    V = (rf[1:]**3 - rf[:-1]**3)/3
    jn = cmax*R*C/(3*3600.)
    sgn = 1. if mode=='lith' else -1.
    jflux = sgn*jn                       # inward-positive
    c = np.zeros(N) if mode=='lith' else np.full(N, cmax)
    # target mean
    tgt = target*cmax
    Tnom = abs(target - (0. if mode=='lith' else 1.))*3600./C
    dt = Tnom/nsteps*1.0
    A = np.zeros((3, N))
    k = D*dt/dr
    # assemble tridiagonal for backward Euler: V_i (c_i^{n+1}-c_i^n)/dt = D[ rf_{i+1}^2 (c_{i+1}-c_i)/dr - rf_i^2 (c_i - c_{i-1})/dr ] + outer
    def build(dirichlet):
        ab = np.zeros((3, N))
        ab[1] = V.copy()
        for i in range(N):
            if i>0:
                ab[1,i] += k*rf[i]**2
                ab[0,i] += -k*rf[i]**2   # superdiag entry for (i-1,i)? set below
            if i<N-1:
                ab[1,i] += k*rf[i+1]**2
        # off-diagonals
        up = np.zeros(N); lo = np.zeros(N)
        for i in range(N-1):
            up[i+1] = -k*rf[i+1]**2   # A[i,i+1]
            lo[i]   = -k*rf[i+1]**2   # A[i+1,i]
        ab[0] = up; ab[2] = lo
        if dirichlet:
            ab[1,N-1] += k*R**2*2.   # face half-cell distance -> coefficient D/(dr/2)
        return ab
    ab_neu = build(False); ab_dir = build(True)
    t = 0.; hist=[]; sat=0; delivered=0.
    mean = c.dot(V)*3/R**3
    cs_surf = c[-1]
    steps=0; cum=0.; m0=mean*R/3.; cons=0.
    while True:
        rhs = V*c
        rhs_n = rhs.copy(); rhs_n[-1] += dt*R**2*jflux
        cn = solve_banded((1,1), ab_neu, rhs_n)
        csn = cn[-1] + dr/2*jflux/D
        pinned=False
        if bounded and ((mode=='lith' and csn>cmax) or (mode=='delith' and csn<0)):
            bound = cmax if mode=='lith' else 0.
            rhs_d = rhs.copy(); rhs_d[-1] += dt*k/dt*0 + k*R**2*2.*bound
            cn = solve_banded((1,1), ab_dir, rhs_d)
            Jdel = D*(bound-cn[-1])/(dr/2)
            csn = bound; pinned=True
        else:
            Jdel = jflux
        mean_n = cn.dot(V)*3/R**3
        cum += Jdel*dt; cons=max(cons,abs(mean_n*R/3.-m0-cum)/max(abs(mean_n*R/3.),1e-30))
        hist.append((t+dt, mean_n/cmax, Jdel/jflux, pinned))
        done = (mode=='lith' and mean_n>=tgt) or (mode=='delith' and mean_n<=tgt)
        if done:
            w = (tgt-mean)/(mean_n-mean)
            c = c + w*(cn-c); cs_surf = cs_surf + w*(csn-cs_surf); t += w*dt
            mean = tgt; break
        c, cs_surf, mean, t = cn, csn, mean_n, t+dt
        steps+=1
        if steps>nsteps*maxfac: raise RuntimeError('no convergence')
    h = np.array(hist, float)
    return dict(c=c, cs=cs_surf, t=t, rc=(np.arange(N)+.5)*dr, rf=rf, V=V, hist=h, jn=jn, N=N, dr=dr, cons=cons)

def Iprof(rc, c, cs, R):
    """exact integral of r^2 c with c piecewise-linear through centres, const to r=0, linear to surface value cs at R.
    returns I at the centres and at R, plus function I(r)."""
    nodes_r = np.concatenate([[0.], rc, [R]])
    nodes_c = np.concatenate([[c[0]], c, [cs]])
    # cumulative at nodes
    I = np.zeros(len(nodes_r))
    for i in range(len(nodes_r)-1):
        r0,r1=nodes_r[i],nodes_r[i+1]; c0,c1=nodes_c[i],nodes_c[i+1]
        b=(c1-c0)/(r1-r0); a=c0-b*r0
        I[i+1]=I[i]+a*(r1**3-r0**3)/3+b*(r1**4-r0**4)/4
    def f(r):
        i=np.clip(np.searchsorted(nodes_r,r,side='right')-1,0,len(nodes_r)-2)
        r0=nodes_r[i];r1=nodes_r[i+1];c0=nodes_c[i];c1=nodes_c[i+1]
        b=(c1-c0)/(r1-r0);a=c0-b*r0
        return I[i]+a*(r**3-r0**3)/3+b*(r**4-r0**4)/4
    cf=lambda r: np.interp(r,nodes_r,nodes_c)
    return f, cf

def stress(res, p, plastic=True):
    R=p['R']; E,nu,Om=p['E'],p['nu'],p['Om']
    K = E*Om/(3*(1-nu))
    rc=res['rc']; c=res['c']; cs=res['cs']
    f,cf=Iprof(rc,c,cs,R)
    Itot=f(R)
    r=np.concatenate([rc,[R]])
    I=np.array([f(x) for x in r]); cc=cf(r)
    sr=2*K*(Itot/R**3 - I/r**3)
    st=K*(2*Itot/R**3 + I/r**3 - cc)
    out=dict(r=r, sr_el=sr, st_el=st, K=K, mean=3*Itot/R**3, cs=cs)
    if not plastic or p['sY'] is None: 
        out.update(st=st, sr=sr, rp=None); return out
    sY=p['sY']
    d_s = st[-1]-sr[-1]
    if abs(d_s) <= sY:
        out.update(st=st, sr=sr, rp=None); return out
    s=np.sign(d_s)
    g=lambda rp: K*(3*f(rp)/rp**3 - cf(rp)) - s*sY
    # bracket
    if abs(d_s)-sY < 0.05*sY and g(rc[0]) * g(R) > 0: rp=R
    else:
        lo=rc[0]*1.0
        glo=g(lo)
        rp=brentq(g, lo, R, xtol=1e-14*R)
    # shell
    rs=r[r>=rp]; srs=-2*s*sY*np.log(R/rs); sts=srs+s*sY
    core=r<rp
    Ip=f(rp); sr_rp=-2*s*sY*np.log(R/rp)
    src=2*K*(Ip/rp**3 - I[core]/r[core]**3)+sr_rp
    stc=K*(2*Ip/rp**3 + I[core]/r[core]**3 - cc[core])+sr_rp
    sr2=np.concatenate([src,srs]); st2=np.concatenate([stc,sts])
    out.update(st=st2, sr=sr2, rp=rp)
    return out

def sigf(p,R,Y=1.0): return p['KIC']/(Y*np.sqrt(np.pi*p['af']*R))
