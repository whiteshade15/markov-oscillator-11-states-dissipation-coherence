import numpy as np, sys, time
from scipy.optimize import minimize
def Rval(Q):
    n=len(Q); Q=Q.copy(); np.fill_diagonal(Q,0); Q[np.diag_indices(n)]=-Q.sum(1)
    w,vl=np.linalg.eig(Q.T)
    i0=np.argmin(abs(w)); pi=np.real(vl[:,i0]); pi=pi/pi.sum()
    if (pi<=0).any(): return None
    J=pi[:,None]*Q; mask=(Q>0)&~np.eye(n,dtype=bool)
    sig=np.sum(J[mask]*np.log(J[mask]/J.T[mask]))
    ev=np.delete(w,i0); o=np.argsort(-ev.real); ev=ev[o]
    top=ev[0]; 
    # dominant must be simple non-real pair, gap to the next
    if abs(top.imag)<1e-12: return (sig,-top.real,0.0, 0.0)
    gap=ev[0].real-ev[2].real if len(ev)>2 else 1.0
    return (sig,-top.real,abs(top.imag),gap)
def build(par,m,L):
    r=np.exp(par[:2*m]).reshape(m,2); q=np.exp(par[2*m:]).reshape(m,m-1)
    n=m*L; Q=np.zeros((n,n))
    for a in range(m):
        for i in range(L):
            s=a*L+i
            Q[s,a*L+(i+1)%L]+=r[a,0]; Q[s,a*L+(i-1)%L]+=r[a,1]
            k=0
            for b in range(m):
                if b!=a: Q[s,b*L+i]+=q[a,k]; k+=1
    return Q
def obj(par,m,L):
    v=Rval(build(par,m,L))
    if v is None: return 1e6
    sig,g,w,gap=v
    if w<=0: return 1e3
    pen=0
    if w<g: pen+=10*(g-w)/g
    if gap<1e-3*g: pen+=10*(1e-3*g-gap)/g
    return sig*g/w**2+pen
if __name__=='__main__':
    m,L=int(sys.argv[1]),int(sys.argv[2]); T=float(sys.argv[3]); rng=np.random.default_rng(int(sys.argv[4]))
    t0=time.time(); best=1e9; d=2*m+m*(m-1)
    while time.time()-t0<T:
        x0=rng.normal(0,2.5,d)
        res=minimize(obj,x0,args=(m,L),method='Nelder-Mead',options={'maxiter':6000,'xatol':1e-9,'fatol':1e-12})
        res=minimize(obj,res.x,args=(m,L),method='Nelder-Mead',options={'maxiter':6000,'xatol':1e-10,'fatol':1e-13})
        if res.fun<best:
            best=res.fun; print('m',m,'L',L,'R=%.6f'%best,Rval(build(res.x,m,L)),'par',np.round(res.x,4).tolist(),flush=True)
    print('end',m,L,best)
