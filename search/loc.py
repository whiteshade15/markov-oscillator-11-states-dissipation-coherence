import numpy as np, sys, cma, warnings, time, itertools, json
warnings.filterwarnings('ignore')
from dc import Rval
from seed import E12, mat
def obj(x,n,edges):
    Q=np.zeros((n,n))
    for k,(i,j) in enumerate(edges): Q[i,j]=np.exp(x[2*k]); Q[j,i]=np.exp(x[2*k+1])
    v=Rval(Q)
    if v is None: return 1e6
    sig,g,w,gap=v
    if w<=0: return 1e2
    pen=0
    if w<g*(1+1e-4): pen+=50*(g*(1+1e-4)-w)/g
    if gap<1e-3*g: pen+=50*(1e-3*g-gap)/g
    return sig*g/w**2+pen
def optimize(n,edges,x0,sigma=0.05,fe=60000,seed=1):
    es=cma.CMAEvolutionStrategy(x0,sigma,{'verbose':-9,'seed':seed,'maxfevals':fe,'popsize':30,'tolfun':1e-13,'tolx':1e-12})
    es.optimize(obj,args=(n,edges)); return es.result.fbest,es.result.xbest
def contract(E,n,v):
    # remove degree-2 vertex v (1-based) : neighbours a,b ; effective rates a->b = k_av*k_vb/(k_va+k_vb)
    nb=[(e,r) for e,r in E.items() if v in e]
    assert len(nb)==2
    def rate(i,j):
        for (p,q),(a,b) in E.items():
            if (p,q)==(i,j): return a
            if (p,q)==(j,i): return b
    a=[x for x in nb[0][0] if x!=v][0]; b=[x for x in nb[1][0] if x!=v][0]
    out=rate(v,a)+rate(v,b)
    kab=rate(a,v)*rate(v,b)/out; kba=rate(b,v)*rate(v,a)/out
    E2={e:r for e,r in E.items() if v not in e}; E2[(a,b)]=(kab,kba)
    # relabel
    lab={u:i for i,u in enumerate(sorted(set(range(1,n+1))-{v}))}
    return {(lab[i],lab[j]):r for (i,j),r in E2.items()}
if __name__=='__main__':
    mode=sys.argv[1]
    if mode=='12':
        edges=[(i-1,j-1) for (i,j) in E12]; x0=np.log(np.array([r for e in E12 for r in E12[e]],float))
        f,x=optimize(12,edges,x0,0.05,80000); print('12 states reoptimized R=',f)
    else:
        deg={v:sum(v in e for e in E12) for v in range(1,13)}
        best=9
        for v in [u for u in deg if deg[u]==2]:
            E=contract(E12,12,v); edges=list(E); x0=np.log(np.array([r for e in edges for r in E[e]],float))
            f0=obj(x0,11,edges)
            f,x=optimize(11,edges,x0,0.1,60000)
            print('contract',v,'start %.4f'%f0,'opt R=%.5f'%f,flush=True)
            if f<best: best=f; json.dump({'edges':edges,'x':list(map(float,x)),'R':f},open('best11.json','w'))
