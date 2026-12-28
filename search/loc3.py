import numpy as np, sys, json, time
from loc import obj, optimize
d=json.load(open('best11_round2.json')); edges=[tuple(e) for e in d['edges']]; x=np.array(d['x'])
n=11
rate={}
for k,(i,j) in enumerate(edges): rate[(i,j)]=np.exp(x[2*k]); rate[(j,i)]=np.exp(x[2*k+1])
deg=[sum(v in e for e in edges) for v in range(n)]
combos=[(v,ei) for v in range(n) if deg[v]==2 for ei in range(len(edges))]
part=int(sys.argv[1]); nparts=int(sys.argv[2]); T=float(sys.argv[3]); t0=time.time(); best=9
for idx,(v,ei) in enumerate(combos):
    if idx%nparts!=part: continue
    if time.time()-t0>T: break
    a,b=[u for e in edges if v in e for u in e if u!=v]
    out=rate[(v,a)]+rate[(v,b)]
    R2={k:r for k,r in rate.items() if v not in k}
    R2[(a,b)]=rate[(a,v)]*rate[(v,b)]/out; R2[(b,a)]=rate[(b,v)]*rate[(v,a)]/out
    und=sorted(set(tuple(sorted(k)) for k in R2))
    if ei>=len(und): continue
    p,q=und[ei]
    # subdivide edge p-q with reused label v: p->v = k_pq, v->q = s*k_pq/(k_pq+k_qp)..., matched: v->p = s*k_qp/(k_pq+k_qp), v->q = s*k_pq/(...)
    kpq,kqp=R2[(p,q)],R2[(q,p)]; s=3*max(R2.values())
    del R2[(p,q)]; del R2[(q,p)]
    R2[(p,v)]=kpq; R2[(q,v)]=kqp; R2[(v,q)]=s*kpq/(kpq+kqp); R2[(v,p)]=s*kqp/(kpq+kqp)
    e2=sorted(set(tuple(sorted(k)) for k in R2)); x0=np.log(np.array([R2[(i,j)] if t==0 else R2[(j,i)] for (i,j) in e2 for t in (0,1)]))
    f0=obj(x0,n,e2); f,y=optimize(n,e2,x0,0.1,50000,idx+1)
    f,y=optimize(n,e2,y,0.01,30000,idx+7)
    print('contract',v,'subdivide',(p,q),'start %.4f'%f0,'R=%.6f'%f,flush=True)
    if f<best: best=f; json.dump({'edges':e2,'x':list(map(float,y)),'R':f},open('best11_r3_%d.json'%part,'w'))
