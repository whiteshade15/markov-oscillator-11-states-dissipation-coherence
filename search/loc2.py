import numpy as np, sys, json, itertools, time
from loc import obj, optimize
from dc import Rval
d=json.load(open('best11.json')); edges=[tuple(e) for e in d['edges']]; x=np.array(d['x']); best=d['R']
seed=int(sys.argv[1]); T=float(sys.argv[2]); rng=np.random.default_rng(seed); t0=time.time()
mode=sys.argv[3]
if mode=='re':
    while time.time()-t0<T:
        s=float(10**rng.uniform(-2.5,-0.5))
        f,y=optimize(11,edges,x,s,60000,int(rng.integers(1e9)))
        print('re sigma %.3g R=%.6f'%(s,f),flush=True)
        if f<best-1e-9:
            best=f; x=y; json.dump({'edges':edges,'x':list(map(float,x)),'R':f},open('best11_%s_%d.json'%(mode,seed),'w'))
else:
    chords=[(i,j) for i in range(11) for j in range(i+1,11) if (i,j) not in edges and (j,i) not in edges]
    rng.shuffle(chords)
    for c in chords:
        if time.time()-t0>T: break
        e2=edges+[tuple(c)]; x0=np.concatenate([x,[np.log(1.0),np.log(1.0)]])
        f,y=optimize(11,e2,x0,0.05,50000,int(rng.integers(1e9)))
        print('chord',c,'R=%.6f'%f,flush=True)
        if f<best-1e-9:
            best=f; json.dump({'edges':e2,'x':list(map(float,y)),'R':f},open('best11_%s_%d.json'%(mode,seed),'w'))
