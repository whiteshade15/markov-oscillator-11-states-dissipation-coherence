import numpy as np, json, cma, warnings
warnings.filterwarnings('ignore')
from dc import Rval
b=json.load(open('best11_round2.json')); edges=[tuple(e) for e in b['edges']]; x0=np.array(b['x'])
def Qof(x):
    Q=np.zeros((11,11))
    for k,(i,j) in enumerate(edges): Q[i,j]=np.exp(x[2*k]); Q[j,i]=np.exp(x[2*k+1])
    return Q
def obj(x):
    v=Rval(Qof(x))
    if v is None: return 1e6
    sig,g,w,gap=v
    if w<=0: return 1e2
    pen=0
    if w<g*1.0005: pen+=50*(g*1.0005-w)/g
    if gap<2.5e-3*g: pen+=50*(2.5e-3*g-gap)/g
    return sig*g/w**2+pen
x=x0
for s,sd in ((0.02,1),(0.005,2),(0.002,3)):
    es=cma.CMAEvolutionStrategy(x,s,{'verbose':-9,'seed':sd,'maxfevals':80000,'popsize':30,'tolfun':1e-14,'tolx':1e-13}); es.optimize(obj); x=es.result.xbest
    print('obj',es.result.fbest)
Q=Qof(x); Q=Q/Q.max()*1000000
R={}
for (i,j) in edges: R[(i,j)]=(int(round(Q[i,j])),int(round(Q[j,i])))
Qr=np.zeros((11,11))
for (i,j),(a,c) in R.items(): Qr[i,j]=a; Qr[j,i]=c
sig,g,w,gap=Rval(Qr); print('integer rates: R',sig*g/w**2,'omega/gamma',w/g,'gap/gamma',gap/g)
json.dump({'n':11,'edges':[[i+1,j+1,a,c] for (i,j),(a,c) in R.items()]},open('witness11.json','w')); print(open('witness11.json').read())
