import numpy as np, sys, cma, warnings, time
warnings.filterwarnings('ignore')
from dc import Rval
E12={(1,2):(15300,1109),(1,11):(926,15880),(2,3):(13202,293),(2,5):(760,50),(3,4):(1873,4248),(4,9):(1313,1107),(5,6):(15169,426),(6,7):(17527,131),(7,8):(14581,85),(8,9):(15784,120),(9,10):(12514,826),(10,12):(13636,784),(11,12):(977,14747)}
def mat(E,n):
    Q=np.zeros((n,n))
    for (i,j),(a,b) in E.items(): Q[i-1,j-1]=a; Q[j-1,i-1]=b
    return Q
if __name__=='__main__':
    v=Rval(mat(E12,12)); print('12-state check', v, 'R=',v[0]*v[1]/v[2]**2)
