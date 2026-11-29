import numpy as np
from math import comb
from plp import *
k=3; tg=np.linspace(0,0.5,26)
Rw,names=rows(k,tg)
print('rows',len(Rw))
# max of sum_i ||Tr_i C||^2/||C||^2 = 3 a_1 :
obj=np.zeros(k+1); obj[1]=-3
v,res=lp_min(obj,k,Rw); print('max 3a1 =',-v,' (B1 target 4)  a=',res.x)
# M3: min over polytope of q3(t)/||C||^2 - mu3(t)
for t in [0.05,0.1,0.2,0.3,0.35,0.4,0.45,0.48,0.5]:
    obj=np.array([comb(k,j)*(-t)**j for j in range(k+1)])
    v,res=lp_min(obj,k,Rw); mu=(1-2*t)*(1-t)**2
    print(f't={t}: LP min q3 = {v:.6f}  mu3 = {mu:.6f}  gap {v-mu:+.2e}  a={np.round(res.x,4)}')
