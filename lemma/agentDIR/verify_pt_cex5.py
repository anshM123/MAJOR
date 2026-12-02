import numpy as np
exec(open('ptstruct.py').read().split("rng=np.random")[0])
n=5
def k(bits): v=np.zeros(2**n); v[int(bits,2)]=1; return v
v=3*k('10011')-k('00111')+k('01011')+k('01101')-k('01110')+k('10101')-k('10110')-k('11001')+k('11010')+k('11100')
F=np.zeros((32,32))
for i in range(32): F[31-i,i]=1
Fv=F@v
C=np.outer(v,v)+np.outer(Fv,Fv)
print('rank',np.linalg.matrix_rank(C))
R,lam,sl,ratio=info(C,n,2)
print('R/mu=%.4f lam/mu=%s  PT slack (5q-(l2+l3-l1))/mu = %.4f'%(R,np.round(lam,4),sl))
