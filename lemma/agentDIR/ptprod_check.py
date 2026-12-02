import numpy as np,sys
sys.argv=['x','2','3','3','0','0']
exec(open('ptprod.py').read().split("worst=9")[0])
exec(open('ptstruct.py').read().split("rng=np.random")[0])
rng=np.random.default_rng(3); p=rng.standard_normal(npar); P,Q,X,Y=unpack(p)
def full(v): return np.kron(v[0],v[1])
Pf=np.stack([full(P[k]) for k in range(Kc)],1); Qf=np.stack([full(Q[k]) for k in range(Kc)],1)
C=Pf@X@(Qf@Y).conj().T
print('PT slack product-formula:',obj(p,True),' brute:',info(C,2,3)[2],info(C,2,3)[0])
