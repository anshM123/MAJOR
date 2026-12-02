import numpy as np
from scipy.optimize import minimize
exec(open('fast.py').read().split("if __name__")[0])
n=2; D=9; rng=np.random.default_rng(11)
def unpack(p):
    p=p[:4*D]+1j*p[4*D:]; return p[:2*D].reshape(D,2)@p[2*D:].reshape(2,D)
for t in range(3):
    res=minimize(lambda p: gap(unpack(p),n)[0],rng.standard_normal(8*D),method='L-BFGS-B',options={'maxiter':3000})
    C=unpack(res.x); mu=r**n/3; N=np.sum(abs(C)**2)
    Uf,S,Vh=np.linalg.svd(C); U=Uf[:,:2]; Sg=np.diag(S[:2]); Wp=Vh[:2].conj().T
    Ms=[U@M@Sg@Wp.conj().T for M in [np.eye(2)]+sig]; vs=[M.reshape(-1) for M in Ms]
    G4=np.array([[ (vs[i].conj()@Wn(n)@vs[j]).real for j in range(4)] for i in range(4)])/N/mu
    lam=np.linalg.eigvalsh((G4[1:,1:]+G4[1:,1:].T)/2)
    print('gap',round(res.fun,8),'sv ratio',round(S[1]/S[0],4))
    print(np.round(G4,4)); print('lam(G)',np.round(lam,4),' 5q0',round(5*G4[0,0],4),' l2+l3-l1',round(lam[0]+lam[1]-lam[2],4))
    print('eig of full 4x4',np.round(np.linalg.eigvalsh((G4+G4.T)/2),4))
