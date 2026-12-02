# test: sum_j e2(Y_j) vs H^2, Y_j = Psi_j^T Sig Psi_j Sig, Psi_j = psi as (jL)x(kl) matrix, H = psi^T sy^{x4} psi
import numpy as np
Y=np.array([[0,-1j],[1j,0]]); Sig=np.kron(Y,Y); Y4=np.kron(Sig,Sig)
def Psi(psi,j):
    T=psi.reshape(2,2,2,2); rest=[k for k in range(3) if k!=j]
    return np.transpose(T,[j,3]+rest).reshape(4,4)
def e2(M): return 0.5*(np.trace(M)**2-np.trace(M@M))
def lam_sum(psi,j):
    P=Psi(psi,j); tau=P.T@Sig@P; return np.linalg.svd(tau,compute_uv=False)
rng=np.random.default_rng(0)
for t in range(4):
    psi=rng.standard_normal(16)+1j*rng.standard_normal(16); psi/=np.linalg.norm(psi)
    if t>=2:  # rho_L = I/2
        Z=rng.standard_normal((8,2))+1j*rng.standard_normal((8,2)); Q,_=np.linalg.qr(Z); psi=(np.kron(Q[:,0],[1,0])+np.kron(Q[:,1],[0,1]))/np.sqrt(2)
    H=psi@Y4@psi
    Ys=[Psi(psi,j).T@Sig@Psi(psi,j)@Sig for j in range(3)]
    print('H',np.round(H,4),' tr Y_j',[np.round(np.trace(y),4) for y in Ys])
    s=sum(e2(y) for y in Ys); print('  sum e2', np.round(s,6), ' H^2', np.round(H**2,6), ' ratio', np.round(s/H**2,6))
    print('  e2 list',[np.round(e2(y),4) for y in Ys], ' sum_j e2(lam)', [round(float(np.sum(np.triu(np.outer(l,l),1))),4) for l in [lam_sum(psi,j) for j in range(3)]])
