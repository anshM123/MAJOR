# end-to-end check of the P1 proof for qubit A: explicit decompositions + pairwise Ptolemy
import numpy as np, itertools
rng=np.random.default_rng(2)
eps=np.array([[0,1],[-1,0]])/np.sqrt(2); M=np.kron(eps,eps)  # (a,l) ordering; theta = chi_A chi_L
def a_(Y,Z): return 0.5*(np.trace(Y)*np.trace(Z)-np.trace(Y@Z))
def blocks(r): T=r.reshape(2,2,2,2); return {(k,l):T[:,k,:,l] for k in range(2) for l in range(2)}  # A-operators rho_kl
def Bf(r,s):
    R,S=blocks(r),blocks(s); return sum(a_(R[k,l],S[l,k]) for k in range(2) for l in range(2)).real
def Qf(r):
    R=blocks(r); return (a_(R[0,0],R[1,1])-a_(R[0,1],R[1,0])).real
def takagi(tau):
    U,s,Vh=np.linalg.svd(tau); ph=np.diag(U.conj().T@Vh.T)
    Qt=U@np.diag(np.sqrt(ph)); return Qt,s
def decomp(r):
    w,V=np.linalg.eigh(r); keep=w>1e-12; W=V[:,keep]*np.sqrt(w[keep]); tau=W.T@M@W
    Qt,s=takagi(tau); assert np.allclose(Qt@np.diag(s)@Qt.T,tau,atol=1e-8)
    k=len(s); best=None
    for p in itertools.product([0,1],repeat=k-1):
        th=np.r_[0,np.array(p)*np.pi]; val=abs(np.sum(s*np.exp(1j*th)))
        if best is None or val<best[0]: best=(val,th)
    th=best[1]; rows=[]
    for sg in itertools.product([1,-1],repeat=k-1):
        e=np.r_[1,np.array(sg)]*np.exp(1j*th/2)/np.sqrt(2**(k-1)); rows.append(e)
    H=np.array(rows); U=H@Qt.conj().T   # x_s = sum_k U_sk W_k (W columns = w_k)
    X=(U@W.T)  # rows are x_s
    return [np.outer(x,x.conj()) for x in X], s
worst=[-9,-9,-9,-9]
for trial in range(300):
    dB=rng.integers(1,4)
    psi=rng.standard_normal((2,dB,2))+1j*rng.standard_normal((2,dB,2)); phi=rng.standard_normal((2,dB,2))+1j*rng.standard_normal((2,dB,2))
    rho=np.einsum('abl,cbm->alcm',psi,psi.conj()).reshape(4,4); sig=np.einsum('abl,cbm->alcm',phi,phi.conj()).reshape(4,4)
    Ri,_=decomp(rho); Sj,_=decomp(sig)
    assert np.allclose(sum(Ri),rho,atol=1e-8) and np.allclose(sum(Sj),sig,atol=1e-8)
    worst[0]=max(worst[0],sum(np.sqrt(max(Qf(x),0)) for x in Ri)-np.sqrt(Qf(rho)))
    worst[1]=max(worst[1],max(-Bf(x,y)-np.sqrt(max(Qf(x),0)*max(Qf(y),0)) for x in Ri for y in Sj))
    worst[2]=max(worst[2],-(Bf(rho,sig)+0.5*Qf(rho)+0.5*Qf(sig)))
print('max violations: roof',worst[0],' pairwise Ptolemy',worst[1],' F>=0',worst[2])
