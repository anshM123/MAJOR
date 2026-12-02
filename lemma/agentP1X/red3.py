# d=3 reduction check: plane decompositions of ell_A, ell_B, ell_AB with bases adapted to SVD of m
import sys; sys.path.insert(0,'.'); sys.path.insert(0,'../agentPL1')
import numpy as np; from pl import ell, DAsq, DBsq
d=3; rng=np.random.default_rng(7)
eps=np.array([[0.,1.],[-1.,0.]])
def lam2basis(U):
    # orthonormal basis of Lambda^2 C^3 given by unitary U (3x3) acting on e_{01},e_{02},e_{12}; return list of (P (2x3 isometry rows), omega coeff)
    # every unit 2-vector in C^3 is decomposable: w = f^g ; Hodge: w <-> n = conj(f x g) ; plane = n^perp
    out=[]
    pairs=[(0,1),(0,2),(1,2)]
    for col in range(3):
        w=U[:,col]                                   # coefficients on e01,e02,e12
        W=np.zeros((3,3),complex)
        for c,(i,j) in zip(w,pairs): W[i,j]+=c; W[j,i]-=c
        # W = f g^T - g f^T ; find plane = range(W)
        u,s,vh=np.linalg.svd(W); f,g=u[:,0],u[:,1]   # orthonormal basis of range
        P=np.vstack([f.conj(),g.conj()])            # 2x3 coisometry onto plane
        out.append(P)
    return out
def compA(C,P):  # compress A to plane P (2x3), B full: returns 6x6 op on C^2 x C^3
    K=np.kron(P,np.eye(3)); return K@C@K.conj().T
def compB(C,P):
    K=np.kron(np.eye(3),P); return K@C@K.conj().T
def ellg(C,dA,dB,S):
    T=C.reshape(dA,dB,dA,dB); a=np.einsum('aiaj->ij',T); b=np.einsum('iaja->ij',T); c=np.vdot(C,C).real
    return {'A':c-np.vdot(a,a).real,'B':c-np.vdot(b,b).real,'AB':c-np.vdot(a,a).real-np.vdot(b,b).real+abs(np.trace(C))**2}[S]
def mmat(X,Y,PA,PB):
    m=np.zeros((3,3),complex)
    for i,Pa in enumerate(PA):
        for j,Pb in enumerate(PB):
            K=np.kron(Pa,Pb); x=K@X; y=K@Y                 # 4x2 compressed
            E=np.kron(eps,eps); N=x.T@E@y; m[i,j]=(N[0,1]-N[1,0])/2
    return m
if __name__=='__main__':
    X=rng.standard_normal((9,2))+1j*rng.standard_normal((9,2)); Y=rng.standard_normal((9,2))+1j*rng.standard_normal((9,2)); C=X@Y.conj().T
    # (i) plane decomposition of ell_A, ell_AB for random bases
    UA=np.linalg.qr(rng.standard_normal((3,3))+1j*rng.standard_normal((3,3)))[0]; UB=np.linalg.qr(rng.standard_normal((3,3))+1j*rng.standard_normal((3,3)))[0]
    PA,PB=lam2basis(UA),lam2basis(UB)
    print('ell_A  total %.10f  sum over A-planes %.10f'%(ell(C,3,'A'),sum(ellg(compA(C,P),2,3,'A') for P in PA)))
    print('ell_B  total %.10f  sum over B-planes %.10f'%(ell(C,3,'B'),sum(ellg(compB(C,P),3,2,'B') for P in PB)))
    print('ell_AB total %.10f  sum over 9 blocks %.10f'%(ell(C,3,'AB'),sum(ellg(np.kron(Pa,Pb)@C@np.kron(Pa,Pb).conj().T,2,2,'AB') for Pa in PA for Pb in PB)))
    # (ii) m-matrix and SVD-adapted bases
    std=[np.eye(3)[[0,1]],np.eye(3)[[0,2]],np.eye(3)[[1,2]]]
    m0=mmat(X,Y,std,std); u,s,vh=np.linalg.svd(m0)
    # rotate bases: new omega_alpha = sum_i conj(u)_{i alpha}... find unitaries making m diagonal; brute: search via lam2basis with U=conj(u), V=vh^T
    for UAa,UBb in [(u,vh.conj().T),(u.conj(),vh.T),(u,vh.T),(u.conj(),vh.conj().T)]:
        PA2,PB2=lam2basis(UAa),lam2basis(UBb); m2=mmat(X,Y,PA2,PB2)
        off=np.abs(m2-np.diag(np.diag(m2))).max()
        if off<1e-9: break
    print('m in adapted bases (abs):\n',np.round(abs(m2),6))
    blocks=[[ellg(np.kron(Pa,Pb)@C@np.kron(Pa,Pb).conj().T,2,2,'AB') for Pb in PB2] for Pa in PA2]
    print('ell_AB blocks:\n',np.round(np.array(blocks),6))
    dets=[abs(np.linalg.det(np.kron(PA2[j],PB2[j])@X).T@np.kron(eps,eps)@(np.kron(PA2[j],PB2[j])@Y)) if False else abs(np.linalg.det((np.kron(PA2[j],PB2[j])@X).T@np.kron(eps,eps)@(np.kron(PA2[j],PB2[j])@Y))) for j in range(3)]
    print('ell_AB %.6f >= -2 sum_j |det N_jj| = %.6f'%(ell(C,3,'AB'),-2*sum(dets)))
