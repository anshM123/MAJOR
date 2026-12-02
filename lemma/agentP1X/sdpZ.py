# Fixed-Z certificate test: find sym Z (||Z||_F<=1) with Tr(W sigma) + 1/2|lam| Re Tr(conj(Z) Y^T Y) - Re Tr(U D S_Y) >= 0 for all Y (4 x d)
import sys; sys.path.insert(0,'.')
import numpy as np, cvxpy as cp
def Sig(m):
    S=np.zeros((4,4)); S[0,m]+=1; S[m,0]-=1
    i,j={1:(2,3),2:(3,1),3:(1,2)}[m]; S[i,j]+=1; S[j,i]-=1; return S
def mof(k,l): return l if k==0 else ({1,2,3}-{k,l}).pop()
def certify(lam,Umat,d,verbose=False):
    lam=np.array(lam,float); L=lam.sum(); w=np.array([L/2-(lam[i] if i<d else 0) for i in range(4)])
    pairs=[(k,l) for k in range(d) for l in range(k+1,d)]
    Dm={mof(k,l):np.sqrt(lam[k]*lam[l]) for (k,l) in pairs}
    n=4*d; A=np.kron(np.eye(d),np.diag(w))         # v = vec(Y) column-major: block b = y_b
    # holomorphic part from correction: -Re sum_{m,beta'} (U D)_{beta',m} y_k'^T Sig^m y_l'
    Bc=np.zeros((n,n),complex)
    for bi,(k2,l2) in enumerate(pairs):
        for (k,l) in pairs:
            m=mof(k,l); coef=Umat[bi,pairs.index((k,l))]*Dm[m]
            blk=-coef*Sig(m)                       # y_k2^T blk y_l2 ; symmetrise
            Bc[4*k2:4*k2+4,4*l2:4*l2+4]+=blk/2; Bc[4*l2:4*l2+4,4*k2:4*k2+4]+=blk.T/2
    Zr=cp.Variable((d,d),symmetric=True); Zi=cp.Variable((d,d),symmetric=True)
    # Re Tr(conj Z H) = Re sum_bb' conj(Z_bb') y_b . y_b'  -> holomorphic matrix 1/2|lam| (conj Z kron I4)
    nl=np.linalg.norm(lam)
    Bz_r=0.5*nl*cp.kron(Zr,np.eye(4)); Bz_i=-0.5*nl*cp.kron(Zi,np.eye(4))
    Br=Bz_r+Bc.real; Bi=Bz_i+Bc.imag
    # M=[[A, conj B],[B, conj A]] ; real embedding of Hermitian 2n x 2n
    Mr=cp.bmat([[A,Br],[Br,A]]); Mi=cp.bmat([[np.zeros((n,n)),-Bi],[Bi,np.zeros((n,n))]])
    big=cp.bmat([[Mr,-Mi],[Mi,Mr]])
    t=cp.Variable()
    cons=[big>>t*np.eye(4*n), cp.norm(cp.hstack([cp.vec(Zr),cp.vec(Zi)]))<=1]
    prob=cp.Problem(cp.Maximize(t),cons); prob.solve(solver=cp.SCS,eps=1e-7,max_iters=20000)
    return t.value, (Zr.value+1j*Zi.value if Zr.value is not None else None)
if __name__=="__main__":
    d=int(sys.argv[1]); rng=np.random.default_rng(0)
    for it in range(4):
        lam=np.sort(rng.random(d))[::-1]; npairs=d*(d-1)//2
        U0=np.zeros((npairs,npairs)) if it==0 else np.linalg.qr(rng.standard_normal((npairs,npairs))+1j*rng.standard_normal((npairs,npairs)))[0]
        t,Z=certify(lam,U0,d)
        print('lam',np.round(lam,3),'U=0' if it==0 else 'U random',' best min-eig t=',t)
