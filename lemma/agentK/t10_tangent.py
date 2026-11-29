"""Exact tangent problem at a = v (x) GHZ_{n-1}:  g*(a) = 1 / max_b [ -S_a(b) / N_a(b) ]
N_a(b) = q(a b^T - b a^T),  S_a(b) = q(Im(a b^dag - b a^dag)),  b over C^{dims} (real-linear)."""
import numpy as np, klib, sys, scipy.linalg as sl
def run(dims, a):
    m=len(a); n=len(dims)
    basis=[]
    for k in range(m):
        e=np.zeros(m,complex); e[k]=1; basis.append(e); basis.append(1j*e)
    Ns=[]; Ss=[]
    for b in basis:
        Ns.append(np.outer(a,b)-np.outer(b,a)); K=np.outer(a,b.conj())-np.outer(b,a.conj()); Ss.append(K.imag)
    def gramq(ops):
        Bo=[klib.Bmix(o,dims) for o in ops]
        F=np.array([o.ravel() for o in ops]); BF=np.array([o.ravel() for o in Bo])
        return np.real(F.conj()@BF.T)
    NN=gramq(Ns); SS=gramq(Ss)
    NN=(NN+NN.T)/2; SS=(SS+SS.T)/2
    # restrict to range of NN
    ev,U=np.linalg.eigh(NN); keep=ev>1e-10*ev.max()
    # check -SS on kernel of NN
    Uk=U[:,~keep]; Ur=U[:,keep]
    ker_S=np.linalg.eigvalsh(-Uk.T@SS@Uk) if Uk.shape[1] else [0]
    Ninv=Ur@np.diag(ev[keep]**-0.5)
    M=Ninv.T@(-SS)@Ninv; mu=np.linalg.eigvalsh((M+M.T)/2)
    cross=np.linalg.norm(Uk.T@SS@Ur)
    return 1/mu.max(), max(ker_S), cross
v=np.array([1,1j,0])/np.sqrt(2)
for n in range(2,int(sys.argv[1])+1):
    k=n-1
    ghz=np.zeros(2**k); ghz[0]=ghz[-1]=1/np.sqrt(2)
    a=np.kron(v,ghz)
    g,ks,cr=run([3]+[2]*k,a)
    pred=2+2/(2**(n-2)-(n%2))
    print(n,'g*(v x GHZ) =',g,' predicted',pred,'  max(-S) on ker N',ks,' cross',cr,flush=True)
