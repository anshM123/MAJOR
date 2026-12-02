# Test whether the quartic Hermitian form F(Psi,Phi) = <Psi Phi|X|Psi Phi> + <Psi Psi|G|Psi Psi> + <Phi Phi|G|Phi Phi>
# is a Hermitian sum of squares, i.e. its (unique) Gram matrix on Sym^2(V), V = (H(x)L) + (H(x)L), is PSD.
import sys; sys.path.insert(0,'.')
import numpy as np
def ops(d):
    n=d*d*2  # dim H(x)L, index order (a,b,l)
    I=np.eye(n)
    def perm(swapA,swapB,swapL):
        P=np.zeros((n*n,n*n))
        for a in range(d):
         for b in range(d):
          for l in range(2):
           for a2 in range(d):
            for b2 in range(d):
             for l2 in range(2):
              src=((a*d+b)*2+l)*n+((a2*d+b2)*2+l2)
              A1,A2=(a2,a) if swapA else (a,a2); B1,B2=(b2,b) if swapB else (b,b2); L1,L2=(l2,l) if swapL else (l,l2)
              dst=((A1*d+B1)*2+L1)*n+((A2*d+B2)*2+L2)
              P[dst,src]=1
        return P
    return n,perm
def FLphase(d,lam):
    # diag(1 on l=l'), lam-bar on |01><10|, lam on |10><01| acting on L,L' tensored with identity on A,B,A',B'
    n=2*d*d; M=np.zeros((n*n,n*n),complex)
    for a in range(d):
     for b in range(d):
      for a2 in range(d):
       for b2 in range(d):
        for l in range(2):
         for l2 in range(2):
          src=((a*d+b)*2+l)*n+((a2*d+b2)*2+l2); dst=((a*d+b)*2+l2)*n+((a2*d+b2)*2+l)
          ph=1 if l==l2 else (np.conj(lam) if (l,l2)==(1,0) else lam)
          M[dst,src]+=ph
    return M
def gram_min(d,X,G):
    n=2*d*d; N=2*n
    # embed: V = C^N, Psi = first n coords, Phi = last n
    P1=np.zeros((n,N)); P1[:,:n]=np.eye(n); P2=np.zeros((n,N)); P2[:,n:]=np.eye(n)
    K12=np.kron(P1,P2); K11=np.kron(P1,P1); K22=np.kron(P2,P2)
    Mp=K12.T@X@K12+K11.T@G@K11+K22.T@G@K22
    # symmetric projector on V(x)V
    S=np.zeros((N*N,N*N))
    for i in range(N):
        for j in range(N):
            S[i*N+j,i*N+j]+=0.5; S[j*N+i,i*N+j]+=0.5
    # orthonormal basis of Sym^2
    w,U=np.linalg.eigh(S); B=U[:,w>0.5]
    Msym=B.conj().T@Mp@B; Msym=(Msym+Msym.conj().T)/2
    return np.linalg.eigvalsh(Msym)
if __name__=="__main__":
    d=int(sys.argv[1]); n,perm=ops(d); I=np.eye(n*n)
    FA=perm(1,0,0); FB=perm(0,1,0); FL=perm(0,0,1)
    PaL=(I-FL)/2; PaA=(I-FA)/2; PaB=(I-FB)/2
    LA=I-FA; LB=I-FB
    ev=gram_min(d,(I-FA@FB)@FL,PaL); print('AH1 full min eig',ev[:3])
    ev=gram_min(d,LA@FL,PaA@PaL); print('P1_A min eig',ev[:3])
    ev=gram_min(d,(LA+LB+LA@LB)@FL,PaL); print('L1 min eig',ev[:3])
