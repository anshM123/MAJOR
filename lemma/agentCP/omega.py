# Omega = sum_a vec(X^T eps_a Y) vec(.)^dag + X^dag X (x) Y^dag Y  (4x4 on aux1(x)aux2)
# check D(C) = Tr[Xi F]; then minimise lambda_min(Omega^Gamma)/Tr Omega on rank-2 slice (penalty)
import sys, torch, numpy as np, itertools
from s22lib import *
eps=torch.zeros(3,3,3,dtype=torch.complex128)
for (a,i,j),s in [((0,1,2),1),((1,2,0),1),((2,0,1),1),((0,2,1),-1),((1,0,2),-1),((2,1,0),-1)]: eps[a,i,j]=s
def Bmat(X,Y,n):
    # returns M[a,k,l] = x_k^T eps_a y_l, shape (3^n,2,2)
    TX=X.reshape((3,)*n+(X.shape[1],)); TY=Y.reshape((3,)*n+(Y.shape[1],))
    T=torch.einsum('...k,...l->...kl',TX.reshape(-1,X.shape[1]),torch.ones(1,dtype=X.dtype))  # placeholder
    # build full x(x)y tensor: shape (3^n,2) x (3^n,2) -> (3,)*n,(3,)*n,2,2
    T=torch.einsum('ak,bl->abkl',X,Y).reshape((3,)*(2*n)+(X.shape[1],Y.shape[1]))
    for s in range(n):
        # contract axis s (x-site s) and axis n (y-site s, which moves to position n after previous contractions?)
        # we keep layout: [a_0..a_{s-1}, x_s..x_{n-1}, y_s..y_{n-1}, k,l]
        m=n-s  # remaining x sites
        T=torch.tensordot(eps,T,dims=([1,2],[s,s+m]))  # result: a, then remaining axes
        # move new 'a' axis to position s
        T=torch.movedim(T,0,s)
    return T.reshape(3**n,X.shape[1],Y.shape[1])
def omega(X,Y,n):
    M=Bmat(X,Y,n)
    v=M.reshape(M.shape[0],-1)
    Xi=v.T@v.conj()   # Xi[(kl),(k'l')] = sum_a M_kl conj(M_k'l')  -> check orientation
    Xi=v.conj().T@v   # sum_a conj(M_kl) M_k'l'
    G1=X.conj().T@X; G2=Y.conj().T@Y
    return Xi, Xi+torch.kron(G1,G2)
F=torch.zeros(4,4,dtype=torch.complex128)
for k in range(2):
    for l in range(2): F[k*2+l,l*2+k]=1
def PT(O):
    return O.reshape(2,2,2,2).permute(0,3,2,1).reshape(4,4)
if __name__=='__main__':
    n=int(sys.argv[1]); mode=sys.argv[2]
    D=3**n
    if mode=='check':
        torch.manual_seed(0)
        X=torch.randn(D,2,dtype=torch.complex128);Y=torch.randn(D,2,dtype=torch.complex128)
        Xi,Om=omega(X,Y,n)
        C=X@Y.conj().T
        # alternating sum via partial traces
        tot=0
        Ct=C.reshape((3,)*(2*n))
        for r in range(n+1):
            for J in itertools.combinations(range(n),r):
                T=Ct
                # trace sites in J (descending to keep indices)
                cur=list(range(n))
                for s in sorted(J,reverse=True):
                    m=len(cur); p=cur.index(s)
                    T=torch.diagonal(T,dim1=p,dim2=m+p).sum(-1); cur.pop(p)
                tot+=(-1)**r*(T.abs()**2).sum()
        print('D partial traces',tot.item(),' Tr Xi F',torch.trace(Xi@F).real.item(),' |C|^2',(C.abs()**2).sum().item(), torch.trace(Om@F).real.item()-tot.item())
