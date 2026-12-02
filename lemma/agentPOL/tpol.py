"""torch library: exact first-order objects via the 2-qubit formula
   g_j(U,V) = inf_A 4 Tr[(1xA) rho_j (1xA)^+ (1/2 - sig_j)],  g_j(U,U) = 2(sum lam)^2 - 4 sum lam^2 (PROVED lower bound; = for full rank)."""
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch
torch.set_default_dtype(torch.float64)
cd=torch.complex128
I2=torch.eye(2,dtype=cd); sy=torch.tensor([[0,-1j],[1j,0]],dtype=cd); SS=torch.kron(sy,sy)
PAt=[I2,torch.tensor([[0,1],[1,0]],dtype=cd),sy,torch.tensor([[1,0],[0,-1]],dtype=cd)]
def frame(p):  # 32 reals -> orthonormal 8x2
    M=torch.complex(p[:16].reshape(8,2),p[16:32].reshape(8,2)); Q,_=torch.linalg.qr(M); return Q
def psi_of(Q): return Q.reshape(-1)/np.sqrt(2)   # psi[(abc),l]
def Psi(psi,j):  # rows (j,L), cols (others)
    T=psi.reshape(2,2,2,2); oth=[x for x in range(3) if x!=j]
    return T.permute(j,3,*oth).reshape(4,4)
def rho(psi,j): P=Psi(psi,j); return P@P.conj().T
def Amat(a):
    M=torch.complex(a[:4],a[4:]).reshape(2,2); d=torch.linalg.det(M); return M/torch.sqrt(d)
def VA(A,r,s):
    B=torch.kron(I2,A); return 4*torch.real(torch.trace(B@r@B.conj().T@(0.5*torch.eye(4,dtype=cd)-s)))
def lams(psi,j):
    P=Psi(psi,j); return torch.linalg.svdvals(P.T@SS@P)
def guu(psi,j):
    l=lams(psi,j); return 2*l.sum()**2-4*(l**2).sum()
def mvals(psi):
    out=[]
    for j in range(3):
        r=rho(psi,j); R=torch.stack([torch.stack([torch.real(torch.trace(r@torch.kron(PAt[m],PAt[n]))) for n in range(4)]) for m in range(4)])
        out.append((R[1:,1:]**2).sum()-(R[1:,0]**2).sum())
    return torch.stack(out)
def comps(psi, eps=1e-12):
    m=mvals(psi); D2=torch.stack([(3+m[j]-m[(j+1)%3]-m[(j+2)%3])/8 for j in range(3)]); X2=(m.sum()-1)/8
    return torch.sqrt(torch.clamp(D2,min=eps)), torch.sqrt(torch.clamp(X2,min=eps))
