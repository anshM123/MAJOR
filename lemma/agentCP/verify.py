# independent verification: given C (3^n x 3^n), check slice (all |J|>=2), rank, and CP via brute-force partial traces
import torch,sys,itertools
from cplib import ptrace, CD
torch.set_default_dtype(torch.float64)
def verify(C,n):
    Ct=C.reshape((3,)*(2*n)); S=(C.abs()**2).sum()
    mx=max(((ptrace(Ct,J,n).abs()**2).sum()/S).item() for r in range(2,n+1) for J in itertools.combinations(range(n),r))
    U,s,Vh=torch.linalg.svd(C); x=U[:,:2]; y=Vh[:2].conj().T
    ops=[torch.outer(x[:,k],y[:,l].conj()) for k in range(2) for l in range(2)]
    allJ=[J for r in range(n+1) for J in itertools.combinations(range(n),r)]
    G=torch.zeros(4,4,dtype=CD)
    for J in allJ:
        T=torch.stack([ptrace(o.reshape((3,)*(2*n)),J,n).reshape(-1) for o in ops])
        G+= (-1)**len(J)*(T.conj()@T.T)
    G+=torch.eye(4,dtype=CD)
    e,V=torch.linalg.eigh(G); L=V[:,0].reshape(2,2); Cp=x@L@y.conj().T
    Q=sum((-1)**len(J)*(ptrace(Cp.reshape((3,)*(2*n)),J,n).abs()**2).sum() for J in allJ)+(Cp.abs()**2).sum()
    QC=sum((-1)**len(J)*(ptrace(Ct,J,n).abs()**2).sum() for J in allJ)+S
    return dict(sv=s[:3].tolist(),max_rel_slice=mx,eigG=e.tolist(),Q_at_L=Q.item(),L_sv=torch.linalg.svdvals(L).tolist(),SC_value=(QC/S).item())
if __name__=='__main__':
    n=int(sys.argv[1]); x,y,s=torch.load(sys.argv[2]); C=x@torch.diag(s.to(CD))@y.conj().T
    for k,v in verify(C,n).items(): print(k,v)
