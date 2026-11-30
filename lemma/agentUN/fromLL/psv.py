# singular values of Psi(ab^dag), Psi = 2 V - id, V = (x)(id - 1/2 Tr(.) I), for random a,b
import torch, sys
torch.set_default_dtype(torch.float64)
def Vmap(Y,n,s=.5):
    T=Y.reshape((3,)*(2*n)); I3=torch.eye(3,dtype=Y.dtype)
    for i in range(n):
        tr=torch.diagonal(T,dim1=i,dim2=n+i).sum(-1)
        T=T-s*torch.movedim(torch.einsum('...,ab->...ab',tr,I3),(-2,-1),(i,n+i))
    return T.reshape(3**n,3**n)
def Psi(M,n,s=.5): return Vmap(M,n,s)/s-(1/s-1)*M
if __name__=='__main__':
    n=int(sys.argv[1]); torch.manual_seed(1)
    for k in range(5):
        a=torch.randn(3**n,dtype=torch.complex128); b=torch.randn(3**n,dtype=torch.complex128); a/=a.norm(); b/=b.norm()
        if k==0: b=a
        sv=torch.linalg.svdvals(Psi(torch.outer(a,b.conj()),n)); print(sv.numpy().round(3)[:12], '... min',sv.min().item())
