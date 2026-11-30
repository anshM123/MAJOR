# sup over rank-r C (unrestricted) of ||P_V1 C||^2/||C||^2, V1 = sector {exactly one identity site}
import torch, numpy as np, sys
torch.set_default_dtype(torch.float64)
n=int(sys.argv[1]); d=int(sys.argv[2]); r=int(sys.argv[3]); seeds=int(sys.argv[4])
D=d**n
def proj_sector(C):
    # decompose: per site, P_id(c)=Tr(c)1/d, P_tl = 1-P_id ; want sector: exactly one site identity
    T=C.reshape((d,)*(2*n))
    out=0
    for i in range(n):
        X=T
        for j in range(n):
            if j==i:
                tr=torch.diagonal(X,dim1=j,dim2=n+j).sum(-1) # removes axes
                X=torch.eye(d,dtype=C.dtype).reshape(*([1]*0),d,d)
                # rebuild below
        # simpler: use matrix approach
    return None
def sector_proj(C):
    # apply per site superop: for site in S_id: c -> Tr c 1/d ; else c -> c - Tr c 1/d ; sum over S_id of size 1
    T=C.reshape((d,)*(2*n))
    def apply(T,j,mode):
        tr=torch.diagonal(T,dim1=j,dim2=n+j).sum(-1)  # shape without j, n+j
        # reinsert
        e=torch.eye(d,dtype=T.dtype)/d
        tr=tr.unsqueeze(j).unsqueeze(n+j)
        idpart=tr*e.reshape([d if k in (j,n+j) else 1 for k in range(2*n)])
        return idpart if mode=='id' else T-idpart
    out=0
    for i in range(n):
        X=T
        for j in range(n):
            X=apply(X,j,'id' if j==i else 'tl')
        out=out+X
    return out.reshape(D,D)
best=0
for s in range(seeds):
    torch.manual_seed(s)
    W=torch.randn(4,D,r,requires_grad=True)
    opt=torch.optim.Adam([W],lr=0.02)
    for it in range(3000):
        X=torch.complex(W[0],W[1]);Y=torch.complex(W[2],W[3]);C=X@Y.conj().T
        P=sector_proj(C)
        val=(P.abs()**2).sum()/(C.abs()**2).sum()
        opt.zero_grad(); (-val).backward(); opt.step()
    best=max(best,val.item()); print(s,val.item(),flush=True)
print('best',best)
