# Condition C_r: Theta = Gamma^{T_2} (partial transpose on copy 2). For r-dim subspaces S1 (copy 1), S2 (copy 2),
# ||P Theta P|| <= 1 with P = P_S1 (x) P_S2 ?  C_2 implies U(n) [see UN.md]. C_1 = diagonal U.
import torch, sys, itertools
torch.set_default_dtype(torch.float64)
def theta_s(n,d,s):
    I=torch.eye(d*d,dtype=torch.complex128); Om=torch.zeros(d*d,dtype=torch.complex128)
    for i in range(d): Om[i*d+i]=1
    O=torch.outer(Om,Om)              # = d * |Omega><Omega|  (= F^{T_2})
    site=I-s*O
    # sites ordered (c1s1,c2s1),(c1s2,c2s2),... -> reorder to (c1 sites)(c2 sites)
    T=site
    for k in range(1,n): T=torch.kron(T,site)
    T=(T-(1-s)*torch.eye(d**(2*n),dtype=torch.complex128))/s
    perm=[2*i for i in range(n)]+[2*i+1 for i in range(n)]
    T=T.reshape((d,)*(4*n)).permute(perm+[2*n+p for p in perm]).reshape(d**(2*n),d**(2*n))
    return T
def run(n,d,s,r,starts=6,seed=0):
    Th=theta_s(n,d,s); D=d**n; torch.manual_seed(seed); best=0
    for st in range(starts):
        P=torch.randn(4,D,r).requires_grad_(True)
        opt=torch.optim.LBFGS([P],max_iter=2000,line_search_fn='strong_wolfe',tolerance_grad=1e-12,tolerance_change=1e-15)
        def comp():
            V1,_=torch.linalg.qr(torch.complex(P[0],P[1])); V2,_=torch.linalg.qr(torch.complex(P[2],P[3]))
            V=torch.kron(V1,V2); M=V.conj().T@Th@V; return torch.linalg.eigvalsh((M+M.conj().T)/2)
        def cl():
            opt.zero_grad(); e=comp(); l=-torch.maximum(e[-1],-e[0]); l.backward(); return l
        opt.step(cl)
        with torch.no_grad(): e=comp(); v=max(e[-1].item(),-e[0].item())
        best=max(best,v)
    return best
if __name__=='__main__':
    n,d,r=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[4]); s=float(eval(sys.argv[3]))
    print('n',n,'d',d,'s',round(s,4),'r',r,'max compression norm',run(n,d,s,r),flush=True)
