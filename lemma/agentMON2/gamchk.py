import sys; sys.path.insert(0,'.')
import numpy as np, torch, math
torch.set_default_dtype(torch.float64)
def pT(V,m,d=2):
    X=V.reshape((d,)*m+(V.shape[1],)); f=[]
    for R in range(2**m):
        keep=[j for j in range(m) if R>>j&1]; rest=[j for j in range(m) if not R>>j&1]
        M=X.permute(*(keep+rest+[m])).reshape(d**len(keep),-1); G=M@M.conj().T; f.append((G.abs()**2).sum())
    f=torch.stack(f); H=torch.tensor([[(-1)**bin(R&T).count('1') for R in range(2**m)] for T in range(2**m)],dtype=torch.float64)/2**m
    return H@f
def Gamma(p,m):
    L=m-1; tot=0
    for U in range(2**m):
        k=bin(U).count('1')
        if k%2==0: continue
        tot+= (-1 if U>>L&1 else 1)*(k-(U>>L&1))*p[U]
    return tot
rng=np.random.default_rng(0); n=4
for trial in range(3):
    psi=torch.tensor(rng.standard_normal(2**(n+1))+1j*rng.standard_normal(2**(n+1))); psi=psi/torch.linalg.norm(psi)
    T=psi.reshape([2]*(n+1))   # factors 0..n-1 sites, n = L
    V=T.reshape(2**n,2); P=pT(V,n); Pk=[P[[t for t in range(2**n) if bin(t).count('1')==k]].sum() for k in range(n+1)]
    gs=sum((-1)**k*math.comb(k,2)*Pk[k] for k in range(n+1))
    tot=0
    for j in range(n):
        others=[x for x in range(n+1) if x!=j]   # sites != j, then L last
        Vj=T.permute(*(others+[j])).reshape(2**n,2); tot+=Gamma(pT(Vj,n),n)
    print(float(gs), float(0.5*tot))
