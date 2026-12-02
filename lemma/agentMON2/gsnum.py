"""NUMERICAL evidence for GS_n: sum_k (-1)^k C(k,2) P_k >= 0 for rank-2 PSD C.  Adversarial (L-BFGS, random + near-GHZ starts),
   ratio-normalised by sum_{k>=1} P_k, and structured families (GHZ+-_m (x) product, Dicke pairs, W-core, [[5,1,3]], random)."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch, itertools, math
from advgs import run, patterns
torch.set_default_dtype(torch.float64)
def GS(P): return sum((-1)**k*math.comb(k,2)*P[k] for k in range(len(P)))
def ket(bits,d):
    v=np.zeros(d**len(bits),complex); i=0
    for b in bits: i=i*d+b
    v[i]=1; return v
def dicke(n,k):
    v=np.zeros(2**n,complex)
    for S in itertools.combinations(range(n),k): v[sum(1<<(n-1-j) for j in S)]=1
    return v/np.linalg.norm(v)
def code513():
    # stabilisers of [[5,1,3]]: XZZXI and cyclic shifts; code projector = prod (1+g)/2
    X=np.array([[0,1],[1,0]]);Z=np.diag([1,-1]);I=np.eye(2)
    gens=[]; base=[X,Z,Z,X,I]
    for s in range(4):
        ops=base[-s:]+base[:-s] if s else base
        g=ops[0]
        for o in ops[1:]: g=np.kron(g,o)
        gens.append(g)
    P=np.eye(32)
    for g in gens: P=P@(np.eye(32)+g)/2
    w,V=np.linalg.eigh(P); return V[:,w>0.5]
def evalP(V,n,d): return patterns(torch.tensor(V),n,d).numpy()
if __name__=='__main__':
    mode=sys.argv[1]
    if mode=='adv':
        n,d,st=int(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4])
        a=[(-1)**k*math.comb(k,2) for k in range(n+1)]
        v,x=run(n,d,a,starts=st,seed=7)
        print(f'[GS-adv] n={n} d={d} starts={st}: min GS/sum_(k>=1)P_k = {v:.3e}',flush=True)
    else:
        rng=np.random.default_rng(1)
        rows=[]
        for n in range(3,8):
            for m in range(2,n+1):
                g0=np.kron(ket([0]*m,2),ket([0]*(n-m),2)); g1=np.kron(ket([1]*m,2),ket([0]*(n-m),2))
                for (al,be,ph) in [(0.5,0.5,0),(0.8,0.2,0),(0.5,0.5,1),(0.7,0.3,1)]:
                    u=(g0+g1)/np.sqrt(2) if ph else g0; w=(g0-g1)/np.sqrt(2) if ph else g1
                    P=evalP(np.stack([np.sqrt(al)*u,np.sqrt(be)*w],1),n,2); rows.append((f'GHZ{"+-" if ph else ""}_{m}(x)0 n={n} a={al}',GS(P),P[1:].sum()))
            for k in range(0,n+1):
                for l in range(k+1,n+1):
                    P=evalP(np.stack([dicke(n,k),dicke(n,l)],1)/np.sqrt(2),n,2); rows.append((f'Dicke({k},{l}) n={n}',GS(P),P[1:].sum()))
            W=dicke(n,1); z=ket([0]*n,2); P=evalP(np.stack([z,W],1)/np.sqrt(2),n,2); rows.append((f'W-core n={n}',GS(P),P[1:].sum()))
            for s in range(5):
                V=rng.standard_normal((2**n,2))+1j*rng.standard_normal((2**n,2)); V/=np.linalg.norm(V)
                P=evalP(V,n,2); rows.append((f'random n={n}',GS(P),P[1:].sum()))
        V=code513()/np.sqrt(2); P=evalP(V,5,2); rows.append(('[[5,1,3]] projector/2',GS(P),P[1:].sum()))
        print('[[5,1,3]] P_k =',np.round(P,6))
        for name,g,mass in rows: print(f'{name:40s} GS = {g:+.6f}   GS/mass = {g/mass if mass>1e-14 else float("nan"):+.4f}')
        print('[GS-fam] min GS/mass over families:',min(g/m for _,g,m in rows if m>1e-14))
