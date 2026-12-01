"""Evaluate every variant at stored points: python3 eval_worst.py n file1 [file2 ...]"""
import sys; sys.path.insert(0,'/home/user/MAJOR/lemma/agentREM')
from extra import *
np.set_printoptions(precision=4, suppress=True)
n=int(sys.argv[1])
for f in sys.argv[2:]:
    C=torch.tensor(np.load(f)); C=C/C.abs().pow(2).sum().sqrt(); Y,Z=rank2_factors(C)
    Rn=R(C,n).item(); m,per,_=min_contraction(C,n,starts=60,rng=np.random.default_rng(7))
    g=[gsci_min(Y,Z,n,i,starts=6) for i in range(n)]
    Dn,f2=Dk(Y,Z,n); dm=dsci_min(Y,Z,n,starts=4)
    eg=max(x.item() for x in egs_ratios(C,n)); nc=max(x.real.item() for x in noclick_ratios(C,n))
    marg=[]
    for i in range(n):
        T=Y.T.reshape(2,*([3]*n)).movedim(i+1,1).reshape(2,3,-1); ev=np.linalg.eigvalsh(torch.einsum('kap,kbp->ab',T,T.conj()).numpy()); marg.append(ev[0]/ev[-1])
    print(f"{f}: R/mu_n={Rn/mu(n):.4f} sv={torch.linalg.svdvals(C)[:2].numpy()} min-local-eig(ran)={np.round(marg,4)}")
    print(f"   SCI(V3) ratio={Rn/(0.6*m):.6f}  per-site m/mu={np.round(np.array(per)/mu(n-1),4)}")
    print(f"   V4a kappa={(Rn-mu(n))/(0.6*(m-mu(n-1))):.4f}")
    print(f"   V4c GSCI ratio={Rn/(0.6*min(g)):.4f}  gsci/mu per site={np.round(np.array(g)/mu(n-1),4)}")
    print(f"   V4b D_n/|C|^2={(Dn/f2).item():.5f}  min contr D/|X|^2={dm:.5f}  DSCI ratio={(Dn/f2).item()/(0.6*dm) if dm>1e-12 else float('inf'):.4f}")
    print(f"   V2a EGS={eg:.4f}  V2b NC={nc:.4f}", flush=True)
