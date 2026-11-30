# exact family: C = P_G (x) |x_t><x_t| (x) |0><0|^{n-3}, x_t = cos t|00>+sin t|11>  (both planes product-free for 0<t)
import sys; sys.path.insert(0,'/home/user/MAJOR/lemma/agentMID'); from midlib import *
s=0.4
def ket(w):
    v=torch.zeros(3**len(w),dtype=CD); v[int(''.join(map(str,w)),3)]=1; return v
for n in (3,4,5,6):
    mu=(1-2*s)*(1-s)**(n-1)
    for t in (0.1,0.3,math.pi/4):
        x=math.cos(t)*ket([0,0])+math.sin(t)*ket([1,1])
        P=torch.diag(torch.tensor([1,1,0],dtype=CD)); e=ket([0]*(n-3)) if n>3 else torch.ones(1,dtype=CD)
        C=torch.kron(torch.kron(P,torch.outer(x,x.conj())),torch.outer(e,e.conj()))
        X,Y,sv=frames(C)
        dx=prod_dist2([X[:,0],X[:,1]],n,starts=6,iters=200) if n<=5 else float('nan')
        v=(q(C,n,s)/torch.sum(abs(C)**2)).item()
        print(f'n={n} t={t:.3f}: q/|C|^2={v:.6f} mu_n={mu:.6f} ratio={v/mu:.4f}  d^2(ranC)={dx:.4f} (sin^2 t={math.sin(t)**2:.4f})')
