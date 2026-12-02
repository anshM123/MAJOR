import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rslib import *
n=int(sys.argv[1]); seed=int(sys.argv[2]); rng=np.random.default_rng(seed)
tY=torch.tensor(Y); tY3=torch.kron(torch.kron(tY,tY),tY)
def frame(p):
    M=torch.complex(p[:16].reshape(8,2),p[16:32].reshape(8,2)); Q,_=torch.linalg.qr(M); return Q[:,0],Q[:,1]
def qi(p):
    u0,u1=frame(p); eps=u0@tY3@u1; s=0
    for j in range(3):
        M0=torch.movedim(u0.reshape(2,2,2),j,0).reshape(2,4); M1=torch.movedim(u1.reshape(2,2,2),j,0).reshape(2,4)
        A=M0.T@tY@M1; S=(A+A.T)/2; s=s+torch.linalg.svdvals(S).sum()**2
    return s-1-2*eps.abs()**2
if __name__!="__main__": n=0
best=9; bp=None
for st in range(n):
    p=torch.tensor(rng.standard_normal(32),requires_grad=True)
    opt=torch.optim.LBFGS([p],max_iter=600,line_search_fn='strong_wolfe',tolerance_grad=1e-12,tolerance_change=1e-15)
    def cl():
        opt.zero_grad(); v=qi(p); v.backward(); return v
    for _ in range(3): opt.step(cl)
    v=qi(p).item(); print(st,round(v,9),flush=True)
    if v<best: best=v; bp=p.detach().numpy().copy()
if n: print("QI min",best); np.save('adv_qi_%d.npy'%seed,bp)
