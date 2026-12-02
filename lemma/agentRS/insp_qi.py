import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rslib import *
np.set_printoptions(precision=4, suppress=True)
Y3=np.kron(np.kron(Y,Y),Y)
def Mj(u,j): return np.moveaxis(u.reshape(2,2,2),j,0).reshape(2,4)
def info(u0,u1):
    eps=u0@Y3@u1; out=[]
    for j in range(3):
        A=Mj(u0,j).T@Y@Mj(u1,j); S=(A+A.T)/2; sv=np.linalg.svd(S,compute_uv=False)
        out.append((round(sv.sum()**2,5), np.round(sv,4), round(4*np.sum(abs(S)**2)-abs(eps)**2,5)))
    return abs(eps)**2, out
rng=np.random.default_rng(5)
for s in range(8):
    p=torch.tensor(rng.standard_normal(32),requires_grad=True)
    from adv_qi import qi, frame
    opt=torch.optim.LBFGS([p],max_iter=600,line_search_fn='strong_wolfe',tolerance_grad=1e-12,tolerance_change=1e-15)
    def cl():
        opt.zero_grad(); v=qi(p); v.backward(); return v
    for _ in range(3): opt.step(cl)
    u0,u1=[x.detach().numpy() for x in frame(p)]
    e2,o=info(u0,u1); print('QI',round(qi(p).item(),8),'|eps|^2',round(e2,4)); [print('   F>=',x[0],'sv',x[1],'E_j',x[2]) for x in o]
