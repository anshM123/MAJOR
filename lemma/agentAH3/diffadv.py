# maximise  [ sum_S w_S(|zeta_S| - sqrt(E0E1)) - R ] / (D_U D_V + sum_S w_S sqrt(E0 E1))   ; valid iff <= 0
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch
from scipy.optimize import minimize
from core import *
from adv import unpack, make_stat
from adv2 import Rfun
def val(p,n,d,w,tau,R,theta):
    u0,u1,v0,v1=unpack(p,n,d,theta)
    zeta,E0,E1=frame_quantities(u0,u1,v0,v1)
    lhs=sum(w[S]*(zeta[S].abs()-sqrtp(E0[S]*E1[S])) for S in zeta)
    en=sum(w[S]*sqrtp(E0[S]*E1[S]) for S in zeta)
    DD=sqrtp(wedge2(u0,u1))*sqrtp(wedge2(v0,v1))
    return (lhs-tau*Rfun(R,u0,u1,v0,v1,tau))/(DD+en+1e-12)
def run(wname,R,d,starts,seed,thetas=(None,0.3,0.6,1.0,1.4),extra=(),n=int(os.environ.get('NSITES','3'))):
    w,tau=make_stat(wname,n); rng=np.random.default_rng(seed); D=d**n; best=(-9,None,None)
    for th in thetas:
        def fg(x):
            p=torch.tensor(x,requires_grad=True); r=val(p,n,d,w,tau,R,th); (-r).backward(); return -r.item(),p.grad.numpy().copy()
        bt=-9
        from robust import structured
        seeds=[rng.standard_normal(8*D) for _ in range(starts)]+[np.load(f) for f in extra]
        if n==3: seeds+=structured(d,n,rng)
        for x0 in seeds:
            if len(x0)!=8*D: continue
            res=minimize(fg,x0,jac=True,method='L-BFGS-B',options={'maxiter':3000})
            if -res.fun>bt: bt=-res.fun
            if -res.fun>best[0]: best=(-res.fun,res.x,th)
        print('   theta',th,'max %.3e'%bt,flush=True)
    return best
if __name__=='__main__':
    wname,R,d,starts,seed=sys.argv[1],sys.argv[2],int(sys.argv[3]),int(sys.argv[4]),int(sys.argv[5])
    b=run(wname,R,d,starts,seed,extra=sys.argv[6:])
    print('DIFF %s %s d=%d: max normalised excess %.3e (theta %s)'%(wname,R,d,b[0],b[2]),flush=True)
    np.save('diff_%s_%s_d%d.npy'%(wname.replace('/','_'),R,d),b[1])
