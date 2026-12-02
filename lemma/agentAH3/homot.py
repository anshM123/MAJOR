# homotopy in t: start from a saved config, re-optimise SEP(t, R) as t decreases
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch
from scipy.optimize import minimize
from core import *
from adv import make_stat
from adv2 import sep_ratio
f=sys.argv[1]; R=sys.argv[2]; theta=float(sys.argv[3]) if sys.argv[3]!='None' else None
ts=[float(eval(s)) for s in sys.argv[4].split(',')]
x=np.load(f); n,d=3,int(round((len(x)/8)**(1/3)))
rng=np.random.default_rng(0)
for t in ts:
    w,tau=make_stat('t=%r'%t,n)
    def fg(z):
        p=torch.tensor(z,requires_grad=True); r=sep_ratio(p,n,d,w,tau,R,theta,t); (-r).backward(); return -r.item(),p.grad.numpy().copy()
    best=(-1,None)
    for k in range(6):
        z0=x+ (0 if k==0 else 0.05*k)*rng.standard_normal(len(x))
        res=minimize(fg,z0,jac=True,method='L-BFGS-B',options={'maxiter':4000})
        if -res.fun>best[0]: best=(-res.fun,res.x)
    x=best[1]; print('t=%.4f R=%s max ratio %.8f'%(t,R,best[0]),flush=True)
    np.save('homot_%s_%.3f.npy'%(R,t),x)
