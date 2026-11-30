import numpy as np, sys, time
from loclib import *
from points import *
from run3 import zero_modes, sector_weights
mode=sys.argv[1]; n=int(sys.argv[2]); seed=int(sys.argv[3]) if len(sys.argv)>3 else 0
if mode=='sf': C,res=spinflip_point(n,seed); print('GN residual',res)
elif mode=='pv': C=prodvec_point(n)
elif mode=='pad2': C=padded2_point(n)
elif mode=='spec': C=spectator_point(); n=3
elif mode=='onexc':
    rng=np.random.default_rng(seed); Z=rng.standard_normal((n,2))+1j*rng.standard_normal((n,2))
    X0,Y0=onex(Z[:,0],Z[:,1]); C=X0@Y0.conj().T
X0,Y0=to_XY(C)
t=time.time(); pt=Point(X0,Y0,n); 
print(mode,'n',n,'slice res',pt.slice_res,'f0',pt.f0,'s',pt.s,'qubit-frame',pt.qubit)
pt.build_A(); pt.analyse()
print('rank A',pt.rank,'k',pt.k,'gnorm',pt.gnorm,'stat res',pt.stat_res,'W tan',pt.W_tan,'time',round(time.time()-t,1),flush=True)
ev,Z,Zc,rs=zero_modes(pt)
print('min eig',ev[:3],'#zero',Z.shape[1],'sym rank',rs,'non-sym zero',Zc.shape[1])
pos=ev[ev>1e-7]; print('smallest positive', np.round(pos[:8],5))
if pt.qubit:
    w=np.array([sector_weights(pt,pt.K@Zc[:,j]) for j in range(Zc.shape[1])])
    print('non-sym zero modes: max leak weight', np.max(w[:,1:]) if len(w) else None)
np.save(f'H_{mode}_{n}_{seed}.npy',dict(ev=ev,nzero=Z.shape[1],sym=rs),allow_pickle=True)
