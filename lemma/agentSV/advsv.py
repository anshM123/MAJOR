import numpy as np, sys
from scipy.optimize import minimize
exec(open('sv.py').read().split("if __name__")[0])
n=int(sys.argv[1]); d=int(sys.argv[2]); rng=np.random.default_rng(int(sys.argv[3])); starts=int(sys.argv[4]); D=d**n
def unpack(p):
    p=p[:4*D]+1j*p[4*D:]; return p[:2*D].reshape(D,2)@p[2*D:].reshape(2,D)
worst=9
for t in range(starts):
    res=minimize(lambda p: svslack(unpack(p),n,d)[0],rng.standard_normal(8*D),method='L-BFGS-B',options={'maxiter':2000})
    v,R=svslack(unpack(res.x),n,d); sv=np.linalg.svd(unpack(res.x),compute_uv=False)
    worst=min(worst,v); print('n=%d d=%d start %d SVslack=%.7f R/mu=%.4f sv-ratio=%.3f'%(n,d,t,v,R,sv[1]/sv[0]),flush=True)
print('WORST',worst)
