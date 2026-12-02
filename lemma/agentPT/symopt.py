import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentPT")
import numpy as np
from scipy.optimize import minimize
from symeval import evalf
n=int(sys.argv[1]); f0=np.array([float(x) for x in sys.argv[2].split(',')])
obj=lambda f: -evalf(n,np.r_[f,f0[-1]])[0]
res=minimize(obj,f0[:-1],method='Nelder-Mead',options={'xatol':1e-4,'fatol':1e-7,'maxiter':int(sys.argv[3]) if len(sys.argv)>3 else 600})
f=np.r_[res.x,f0[-1]]; rt,qq,ev,sl=evalf(n,f)
print('n=%d best f=%s lmin/q=%.5f q/mu=%.4f slack=%.3f Rev=%s'%(n,np.round(f/np.min(np.abs(f)),4),rt,qq,sl,np.round(ev,3)),flush=True)
