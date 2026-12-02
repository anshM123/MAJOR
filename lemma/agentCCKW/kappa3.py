import numpy as np
from scipy.optimize import minimize
def cs(v, m):
    al, be, ga = np.clip(v, 1e-12, 1-1e-12)
    return np.array([1/(m[0]/be + m[1]/al), 1/(m[0]/ga + m[2]/(1-al)), 1/(m[1]/(1-ga) + m[2]/(1-be))])
for m in [(1/3,1/3,1/3), (.5,.25,.25), (.4,.3,.3), (.5,.5,0), (.6,.3,.1), (.45,.45,.1), (.2,.4,.4)]:
    m = np.array(m); best = None
    for s in range(30):
        o = minimize(lambda v: -cs(v, m).min(), np.random.rand(3), method='Nelder-Mead', options={'xatol':1e-12,'fatol':1e-14,'maxiter':5000})
        if best is None or o.fun < best.fun: best = o
    al, be, ga = best.x
    print(m, 'kappa', round(-best.fun, 6), ' x01,0', round(al,4), 'x01,1', round(be,4), 'x02,0', round(1-al,4), 'x02,2', round(ga,4), 'x12,1', round(1-be,4), 'x12,2', round(1-ga,4), 'c', np.round(cs(best.x, m), 5))
