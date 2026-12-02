"""kappa(m) = max over diagonal plane instruments x of min_pi c_pi,  c_pi = 1/(m_a/x_{pi,b} + m_b/x_{pi,a});
x_{01,0}=al, x_{02,0}=1-al, x_{01,1}=be, x_{12,1}=1-be, x_{02,2}=ga, x_{12,2}=1-ga."""
import numpy as np
from scipy.optimize import minimize
def cs(v, m):
    al, be, ga = np.clip(v, 1e-9, 1-1e-9)
    c01 = 1/(m[0]/be + m[1]/al); c02 = 1/(m[0]/ga + m[2]/(1-al)); c12 = 1/(m[1]/(1-ga) + m[2]/(1-be))
    return np.array([c01, c02, c12])
def kappa(m):
    g = np.linspace(0.02, 0.98, 25); best = 0; arg = None
    for al in g:
        for be in g:
            for ga in g:
                v = cs((al, be, ga), m).min()
                if v > best: best, arg = v, (al, be, ga)
    o = minimize(lambda v: -cs(v, m).min(), arg, method='Nelder-Mead', options={'xatol': 1e-10, 'fatol': 1e-12})
    return max(best, -o.fun)
rng = np.random.default_rng(0); worst = (9, None)
for m in [np.ones(3)/3] + [rng.dirichlet(np.ones(3)) for _ in range(150)]:
    k = kappa(m)
    if k < worst[0]: worst = (k, m)
print('uniform', kappa(np.ones(3)/3), ' worst', worst)
print('--- try candidate x formulas')
def cand(m, form):
    a, b, c = m
    if form == 1:   # x_{(ab),a} = sqrt-type
        f = lambda ma, mb, mc: np.sqrt(mb)/(np.sqrt(mb)+np.sqrt(mc)) if mb+mc > 0 else .5
    if form == 2:
        f = lambda ma, mb, mc: (mb + ma)/(mb + mc + 2*ma)
    if form == 3:
        f = lambda ma, mb, mc: (mb + 1/3)/(mb + mc + 2/3)
    al = f(a, b, c); be = f(b, a, c); ga = f(c, a, b)    # al=x_{01,0}, be=x_{01,1}, ga=x_{02,2}
    return cs((al, be, ga), m).min()
for form in (1, 2, 3):
    w = min(cand(m, form) for m in [rng.dirichlet(np.ones(3)) for _ in range(20000)] + [np.ones(3)/3, np.array([.5, .5, 0]), np.array([1, 0, 0])])
    print(form, w)
