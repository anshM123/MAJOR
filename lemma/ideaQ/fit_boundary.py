# Fit candidate boundary curves to the numerical k=2 boundary (feasible points only).
import json, numpy as np
from scipy.optimize import least_squares
pts = [(d['t1'], d['t2max']) for d in json.load(open('/home/user/MAJOR/lemma/ideaQ/k2_boundary.json')) if d['t2max'] is not None]
t1 = np.array([p[0] for p in pts]); t2 = np.array([p[1] for p in pts])
print('feasible boundary points (t1, t2max):'); [print(f'  {a:.2f}  {b:.7f}') for a, b in zip(t1, t2)]
cands = {
 'box: t2 = 1/2 (no fit parameter)': lambda p, a: np.full_like(a, 0.5),
 'hyperbola t1*t2 = c': lambda p, a: p[0] / np.maximum(a, 1e-9),
 '(1+t1)(1+t2) = c': lambda p, a: p[0] / (1 + a) - 1,
 'log-sum: a*log(1-t1)+b*log(1-t2)=c  -> t2 = 1-exp((c-a*log(1-t1))/b)': lambda p, a: 1 - np.exp((p[0] - p[1] * np.log(1 - a)) / p[2]),
 'linear: t2 = p0 + p1*t1': lambda p, a: p[0] + p[1] * a,
}
for name, f in cands.items():
    npar = 1 if name.startswith('box') or name.startswith('hyper') or name.startswith('(1+') else (3 if name.startswith('log') else 2)
    if npar == 1 and name.startswith('box'):
        res_s = np.array([0.0]); pred = f(None, t1)
        rms = np.sqrt(np.mean((pred - t2) ** 2)); print(f'{name:70s} rms={rms:.2e}')
        continue
    best = None
    for s in range(20):
        p0 = np.random.default_rng(s).uniform(0.1, 1.5, npar)
        try:
            r = least_squares(lambda p: f(p, t1) - t2, p0)
            if best is None or r.cost < best.cost: best = r
        except Exception: pass
    rms = np.sqrt(np.mean(best.fun ** 2))
    print(f'{name:70s} params={np.round(best.x,4)} rms={rms:.3e} max|res|={np.abs(best.fun).max():.3e}')
