import numpy as np, time, json, sys
from scipy.optimize import minimize
from core import *

def obj(x, k, delta, lam):
    F, A = unpack(x, k)
    C = F @ A.conj().T
    n2 = np.vdot(C, C).real
    q, G = q_and_grad(C, k)
    r = q / n2
    Gr = (G - r * C) / n2
    gF = Gr @ A
    gA = Gr.conj().T @ F
    pen = 0.0
    for X, gX in ((F, gF), (A, gA)):
        for nu, g in nu3_and_grads(X, k):
            v = delta - nu
            if v > 0:
                pen += lam * v * v
                gX -= 2 * lam * v * g
    z = np.concatenate([gF.ravel(), gA.ravel()])
    return r + pen, np.concatenate([2 * z.real, 2 * z.imag])

def regauge(x, k):
    F, A = unpack(x, k)
    Qf, R = np.linalg.qr(F); A = A @ R.conj().T
    Qa, R2 = np.linalg.qr(A); Qf = Qf @ R2.conj().T
    return pack(Qf, Qa)

def run(k, delta, seed):
    rng = np.random.default_rng(seed)
    F, A = rand_FA(k, rng)
    x = pack(F, A)
    for lam in (1e1, 1e2, 1e3, 1e4, 1e5):
        x = regauge(x, k)
        res = minimize(obj, x, args=(k, delta, lam), jac=True, method='L-BFGS-B',
                       options=dict(maxiter=3000, gtol=1e-10, ftol=1e-15))
        x = res.x
    F, A = unpack(x, k)
    D, r0, ri, eigs = D_val(F, A, k, return_all=True)
    nu3 = min(min(wr[0], wc[0]) for wr, wc in eigs)
    return dict(k=k, delta=delta, seed=seed, r=r0, min_ri=min(ri), D=D, nu3min=nu3,
                r_i=list(ri)), F, A

if __name__ == '__main__':
    ks = [int(a) for a in sys.argv[1].split(',')]
    nstart = int(sys.argv[2])
    results = []
    best = None
    for k in ks:
        for delta in (0.02, 0.05, 0.1):
            for s in range(nstart):
                t = time.time()
                d, F, A = run(k, delta, 1000 * k + 100 * int(delta * 100) + s)
                d['time'] = time.time() - t
                print(json.dumps(d), flush=True)
                results.append(d)
                np.savez(f't2out/test2_min_k{k}_d{delta}_s{s}.npz', F=F, A=A, **{kk: vv for kk, vv in d.items() if kk != 'r_i'})
    json.dump(results, open(f'test2_results_k{"_".join(map(str,ks))}.json', 'w'), indent=1)
