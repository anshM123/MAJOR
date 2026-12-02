"""agentTPA library: (P1)/(Pk)/(O1) quantities for quadruples (phi0, phi1, chi0, chi1), torch or numpy.

Conventions = agentO1 (o1lib).  m sites, local dim d, subsets E as bitmasks.
  G = (x)_j ((1+t) 1 - t F_j),  Ahat = G - 1,  Z = <phi0 chi1|G|phi1 chi0>,
  e_kl = <phi_k chi_l|Ahat|phi_k chi_l>,  piU_E = <phi0 phi1|Pi_E|phi0 phi1>,  piV_E = <chi0 chi1|Pi_E|chi0 chi1>,
  beta = max(2t-1,0),  B' = sum_E beta^|E| sqrt(piU_E piV_E),  B_t = sum_E w_E sqrt(piU_E piV_E).
  (P1) |Z| <= B' + sqrt(e00 e11)      (Pk) |Z| <= B' + sqrt(e00 e11)/t      (O1) t|Z| <= t B_t + sqrt(e00 e11)
We reuse o1lib.quantities (cross-checked there against brute force) and add a few derived quantities.
"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'agentO1'))
import numpy as np
import o1lib as L
try:
    import torch
except Exception:
    torch = None


def isT(x):
    return torch is not None and isinstance(x, torch.Tensor)


def q_all(p0, p1, c0, c1, m, d, t):
    q = L.quantities(p0, p1, c0, c1, m, d, t)
    T = isT(q['B'])
    pc = q['pc']
    beta = max(2 * t - 1, 0.0)
    wb = np.array([beta ** k for k in pc])
    wb = torch.tensor(wb) if T else wb
    sp = L.sqrtp(q['piU'], q['piV'])
    q['Bp'] = (wb * sp).sum()
    q['ee'] = L.sqrtp(q['e00'], q['e11'])
    q['P1'] = q['absZ'] - q['Bp'] - q['ee']
    q['Pk'] = q['absZ'] - q['Bp'] - q['ee'] / t
    q['O1'] = q['gap']
    return q


def prod(vs):
    v = np.array([1.0 + 0j])
    for x in vs:
        v = np.kron(v, x)
    return v


def unit(v):
    return v / np.linalg.norm(v)


def Kop_site(a, c, t):
    """per-site operator K_j with <phi0 chi1|G|phi1 chi0> = <chi1|(x)K_j|phi1> when phi0 = (x)a_j, chi0 = (x)c_j:
       K = (1+t)|c><a| - t <a|c> 1."""
    d = len(a)
    return (1 + t) * np.outer(c, a.conj()) - t * np.vdot(a, c) * np.eye(d)


def apply_sites(ops, v, m, d):
    w = v.reshape((d,) * m)
    for j, O in enumerate(ops):
        w = np.moveaxis(np.tensordot(O, w, axes=([1], [j])), 0, j)
    return w.reshape(-1)
