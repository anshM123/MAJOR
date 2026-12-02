"""Real-qubit (d = 2) Fierz / Plucker machinery for (O1).

Per-site 4-tensor of g = 1 + t(1-F) in the slot order (a,b,c,f) = (phi0, phi1, chi0, chi1):
   T(a,b,c,f) = <a f| g |b c> = (1+t)(a.b)(f.c) - t (a.c)(f.b)
For REAL a,b,c,f in R^2 (Plucker/Lagrange):
   T = (a.b)(c.f)  - t W(a,b)W(c,f)  + t W(a,c)W(b,f)        (W(x,y) = x^T W y, W = [[0,-1],[1,0]])
       [UV-I bond]   [UV-W bond]       [comp-W bond]
So for real qubit quadruples  Z = sum_{C,E disjoint} t^|C| (-t)^|E| Net(C,E),
Net(C,E) = 4-cycle contraction with comp-W bonds on C, UV-W bonds on E, UV-I bonds elsewhere.
Y_C := sum_{E subset C^c} (-t)^|E| Net(C,E),   Z = sum_C t^|C| Y_C.
Works with torch (autograd) or numpy, real or complex arrays (for complex input the identity is
the bilinear one, i.e. it computes the bilinear 4-form, which equals Z only for real states).
"""
import numpy as np, torch
I2 = np.eye(2); Wm = np.array([[0., -1.], [1., 0.]])


def bond_tensors(t):
    UVI = np.einsum('ab,cf->abcf', I2, I2)
    UVW = np.einsum('ab,cf->abcf', Wm, Wm)
    CW = np.einsum('ac,bf->abcf', Wm, Wm)
    G = (1 + t) * np.einsum('ab,fc->abcf', I2, I2) - t * np.einsum('ac,fb->abcf', I2, I2)
    return UVI, UVW, CW, G


def contract(vs, tens, m):
    """sum over indices of phi0[a] phi1[b] chi0[c] chi1[f] prod_s tens[s][a_s,b_s,c_s,f_s] (bilinear, no conj)."""
    p0, p1, c0, c1 = vs
    T = torch.is_tensor(p0)
    # build X = phi0 (x) phi1 (x) chi0 (x) chi1 indices (a1..am, b1..bm, c1..cm, f1..fm), contract site by site
    lib = torch if T else np
    X = lib.einsum('...,...->...', p0.reshape(-1)[:, None] * p1.reshape(-1)[None, :], lib.ones(1, dtype=p0.dtype) if T else np.ones(1)) if False else None
    # simple approach: iterative contraction
    A = p0.reshape((2,) * m); B = p1.reshape((2,) * m); C = c0.reshape((2,) * m); F = c1.reshape((2,) * m)
    letters = 'abcdefghijklmnopqrstuvwxyz'
    la = letters[:m]; lb = letters[m:2 * m]; lc = letters[2 * m:3 * m]
    lf = ''.join(chr(ord('A') + i) for i in range(m))
    ops = [A, B, C, F]; subs = [la, lb, lc, lf]
    for s in range(m):
        Ts = tens[s]
        Ts = torch.tensor(Ts, dtype=p0.dtype) if T else Ts
        ops.append(Ts); subs.append(la[s] + lb[s] + lc[s] + lf[s])
    expr = ','.join(subs) + '->'
    return (torch.einsum if T else np.einsum)(expr, *ops)


def Y_all(vs, m, t):
    UVI, UVW, CW, G = bond_tensors(t)
    out = []
    for Cm in range(1 << m):
        tens = [CW if (Cm >> s) & 1 else (UVI - t * UVW) for s in range(m)]
        out.append(contract(vs, tens, m))
    return out


def Z_bilinear(vs, m, t):
    UVI, UVW, CW, G = bond_tensors(t)
    return contract(vs, [G] * m, m)
