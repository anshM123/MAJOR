"""Audit of agentO1B Theorem M, Cor M.1, Cor M.2 (independent code)."""
import numpy as np, itertools, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from a4lib import *
rng = np.random.default_rng(31415)

def orth_pair(x, d):
    """random orthonormal pair (a, b) in C^d from parameters"""
    a = params_to_vec(x[:2*d], d); b0 = params_to_vec(x[2*d:4*d], d)
    b = b0 - np.vdot(a, b0)*a; return a, nrm(b)

def build(x, K, d, mode, mR):
    """phi0 = z0 x phi0', phi1 = z1 x phi1'; mode: 'eq' (phi0'=phi1' entangled on mR sites), 'one' (one-site a,b), 'none'"""
    i = 0; z0 = []; z1 = []
    for j in range(K):
        a, b = orth_pair(x[i:i+4*d], d); i += 4*d; z0.append(a); z1.append(b)
    if mode == 'eq':
        n = d**mR; ph = params_to_vec(x[i:i+2*n], n); i += 2*n; p0 = ph; p1 = ph
    elif mode == 'one':
        p0 = params_to_vec(x[i:i+2*d], d); i += 2*d; p1 = params_to_vec(x[i:i+2*d], d); i += 2*d
    else:
        p0 = p1 = np.array([1.0+0j])
    return np.kron(prod_state(z0), p0), np.kron(prod_state(z1), p1), i

def npar(K, d, mode, mR):
    return 4*d*K + (2*d**mR if mode == 'eq' else 4*d if mode == 'one' else 0)

def Mgap(x, K, d, mode, mR, t, key, swapUV=False):
    m = K + (mR if mode == 'eq' else 1 if mode == 'one' else 0)
    p0, p1, i = build(x, K, d, mode, mR); n = d**m
    c0, c1 = vecs_from(x[i:], [n, n])
    if swapUV:   # U <-> V: chi's carry the structure
        return gaps(c0, c1, p0, p1, t, m, d)[key]
    return gaps(p0, p1, c0, c1, t, m, d)[key]

print("== sanity: GHZ-type item 3 at m=1 is the one-site anchored-type frame; check a known tight point ==")
e0 = np.array([1,0.])+0j; e1 = np.array([0,1.])+0j
g = gaps(np.kron(e0,e0), np.kron(e1,e1), np.kron(e0,e0), np.kron(e1,e1), 2/3, 2, 2); print("anchored GHZ m=2 t=2/3: P1 gap %.2e" % g['P1'])

cases = [  # (K, d, mode, mR, t-list, key)
    (1, 2, 'eq', 1, [0.1, 0.3, 0.5, 2/3, 1/np.sqrt(2)], 'Pk'),
    (1, 2, 'eq', 2, [0.3, 2/3, 1/np.sqrt(2)], 'Pk'),
    (2, 2, 'eq', 1, [0.3, 2/3, 1/np.sqrt(2)], 'Pk'),
    (1, 3, 'eq', 1, [0.3, 2/3, 1/np.sqrt(2)], 'Pk'),
    (1, 2, 'one', 1, [0.5, 2/3, 0.9, 1.0], 'P1'),
    (2, 2, 'one', 1, [0.5, 2/3, 1.0], 'P1'),
    (1, 3, 'one', 1, [0.5, 1.0], 'P1'),
    (1, 2, 'one', 1, [0.05, 0.2, 0.4, 1.0], 'Pk'),
    (2, 2, 'none', 0, [0.5, 2/3, 0.9, 1.0], 'P1'),
    (3, 2, 'none', 0, [0.5, 2/3, 1.0], 'P1'),
    (2, 3, 'none', 0, [0.5, 1.0], 'P1'),
    (2, 2, 'none', 0, [0.1, 0.3], 'Pk'),
]
print("\n== [M1] Corollary M.1 items 1-3 (chi's arbitrary), adversarial ==")
for (K, d, mode, mR, tl, key) in cases:
    m = K + (mR if mode == 'eq' else 1 if mode == 'one' else 0); n = d**m
    for t in tl:
        for sw in [False, True]:
            b, _ = adv(lambda x: Mgap(x, K, d, mode, mR, t, key, sw), npar(K, d, mode, mR) + 4*n, starts=4)
            print("K=%d d=%d mode=%-4s mR=%d m=%d t=%.3f %s %s max gap %.2e" % (K, d, mode, mR, m, t, key, 'V-side' if sw else 'U-side', b))

print("\n== probe beyond the stated ranges (informational, not claims) ==")
for (K, d, mode, mR, tl, key) in [(2, 2, 'none', 0, [0.1, 0.3, 0.45], 'P1'), (1, 2, 'one', 1, [0.3, 0.45], 'P1'),
                                  (1, 2, 'eq', 1, [0.8, 0.9, 1.0], 'Pk'), (1, 2, 'eq', 2, [0.8, 1.0], 'O1')]:
    m = K + (mR if mode == 'eq' else 1 if mode == 'one' else 0); n = d**m
    for t in tl:
        b, _ = adv(lambda x: Mgap(x, K, d, mode, mR, t, key), npar(K, d, mode, mR) + 4*n, starts=4)
        print("K=%d d=%d mode=%-4s mR=%d t=%.3f %s max gap %.2e" % (K, d, mode, mR, t, key, b))

print("\n== [MB1] Step 3 sector lower bound and Step 2 energy bounds, random chi's ==")
mx = dict(MB1=-9, ME0=-9, ME1=-9, MZ=0)
for trial in range(60):
    K, mR, d = [(1,1,2),(2,1,2),(1,2,2),(1,1,3)][trial % 4]; t = [0.3, 0.5, 2/3, 0.9][trial % 4]
    m = K + mR; n = d**m; nR = d**mR
    z0 = []; z1 = []
    for j in range(K):
        a, b = orth_pair(rng.normal(size=4*d), d); z0.append(a); z1.append(b)
    pp0, pp1 = randvec(nR), randvec(nR)
    p0 = np.kron(prod_state(z0), pp0); p1 = np.kron(prod_state(z1), pp1)
    c0, c1 = randvec(n), randvec(n)
    if trial % 3 == 0: c0 = nrm(p0 + 0.1*randvec(n)); c1 = nrm(p1 + 0.1*randvec(n))
    q = quad(p0, p1, c0, c1, t, m, d); bb = beta(t)
    # sector pieces
    Z0 = prod_state(z0); Z1 = prod_state(z1)
    def chi_x(chi, x):
        bra = prod_state([z1[j] if x[j] else z0[j] for j in range(K)])
        return (bra.conj() @ chi.reshape(d**K, nR))
    xs = list(itertools.product([0,1], repeat=K))
    om = lambda x: ((1+bb)/2)**(K-sum(x))*((1-bb)/2)**sum(x)
    W = sum(om(x)*np.kron(chi_x(c0, x), chi_x(c1, tuple(1-v for v in x))) for x in xs)
    piR = law(pp0, pp1, mR, d); Wt = W.reshape((d,)*(2*mR))
    BR = sum((bb**len(E) if E else 1.0)*np.sqrt(max(piR[E],0))*np.linalg.norm(PiE(Wt, E, mR)) for E in piR)
    mx['MB1'] = max(mx['MB1'], BR - q['Bp'])
    xi0 = chi_x(c0, (0,)*K); xi1 = chi_x(c1, (1,)*K)
    ZR = ip(pair(pp0, xi1, mR, d), Gop(pair(pp1, xi0, mR, d), t, mR))
    mx['MZ'] = max(mx['MZ'], abs(q['Z'] - (-t)**K*ZR))
    A = sum((1+t)**sum(x)*energy(pp0, chi_x(c0, x), t, mR, d) + ((1+t)**sum(x)-1)*np.linalg.norm(chi_x(c0, x))**2 for x in xs)
    C = sum((1+t)**sum(x)*energy(pp1, chi_x(c1, tuple(1-v for v in x)), t, mR, d) + ((1+t)**sum(x)-1)*np.linalg.norm(chi_x(c1, tuple(1-v for v in x)))**2 for x in xs)
    mx['ME0'] = max(mx['ME0'], A - q['e00']); mx['ME1'] = max(mx['ME1'], C - q['e11'])
print({k: '%.1e' % v for k, v in mx.items()}, "(MB1/ME*: max of lower-bound minus true value, must be <= 0)")

print("\n== [M2] Cor M.2: (item-1 quadruple, Pk) x (one-site quadruple, P1) -> (Pk) ==")
for t in [0.3, 2/3, 1/np.sqrt(2)]:
    def f(x):
        p0, p1, i = build(x, 1, 2, 'eq', 1)
        c0, c1 = vecs_from(x[i:i+16], [4, 4]); o = vecs_from(x[i+16:], [2]*4)
        return gaps(np.kron(p0, o[0]), np.kron(p1, o[1]), np.kron(c0, o[2]), np.kron(c1, o[3]), t, 3, 2)['Pk']
    b, _ = adv(f, npar(1, 2, 'eq', 1) + 16 + 16, starts=6)
    print("t=%.3f max (Pk) gap %.2e" % (t, b))
