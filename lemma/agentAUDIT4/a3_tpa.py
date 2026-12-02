"""Audit of agentTPA: Lemma 2 (vector form), Lemma 1/A' certificates, Theorem 1, Cor 1.1, Cor 1.2, Lemma 3,
Theorem 2, Cor 2.1, and the t ~ 1 counterexample."""
import numpy as np, itertools, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from a4lib import *
from scipy.linalg import expm
rng = np.random.default_rng(99)
def wedge(x, y): return np.sqrt(max(0, np.vdot(x,x).real*np.vdot(y,y).real - abs(np.vdot(x,y))**2))

def contract1(T, bra, m, d):
    """(<bra| x 1) T : contract copy-1 axes with conj(bra) -> vector on copy 2"""
    return np.tensordot(bra.conj().reshape((d,)*m), T, axes=(list(range(m)), list(range(m)))).ravel()

def vecform(phi0, phi1, chi0, t, m, d):
    n = d**m
    v = contract1(Gop(pair(phi1, chi0, m, d), t, m), phi0, m, d)
    N = {}; H = np.zeros((n, n), complex)
    basis = np.eye(n)
    for E in subsets(m):
        NE = np.zeros((n, n), complex)
        for i in range(n):
            NE[:, i] = contract1(PiE(pair(chi0, basis[i], m, d), E, m), chi0, m, d)
        N[E] = NE
    for i in range(n):
        T = pair(phi1, basis[i], m, d)
        H[:, i] = contract1(Gop(T, t, m) - T, phi1, m, d)
    return v, N, H

print("== [VF] Lemma 2 vector-form identities ==")
mx = 0
for trial in range(12):
    m, d = [(1,2),(2,2),(2,3),(3,2)][trial % 4]; t = [0.3, 2/3, 1.0][trial % 3]; n = d**m
    p0, p1, c0, c1 = [randvec(n) for _ in range(4)]
    v, N, H = vecform(p0, p1, c0, t, m, d); q = quad(p0, p1, c0, c1, t, m, d)
    mx = max(mx, abs(np.vdot(c1, v) - q['Z']), abs(np.vdot(c1, H@c1) - q['e11']),
             max(abs(np.vdot(c1, N[E]@c1) - q['piV'][E]) for E in N), np.abs(sum(N.values()) - np.eye(n)).max(),
             -min(np.linalg.eigvalsh(N[E]).min() for E in N), -np.linalg.eigvalsh(H).min())
print("max residual (Z=<chi1|v>, e11, piV_E, sum N_E = 1, N_E>=0, H>=0): %.1e" % mx)

def psd_sqrt(A):
    w, V = np.linalg.eigh((A+A.conj().T)/2); w = np.clip(w, 0, None); return V@np.diag(np.sqrt(w))@V.conj().T

print("\n== [L1] Lemma 1 one-site certificate (explicit, incl. t < 1/2) ==")
worst = dict(res=0, perp=0, yb=0, w=0)
for trial in range(3000):
    d = 2 + trial % 3; t = [0.05, 0.3, 0.5, 0.6, 2/3, 1/np.sqrt(2), 0.9, 1.0][trial % 8]
    a, b, c = randvec(d), randvec(d), randvec(d)
    if trial % 10 == 0: b = nrm(c + 1e-4*randvec(d))
    r = np.vdot(b, c); ab = np.vdot(a, b); ac = np.vdot(a, c)
    v = (1+t)*ab*c - t*ac*b
    if abs(abs(r) - 1) < 1e-12: continue
    xh = (ab*r - ac)/(1-abs(r)**2); yh = (ab - ac*r.conjugate())/(1-abs(r)**2)
    v1 = xh*(b - r.conjugate()*c); v2 = yh*(c - r*b)
    x = ab*c + t*v1; y = t*v2
    worst['res'] = max(worst['res'], np.abs(v - x - y).max())
    worst['perp'] = max(worst['perp'], abs(np.vdot(b, y)), abs(np.vdot(c, v1)))
    worst['yb'] = max(worst['yb'], np.linalg.norm(y) - t*wedge(a, c), np.linalg.norm(v1) - wedge(a, b))
    u = abs(ab); u0 = (1+u**2)/2; u1 = wedge(a, b)**2/2; bb = beta(t)
    if t >= 0.5:
        w0 = (ab*c + v1/np.sqrt(2))/np.sqrt(u0); w1 = v1/np.sqrt(2*u1) if u1 > 1e-15 else 0*v1
        Nn = (np.eye(d) + np.outer(c, c.conj()))/2; N1 = (np.eye(d) - np.outer(c, c.conj()))/2
        rec = np.sqrt(u0)*psd_sqrt(Nn)@w0 + bb*np.sqrt(u1)*psd_sqrt(N1)@w1
        worst['w'] = max(worst['w'], np.linalg.norm(w0)-1, np.linalg.norm(w1)-1)
    else:
        w0 = (ab*c + np.sqrt(2)*t*v1)/np.sqrt(u0)
        rec = np.sqrt(u0)*psd_sqrt((np.eye(d) + np.outer(c, c.conj()))/2)@w0
        worst['w'] = max(worst['w'], np.linalg.norm(w0)-1)
    worst['res'] = max(worst['res'], np.abs(rec - x).max())
print({k: '%.1e' % v for k, v in worst.items()})

print("\n== [L3] Lemma 3 energy-Ptolemy: t (sum_y ||f_y ^ g_y||)^2 <= e(f,g), any ONB of H_R; adversarial ==")
def L3gap(x, m, d, t):
    n = d**m; nR = d**(m-1)
    f, g = vecs_from(x[:4*n], [n, n])
    Hm = x[4*n:4*n+nR*nR].reshape(nR, nR); Hm = Hm + Hm.T + 1j*(x[4*n+nR*nR:].reshape(nR, nR) - x[4*n+nR*nR:].reshape(nR, nR).T)
    W = expm(1j*Hm)
    F = f.reshape(d, nR) @ W; Gg = g.reshape(d, nR) @ W   # columns: f_y for rotated basis
    s = sum(wedge(F[:, y], Gg[:, y]) for y in range(nR))
    return t*s**2 - energy(f, g, t, m, d)
for (m, d) in [(2,2), (2,3), (3,2)]:
    nR = d**(m-1)
    for t in [0.3, 2/3, 1.0]:
        b, _ = adv(lambda x: L3gap(x, m, d, t), 4*d**m + 2*nR*nR, starts=8)
        print("m=%d d=%d t=%.3f max gap %.2e" % (m, d, t, b))

print("\n== [T2] Theorem 2: phi0 = a x z, chi0 = c x z (z product), phi1, chi1 arbitrary: (P1) ==")
def T2gap(x, m, d, t, inter=False):
    vs = vecs_from(x, [d, d] + [d]*(m-1) + [d**m]*2)
    a, c = vs[0], vs[1]; z = prod_state(vs[2:m+1]); p1, c1 = vs[m+1], vs[m+2]
    return gaps(np.kron(a, z), p1, np.kron(c, z), c1, t, m, d)['P1']
for (m, d) in [(2,2), (3,2), (2,3)]:
    for t in [0.05, 0.3, 0.5, 2/3, 0.9, 1.0]:
        b, _ = adv(lambda x: T2gap(x, m, d, t), 2*d*(m+1) + 4*d**m, starts=5)
        print("m=%d d=%d t=%.3f max (P1) gap %.2e" % (m, d, t, b))
# intermediate expansion check: Z = sum_y (-t)^{|y|} Z1(f_y,g_y) in z-adapted basis
mx = 0
for trial in range(20):
    m, d, t = 3, 2, 2/3
    a, c = randvec(d), randvec(d); zs = [randvec(d) for _ in range(m-1)]; z = prod_state(zs)
    p1, c1 = randvec(d**m), randvec(d**m)
    # z-adapted basis on each R site
    Bs = [np.linalg.qr(np.column_stack([zz, randvec(d)]))[0] for zz in zs]
    Bs = [Bq*(np.vdot(Bq[:, 0], zz)/abs(np.vdot(Bq[:, 0], zz))) for Bq, zz in zip(Bs, zs)]  # first column = z_j exactly
    Wb = Bs[0]
    for Bq in Bs[1:]: Wb = np.kron(Wb, Bq)
    F = p1.reshape(d, -1) @ Wb.conj(); Gg = c1.reshape(d, -1) @ Wb.conj()
    tot = 0; bound = 0
    for yi, y in enumerate(itertools.product(range(d), repeat=m-1)):
        k = sum(1 for yy in y if yy); fy, gy = F[:, yi], Gg[:, yi]
        Z1 = (1+t)*np.vdot(a, fy)*np.vdot(gy, c) - t*np.vdot(a, c)*np.vdot(gy, fy)
        tot += (-t)**k*Z1
    mx = max(mx, abs(tot - quad(np.kron(a, z), p1, np.kron(c, z), c1, t, m, d)['Z']))
print("[S1] expansion residual %.1e" % mx)

print("\n== [C11] Cor 1.1: phi0, phi1, chi0 products, chi1 arbitrary: (P1) ==")
for (m, d) in [(2,2), (3,2), (2,3)]:
    for t in [0.3, 0.5, 2/3, 1.0]:
        def f(x):
            vs = vecs_from(x, [d]*(3*m) + [d**m])
            return gaps(prod_state(vs[:m]), prod_state(vs[m:2*m]), prod_state(vs[2*m:3*m]), vs[3*m], t, m, d)['P1']
        b, _ = adv(f, 6*d*m + 2*d**m, starts=5)
        print("m=%d d=%d t=%.3f max gap %.2e" % (m, d, t, b))

print("\n== [C12] Cor 1.2: phi0 = phi x a, phi1 = phi x b, chi0 = chi x c (block A entangled), chi1 arbitrary: (O1) ==")
for (mA, d) in [(1,2), (2,2), (1,3)]:
    m = mA + 1
    for t in [0.5, 2/3, 1/np.sqrt(2)]:
        def f(x, key='O1'):
            vs = vecs_from(x, [d**mA]*2 + [d]*3 + [d**m])
            ph, ch, a, b, c, c1 = vs
            return gaps(np.kron(ph, a), np.kron(ph, b), np.kron(ch, c), c1, t, m, d)[key]
        b1, _ = adv(f, 4*d**mA + 6*d + 2*d**m, starts=5)
        b2, _ = adv(lambda x: f(x, 'Pk'), 4*d**mA + 6*d + 2*d**m, starts=5)
        print("mA=%d d=%d t=%.3f max (O1) gap %.2e ; (Pk) gap %.2e" % (mA, d, t, b1, b2))

print("\n== [TH1] Theorem 1(a): tau1 anchored-entangled x tau2 one-site, chi1 entangled across: (P1) ==")
for t in [0.3, 2/3, 1.0]:
    def f(x):
        vs = vecs_from(x, [2, 2, 4, 2, 2, 2, 8]); z = prod_state(vs[:2])
        p0 = np.kron(z, vs[3]); p1 = np.kron(vs[2], vs[4]); c0 = np.kron(z, vs[5])
        return gaps(p0, p1, c0, vs[6], t, 3, 2)['P1']
    b, _ = adv(f, 2*(2+2+4+2+2+2+8), starts=6)
    print("t=%.3f max gap %.2e" % (t, b))

print("\n== [C21] Cor 2.1: phi0, chi0 products; phi1 product across blocks with <=1 non-anchored site each; chi1 free ==")
def C21(x, t, mirror=False, m=3, key='P1'):
    d = 2
    vs = vecs_from(x, [2]*m + [2]*m + [4] + [2]*(m-2) + [2**m])
    a = vs[:m]; c = list(vs[m:2*m])
    c[1] = a[1]  # site 1 anchored
    if m == 4: c[3] = a[3]  # site 3 anchored
    p1 = np.kron(vs[2*m], prod_state(vs[2*m+1:2*m+1+(m-2)])) if m == 3 else np.kron(vs[2*m], np.kron(vs[2*m+1], vs[2*m+2]) if False else None)
    return None
def C21b(x, t, m, mirror, key='P1'):
    # m=3: blocks {0,1},{2}, sites 0,2 non-anchored, site 1 anchored.  m=4: blocks {0,1},{2,3}, sites 1,3 anchored.
    if m == 3:
        vs = vecs_from(x, [2]*3 + [2]*3 + [4, 2] + [8])
        a = vs[0:3]; c = [vs[3], vs[1], vs[5]]
        p1 = np.kron(vs[6], vs[7]); free = vs[8]
    else:
        vs = vecs_from(x, [2]*4 + [2]*4 + [4, 4] + [16])
        a = vs[0:4]; c = [vs[4], vs[1], vs[6], vs[3]]
        p1 = np.kron(vs[8], vs[9]); free = vs[10]
    p0 = prod_state(a); c0 = prod_state(c)
    if not mirror: return gaps(p0, p1, c0, free, t, m, 2)[key]
    return gaps(p0, free, c0, p1, t, m, 2)[key]
for m in [3, 4]:
    npar = 2*(2*3+2*3+4+2+8) if m == 3 else 2*(8+8+8+16)
    for t in [0.3, 2/3, 1.0]:
        for mirror in [False, True]:
            b, _ = adv(lambda x: C21b(x, t, m, mirror), npar, starts=4 if m == 3 else 2)
            print("m=%d t=%.3f mirror=%s max (P1) gap %.2e" % (m, t, mirror, b))

print("\n== [REF] the TPA counterexample near t = 1 (recomputed from the printed vectors) ==")
c = np.array([np.cos(1.18), np.sin(1.18)])+0j
p0 = np.array([1,0,0,0.])+0j; c0 = np.kron(c, c); p1 = nrm(np.array([1,-.36,-.36,.33]))+0j; c1 = nrm(np.array([-.13,.05,.05,1]))+0j
for t in [1.0, 0.995, 0.99, 0.985, 0.98, 0.9, 1/np.sqrt(2), 2/3]:
    g = gaps(p0, p1, c0, c1, t, 2, 2)
    print("t=%.4f: P1 %+.6f  Pk %+.6f  O1 %+.6f   |Z|=%.4f B'=%.4f sqrt(e00e11)=%.4f" % (t, g['P1'], g['Pk'], g['O1'], abs(g['Z']), g['Bp'], np.sqrt(g['e00']*g['e11'])))
# padding with |0> on extra sites and embedding into d = 3
e = np.array([1,0.])+0j
g = gaps(np.kron(p0,e), np.kron(p1,e), np.kron(c0,e), np.kron(c1,e), 1.0, 3, 2); print("padded m=3: P1 gap %+.6f" % g['P1'])
emb = lambda v: np.kron(np.eye(3)[:, :2], np.eye(3)[:, :2]) @ v
g = gaps(emb(p0), emb(p1), emb(c0), emb(c1), 1.0, 2, 3); print("embedded d=3: P1 gap %+.6f" % g['P1'])
# products check
print("phi0, chi0 products: Schmidt ranks", [np.linalg.matrix_rank(v.reshape(2,2), tol=1e-12) for v in [p0, c0, p1, c1]])
try:
    X = np.load(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'agentTPA', 'cx_P1_tpa_m2_d2_t1.000.npy'), allow_pickle=False)
    print("agentTPA optimised point file shape", X.shape)
except Exception as ex:
    print("npy not loaded:", ex)
