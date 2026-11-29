"""Verify a candidate anchor: long symmetric solve of t3 (strong), Farkas certificate of infeasibility
checked in the FULL space with plain numpy, and the ordinary (no cap) problem.
Farkas (from Xiong Thm 2.3): if Z2, Z3 >= 0, P_perp (Z2 + Z3^tau) P_perp >= 0 and 2 Tr(W Z2) + Tr(H Z3) < 0,
then no B with B >= 0, 2W - B >= 0, (W - B)^tau >= 0, B (a (x) H) = 0 exists, i.e. NO strong completion at a.
(For feasible B: 0 <= <Z1,B> + <Z2,2W-B> + <Z3,H-B^tau> with Z1 = P(Z2+Z3^tau)P gives 0 <= 2Tr WZ2 + Tr HZ3.)
Ordinary version: Z2 = 0.
"""
import numpy as np, sys, time
from ycore import *; from anchors import *; from symsdp import *; from advsym import AdvFO

def full_from_blocks(rep, blocks):
    return rep.twirl(rep.expand1(blocks))

def farkas_from_state(af, Y, beta):
    out, Bl = af.blocks(Y)
    dims = [af.r1.dims]*(len(out)-1) + [af.r2.dims]
    eig = [[np.linalg.eigh(M) for M in grp] for grp in out]
    lmin = min(w[0] for grp in eig for w, V in grp)
    Z = sum(dd*np.exp(-beta*(w - lmin)).sum() for grp, ds in zip(eig, dims) for (w, V), dd in zip(grp, ds))
    Gs = [[(V*(np.exp(-beta*(w - lmin))/Z)) @ V.T for w, V in grp] for grp in eig]
    if af.mode == 'strong':
        Z2 = full_from_blocks(af.r1, Gs[1])
    else:
        Z2 = None
    Z3 = full_from_blocks(af.r2, Gs[-1])
    return Z2, Z3

def check_farkas(S, a, Z2, Z3):
    N = S.N; n = N*N
    a = a/np.linalg.norm(a)
    Pp = np.eye(n) - np.kron(np.outer(a, a.conj()), np.eye(N))
    Z3 = (Z3 + Z3.conj().T)/2
    if Z2 is None: Z2 = np.zeros((n, n))
    Z2 = (Z2 + Z2.conj().T)/2
    # make PSD exactly by clipping (tiny), then fix the stationarity sign with a shift s I on Z2 (or Z3)
    def clip(M):
        w, V = np.linalg.eigh(M); return (V*np.clip(w, 0, None)) @ V.conj().T
    Z2 = clip(Z2); Z3 = clip(Z3)
    Mst = Pp @ (Z2 + pt(Z3, N)) @ Pp
    lm = np.linalg.eigvalsh(Mst + 10*np.kron(np.outer(a, a.conj()), np.eye(N)))[0]
    s = max(0.0, -lm)*1.0001 + 1e-12
    if np.abs(Z2).max() > 0:
        Z2 = Z2 + s*np.eye(n)
    else:
        Z3 = Z3 + s*np.eye(n)
    Mst = Pp @ (Z2 + pt(Z3, N)) @ Pp
    lm2 = np.linalg.eigvalsh(Mst + 10*np.kron(np.outer(a, a.conj()), np.eye(N)))[0]
    val = 2*np.trace(S.W @ Z2).real + np.trace(S.H @ Z3).real
    tr = np.trace(Z2).real + np.trace(Z3).real
    return dict(shift=s, stat_min=lm2, value=val, value_normalised=val/tr,
                Z2min=np.linalg.eigvalsh(Z2)[0], Z3min=np.linalg.eigvalsh(Z3)[0])

if __name__ == '__main__':
    k = int(sys.argv[1]); S = Setup(k)
    a = np.load(sys.argv[2]) if sys.argv[2].endswith('.npy') else None
    a = np.real(a); a = a/np.linalg.norm(a)
    for mode in ['strong', 'ordinary']:
        perms, charges = stabiliser(a.astype(complex), k)
        af = AdvFO(S, a, perms, charges, mode=mode)
        print(mode, af.info(), flush=True)
        Y = af.B0
        for beta, it in [(100, 300), (300, 300), (1000, 300), (3000, 300), (10000, 300)]:
            t0 = time.time()
            t3, Yb, Y = af.inner(Y, beta, it)
            print(' %s beta=%g t3>=%.6f margins=%s (%.0fs)' % (mode, beta, t3, np.round(af.margins(Yb), 6), time.time()-t0), flush=True)
            Z2, Z3 = farkas_from_state(af, Y, beta)
            r = check_farkas(S, a, Z2, Z3)
            print('   Farkas: value=%.6g (normalised %.6g), stat_min=%.2e shift=%.2e Z2min=%.1e Z3min=%.1e' % (
                r['value'], r['value_normalised'], r['stat_min'], r['shift'], r['Z2min'], r['Z3min']), flush=True)
            if t3 > 1e-4: break
