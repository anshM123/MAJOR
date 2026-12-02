"""Batch test of (P3*) and of its plane-restricted variant (P3*_plane: n in a coordinate plane) on mixed state families.
Families: generic rank r; near-pure (leak scale s); near-Prop2 (B-support close to random 2-dim F, leak s); W-embedded + leak."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tri import *
from t_p3plane import supP3_plane
rng = np.random.default_rng(int(sys.argv[2])); N = int(sys.argv[1])
def sample():
    fam = rng.integers(0, 4); r = int(rng.integers(3, 6)); s = 10**rng.uniform(-2.5, -0.3)
    if fam == 0: P = rand_psi(r, rng)
    elif fam == 1: P = rand_psi(r, rng); P[:, :, 1:] *= s
    elif fam == 2:
        P = rand_psi(r, rng); F = np.linalg.qr(rng.standard_normal((3, 3)) + 1j*rng.standard_normal((3, 3)))[0]
        coef = np.einsum('ba,lbc->lac', F.conj(), P); coef[:, 2, :] *= s; P = np.einsum('ab,lbc->lac', F, coef)
    else:
        a, b, c = rng.random(3) + 0.1; psi = np.zeros((2, 2, 2), complex); psi[1, 0, 0] = a; psi[0, 1, 0] = b; psi[0, 0, 1] = c
        U = np.linalg.qr(rng.standard_normal((2, 2)) + 1j*rng.standard_normal((2, 2)))[0]
        F = np.linalg.qr(rng.standard_normal((3, 2)) + 1j*rng.standard_normal((3, 2)))[0]
        A = np.einsum('ml,lbc,ab->mac', U, psi, F); B = (rng.standard_normal((2, 3, r-2)) + 1j*rng.standard_normal((2, 3, r-2)))*s
        P = np.concatenate([A/np.linalg.norm(A), B], 2)
    return fam, r, normP(P)
w = {0: 9, 1: 9, 2: 9, 3: 9}; wp = dict(w); tri = 0; Tm = 0
for t in range(N):
    fam, r, P = sample(); L = lhs(P); T = Tval(P)
    if min(conc(P, p) for p in PL) < 1e-9: continue          # only the open (triangle) case
    tri += 1; s, _ = supP3(P, rng, starts=10); pl = max(supP3_plane(P, a, b, starts=4) for a, b in PL)
    w[fam] = min(w[fam], (s - L)/T); wp[fam] = min(wp[fam], (pl - L)/T)
    if (s - L)/T < 1e-4 or (pl - L)/T < 0: print(f'fam {fam} r {r}: sumC2 {L:.6f} supP3 {s:.6f} plane {pl:.6f} T {T:.6f}', flush=True)
    if pl < L - 1e-9: np.save(f'p3plane_counter_{sys.argv[2]}.npy', P)
print('triangle-case states:', tri); print('min (supP3-sumC2)/T by family', w); print('min (supP3_plane-sumC2)/T by family', wp)
