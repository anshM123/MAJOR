"""Tube search in an ENTANGLED (site 1 | spectators) symmetric product-spectator family, exact for any m.

  C = sum_c u_c v_c^dag  (rank <= 2), c in {0,1},
  u_c = |c>|0^m> + sum_{x=0,1,2} h_cx |x> (x) (psi_cx^{(x)m} - [x<2] |0^m>),
  v_c = |c>|0^m>/sqrt2 + sum_c' conj(A_cc')|c'>|0^m> + sum_x conj(g_cx) |x> (x) (phi_cx^{(x)m} - [x<2] |0^m>),
psi_cx(0) = phi_cx(0) = 1.  (This is the polynomial chart with E, B products of identical spectator
vectors minus vacuum; site 1 is entangled with the spectators unless all psi, phi coincide.)

R/mu - 1 = F/(mu |C|^2) exact (prodalg).  Distance: d^2 = 1 - max |<Z, C>|^2/|C|^2 over cone points
Z = (I - nn^dag)/sqrt2 (x) (a a^dag)^{(x)m}; we maximise over n and a SYMMETRIC a (all spectators equal).
This gives d_up >= d, hence the reported (R/mu-1)/d_up^2 <= true (R/mu-1)/d^2: a reported ratio >= c
certifies the tube inequality at that C.
Minimise (R/mu - 1)/d_up^2 at d_up ~ delta by alternating (inner cone fit / outer descent).
"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.optimize import minimize
from prodalg import Op, form, mu

E3 = np.eye(3)
NPAR = 2 * (4 + 6 * 3 + 6 * 3)  # A (4 complex), (h, psi1, psi2) x6, (g, phi1, phi2) x6 -> real


def unpack(x):
    z = x[0::2] + 1j * x[1::2]
    A = z[:4].reshape(2, 2)
    H = z[4:22].reshape(6, 3)
    G = z[22:40].reshape(6, 3)
    return A, H, G


def vec_terms(c, A_row, HG, left):
    """Terms (coef, site1 vec, spectator vec) of u_c (left) or v_c."""
    out = [((1.0 if left else 1 / np.sqrt(2)), E3[c], E3[0])]
    if not left:
        for c2 in (0, 1):
            out.append((np.conj(A_row[c2]), E3[c2], E3[0]))
    for x in range(3):
        k = 3 * c + x
        coef, a1, a2 = HG[k]
        coef = coef if left else np.conj(coef)
        sp = np.array([1, a1, a2], complex)
        out.append((coef, E3[x], sp))
        if x < 2:
            out.append((-coef, E3[x], E3[0]))
    return out


def build_C(x):
    A, H, G = unpack(x)
    terms = []
    for c in (0, 1):
        U = vec_terms(c, None, H, True)
        V = vec_terms(c, A[c], G, False)
        for (cu, su, xu) in U:
            for (cv, sv, xv) in V:
                terms.append((cu * np.conj(cv), np.outer(su, np.conj(sv)), np.outer(xu, np.conj(xv))))
    return Op(terms)


def RF(C, m):
    n = m + 1
    ls = np.log(mu(n))
    qW = form(C, C, m, True, ls).real          # q/mu
    nn = form(C, C, m, False, 0.0).real        # |C|^2
    return qW / nn - 1.0, nn


def overlap2(y, C, m):
    nv = y[0:3] + 1j * y[3:6]
    a = y[6:9] + 1j * y[9:12]
    nv = nv / np.linalg.norm(nv); a = a / np.linalg.norm(a)
    Pp = (np.eye(3) - np.outer(nv, nv.conj())) / np.sqrt(2)
    Z = Op([(1.0, Pp, np.outer(a, a.conj()))])
    return abs(form(Z, C, m, False, 0.0)) ** 2


def dist2(C, m, nn, y0=None, starts=3, rng=None):
    best = None
    ys = [y0] if y0 is not None else []
    rng = rng or np.random.default_rng(0)
    base = np.zeros(12); base[2] = 1; base[6] = 1
    ys += [base + 0.3 * rng.standard_normal(12) for _ in range(starts)]
    for y in ys:
        r = minimize(lambda yy: -overlap2(yy, C, m) / nn, y, method='BFGS', options={'maxiter': 200})
        if best is None or r.fun < best[0]:
            best = (r.fun, r.x)
    return 1 + best[0], best[1]


def search(m, delta, seed, outer=25, lam=200.0, scale=0.15):
    rng = np.random.default_rng(seed)
    x = scale * rng.standard_normal(NPAR)
    # spectator amplitudes ~ 1/sqrt(m) so that |psi^{(x)m}| stays O(1) at large m
    z = x[0::2] + 1j * x[1::2]
    for blk in (slice(4, 22), slice(22, 40)):
        Z = z[blk].reshape(6, 3); Z[:, 1:] *= 2.0 / np.sqrt(max(m, 1)); z[blk] = Z.ravel()
    x = np.empty(NPAR); x[0::2] = z.real; x[1::2] = z.imag
    # keep spectator vectors moderate: psi components ~ 0.3
    y = None
    hist = None
    for it in range(outer):
        C = build_C(x)
        Rm1, nn = RF(C, m)
        d2, y = dist2(C, m, nn, y, starts=(3 if it == 0 else 1), rng=rng)

        def obj(xx, y=y):
            C = build_C(xx)
            Rm1, nn = RF(C, m)
            d2 = 1 - overlap2(y, C, m) / nn
            d2 = max(d2, 1e-12)
            return Rm1 / d2 + lam * (np.sqrt(d2) - delta) ** 2
        r = minimize(obj, x, method='BFGS', options={'maxiter': 15})
        x = r.x
    C = build_C(x)
    Rm1, nn = RF(C, m)
    d2, y = dist2(C, m, nn, y, starts=6, rng=rng)
    return Rm1, np.sqrt(d2), x


if __name__ == "__main__":
    m = int(sys.argv[1]); delta = float(sys.argv[2]); nst = int(sys.argv[3]) if len(sys.argv) > 3 else 4
    best = None
    for sd in range(nst):
        Rm1, d, x = search(m, delta, sd)
        ratio = Rm1 / d ** 2
        print(f"  m={m} seed={sd}: d_up={d:.4f}  R/mu-1={Rm1:.5f}  ratio(R/mu-1)/d_up^2={ratio:.4f}", flush=True)
        if best is None or ratio < best[0]:
            best = (ratio, d, x)
    np.save(os.path.join(os.path.dirname(os.path.abspath(__file__)), f"ent_best_m{m}_d{delta:.2f}.npy"), best[2])
    print(f"m={m} delta={delta}: best ratio {best[0]:.4f} at d_up={best[1]:.4f}")
