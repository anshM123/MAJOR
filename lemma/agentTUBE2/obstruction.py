"""Obstruction to the cubic-bound strategy, in the factorised sign-flip family (Lemma F family).

C(t) = (P/sqrt2) (x) |p><q|,  p = |0^m> + t (psi^m - 0^m),  q = |0^m> + t (phi^m - 0^m),
psi = (1, eps, 0), phi = (1, -eps, 0)   (phi(a) = -psi(a) <=> chart velocity normal to the cone).

Exact identity (PROVED, Lemma F step (c)):  F/mu = <w, G w>,  w = p (x) q,
   G = (x)_j [(5/3) I - (2/3) Swap_j] - I  >= 0  on two copies of (C^3)^{(x)m}.
w = w0 + t w1 + t^2 w2 with G w0 = 0, so Q2 = <w1,Gw1>, Q3 = 2Re<w1,Gw2>, Q4 = <w2,Gw2>.

Here everything is computed exactly via products of single-site kernels
  kappa(a,b;c,d) = (5/3)<a|c><b|d> - (2/3)<a|d><b|c>.
Distance: d^2 = 1 - beta^2, beta = max_{a product} |<a|p><q|a>|/(|p||q|); we use symmetric real a = (cos u, sin u, 0)^{(x)m}
(gives an UPPER bound on d, hence a LOWER bound on (R/mu-1)/d^2).
"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.optimize import minimize_scalar

def vecs(eps):
    z = np.array([1., 0., 0.]); psi = np.array([1., eps, 0.]); phi = np.array([1., -eps, 0.])
    return z, psi, phi

# a "vector" in (C^3)^{(x)m} = list of (coef, single-site vector) meaning sum coef * v^{(x)m}
def tw(p, q):  # two-copy product terms: list of (coef, a, b) meaning coef * a^m (x) b^m
    return [(c1 * c2, a, b) for (c1, a) in p for (c2, b) in q]

def GG(X, Y, m, G=True):
    """<X, (G or I) Y>, log-safe for moderate m."""
    tot = 0.0
    for (c1, a, b) in X:
        for (c2, c, d) in Y:
            ip = (a @ c) * (b @ d)
            val = -ip ** m
            if G:
                val += ((5 / 3) * (a @ c) * (b @ d) - (2 / 3) * (a @ d) * (b @ c)) ** m
            else:
                val = ip ** m
            tot += c1 * c2 * val
    return tot

def Qs(eps, m):
    z, psi, phi = vecs(eps)
    pt = [(1, psi), (-1, z)]; qt = [(1, phi), (-1, z)]; Z = [(1, z)]
    w1 = tw(pt, Z) + tw(Z, qt); w2 = tw(pt, qt)
    return GG(w1, w1, m), 2 * GG(w1, w2, m), GG(w2, w2, m), GG(w1, w1, m, False)

def g_rate(x):
    return np.log(1 + 7 * x / 3) - np.log(1 + 5 * x / 3) - 0.5 * np.log(1 + x)

if __name__ == "__main__":
    res = minimize_scalar(lambda x: -g_rate(x), bounds=(1e-4, 2), method='bounded')
    print(f"growth rate g* = max_x [log(1+7x/3) - log(1+5x/3) - log(1+x)/2] = {-res.fun:.6f} at x = eps^2 = {res.x:.5f} (eps = {np.sqrt(res.x):.5f})")
    print("NOTE: |theta|_F^2 = |w1|^2 (norm of the chart velocity L1 = (P/sqrt2)(x)(|0><phit| + |psit><0|))")
    for m in (2, 5, 10, 20, 50, 100, 200, 300, 400):
        best = None
        for eps in np.linspace(0.02, 1.2, 600):
            Q2, Q3, Q4, N2 = Qs(eps, m)
            k = abs(Q3) / (Q2 * np.sqrt(N2))
            if best is None or k > best[0]:
                best = (k, eps, Q2, Q3, Q4, N2)
        k, eps, Q2, Q3, Q4, N2 = best
        print(f"m={m:4d} (n={m+1:4d}): sup_eps |Q3|/(Q2 |th|_F) = {k:10.4f} (eps={eps:.3f}), "
              f"|Q3|/(mu|th|_w^2|th|_F) >= {abs(Q3)/(Q2*np.sqrt(N2))*Q2/ (Q2):.4f}*Q2/(mu|th|_w^2); Q3^2/(4Q2Q4) = {Q3**2/(4*Q2*Q4):.3e}", flush=True)


def closed_form(x, m):
    """Exact closed forms (x = eps^2):  Q2, Q3, Q4 in units of mu, |theta|_F^2, |theta|_w^2."""
    a7, a5, a2, a1 = 1 + 7 * x / 3, 1 + 5 * x / 3, 1 + 2 * x / 3, 1 + x
    Q2 = 2 * (a5 ** m - a1 ** m) + 2 * (a2 ** m - 1)
    Q3 = 4 * (a7 ** m - a5 ** m - a2 ** m + 1)
    return Q2, Q3, 2 * (a1 ** m - 1), 2 * (a5 ** m - 1)
