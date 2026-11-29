"""High-precision (mpmath) version of the hexagon surface: boundary lengths and
holonomy traces of given walks.  Used to polish optima and to re-verify."""
import mpmath as mp

def T(d):
    e = mp.e ** (d / 2)
    return mp.matrix([[e, 0], [0, 1 / e]])

def K(th):
    c, s = mp.cos(th / 2), mp.sin(th / 2)
    return mp.matrix([[c, s], [-s, c]])

def inv(A):
    return mp.matrix([[A[1, 1], -A[0, 1]], [-A[1, 0], A[0, 0]]])

class MPSurface:
    def __init__(self, tri, a):
        self.tri = tri
        self.a = [mp.mpf(x) for x in a]
        nT = tri['nT']
        KQ, KPI = K(mp.pi / 2), K(mp.pi)
        self.beta = [[None] * 3 for _ in range(nT)]
        self.V = [[None] * 3 for _ in range(nT)]
        for t in range(nT):
            ae = [self.a[tri['tri_edge'][t][j]] for j in range(3)]
            for j in range(3):
                ap, ac, ao = ae[(j - 1) % 3], ae[j], ae[(j + 1) % 3]
                self.beta[t][j] = mp.acosh((mp.cosh(ao) + mp.cosh(ap) * mp.cosh(ac)) / (mp.sinh(ap) * mp.sinh(ac)))
            F = mp.eye(2)
            for j in range(3):
                self.V[t][j] = F
                F = F * T(ae[j]) * KQ * T(self.beta[t][(j + 1) % 3]) * KQ
            err = min(mp.mnorm(F - mp.eye(2), 1), mp.mnorm(F + mp.eye(2), 1))
            assert err < mp.mpf(10) ** (-mp.mp.dps + 8), err
        self.M = [[None] * 3 for _ in range(nT)]
        for t in range(nT):
            for j in range(3):
                t2, j2 = tri['nbr'][t][j]
                ae = self.a[tri['tri_edge'][t][j]]
                self.M[t][j] = self.V[t][j] * T(ae) * KPI * inv(self.V[t2][j2])
        nV = 1 + max(max(v) for v in tri['tri_vert'])
        self.h = [mp.mpf(0)] * nV
        for t in range(nT):
            for j in range(3):
                self.h[tri['tri_vert'][t][j]] += self.beta[t][j]

    def word_length(self, states):
        g = mp.eye(2)
        n = len(states)
        nbr = self.tri['nbr']
        for k in range(n):
            t, s = states[k]
            tn, sn = states[(k + 1) % n]
            x = [xx for xx in ((s + 1) % 3, (s + 2) % 3) if tuple(nbr[t][xx]) == (tn, sn)][0]
            g = g * self.M[t][x]
        return 2 * mp.acosh(abs(g[0, 0] + g[1, 1]) / 2)
