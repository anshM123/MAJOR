"""d=3 version of exact_n3.py: translation-invariant strips in pure Poincare AdS4 on a zigzag boundary slice t=t(x).

Each connected HRT piece between boundary lines (t_i,x_i),(t_j,x_j) is the boost of the static strip surface of
invariant width l = sqrt(dx^2-dt^2) (boosts in t-x are isometries).  Causal relations: conformally flat, and the
y-separation can be set to zero, so p is spacelike to a surface iff, in that surface's rest frame, the Euclidean
(x',z)-distance from p to the profile curve exceeds |t'|.  Areas are per unit y-length, cutoff z >= EPS.
Parties A=(P0,P1), B=(P1,P2), C=(P2,P3).  Naive wedge-label cut for B (shadow -> 0):
    K0(B) = |gamma_AB inside int EW(BC)| + |gamma_BC inside int EW(AB)|,  compared with S(B)=|gamma_B|.
"""
import math
import numpy as np
from scipy.special import gamma as G

EPS = 1e-3
C0 = math.sqrt(math.pi) * G(0.75) / G(0.25)        # l = 2 z_* C0
KAP = 4 * math.pi * G(0.75) ** 2 / G(0.25) ** 2    # A = 2/eps - KAP/l


def xprof(u):
    """x/z_* from the centre at height u=z/z_*:  int_u^1 v^2/sqrt(1-v^4) dv = C0 - (u^3/3) 2F1(1/2,3/4;7/4;u^4)"""
    from scipy.special import hyp2f1
    u = np.asarray(u, dtype=float)
    return C0 - (u ** 3 / 3) * hyp2f1(0.5, 0.75, 1.75, u ** 4)


class Strip:
    def __init__(self, a, b, nb=4000):
        (ta, xa), (tb, xb) = a, b
        dx, dt = xb - xa, tb - ta
        self.tc, self.xc, self.beta = (ta + tb) / 2, (xa + xb) / 2, dt / dx
        self.gam = 1 / math.sqrt(1 - self.beta ** 2)
        self.l = math.sqrt(dx * dx - dt * dt)
        self.zs = self.l / (2 * C0)
        # bins: log-uniform in u on [umin, 1/2], uniform in w (u = 1 - w^2) on [1/2, 1]
        umin = EPS / self.zs
        le = np.linspace(math.log(umin), math.log(0.5), nb // 2 + 1)
        ue = np.exp(le)
        um1 = np.sqrt(ue[1:] * ue[:-1])
        dA1 = (1 / ue[:-1] - 1 / ue[1:]) / self.zs * 1 / np.sqrt(1 - um1 ** 4)   # int du/(zs u^2 sqrt(1-u^4))
        we = np.linspace(0, math.sqrt(0.5), nb // 2 + 1)
        wm = 0.5 * (we[1:] + we[:-1])
        um2 = 1 - wm ** 2
        dA2 = (2 * wm * np.diff(we)) / (self.zs * um2 ** 2 * np.sqrt(1 - um2 ** 4))
        u = np.concatenate([um1, um2])
        dA = np.concatenate([dA1, dA2])
        xs = xprof(u) * self.zs
        z = u * self.zs
        # two branches (x'>0 and x'<0)
        self.xp = np.concatenate([xs, -xs])
        self.z = np.concatenate([z, z])
        self.dA = np.concatenate([dA, dA])
        # dense profile for distance tests
        self.profx, self.profz = self.xp, self.z
        half = len(self.z) // 2
        self._ord = np.concatenate([np.argsort(self.z[:half]), half + np.argsort(self.z[half:])[::-1]])
        self._rank = np.empty_like(self._ord); self._rank[self._ord] = np.arange(len(self._ord))

    def world(self):
        """bulk points (t,x,z) of the surface (t'=0 in rest frame)"""
        t = self.tc + self.gam * self.beta * self.xp
        x = self.xc + self.gam * self.xp
        return t, x, self.z

    def area(self):
        return self.dA.sum()

    def classify(self, t, x, z, chunk=500):
        """+1 inside wedge, -1 outside wedge, 0 shadow"""
        dt, dx = t - self.tc, x - self.xc
        tp = self.gam * (dt - self.beta * dx)
        xp = self.gam * (dx - self.beta * dt)
        out = np.zeros(len(t), dtype=int)
        for s in range(0, len(t), chunk):
            sl = slice(s, s + chunk)
            d2 = (xp[sl, None] - self.profx[None, :]) ** 2 + (z[sl, None] - self.profz[None, :]) ** 2
            m = np.argmin(d2, axis=1)
            # refine: point-to-segment distance on the ordered profile polyline (the raw sample distance is
            # too coarse near the anchors, where neighbouring surfaces separate only at O(z^3))
            pos = self._rank[m]
            best = np.sqrt(d2[np.arange(len(m)), m])
            for nb_ in (-1, 1):
                q = np.clip(pos + nb_, 0, len(self._ord) - 1)
                a = self._ord[pos]; b = self._ord[q]
                ax, az, bx, bz = self.profx[a], self.profz[a], self.profx[b], self.profz[b]
                px, pz = xp[sl], z[sl]
                vx, vz = bx - ax, bz - az
                L2 = vx * vx + vz * vz
                tt = np.clip(np.where(L2 > 0, ((px - ax) * vx + (pz - az) * vz) / np.where(L2 > 0, L2, 1), 0), 0, 1)
                dd = np.sqrt((px - ax - tt * vx) ** 2 + (pz - az - tt * vz) ** 2)
                best = np.minimum(best, dd)
            d = best
            # inside the profile region: |x'| < X(z) at that height (z<zs)
            u = np.clip(z[sl] / self.zs, 0, 1)
            half = len(self.z) // 2
            order = np.argsort(self.z[:half])
            inside = (z[sl] < self.zs) & (np.abs(xp[sl]) < np.interp(u, self.z[:half][order] / self.zs,
                                                                         self.xp[:half][order]))
            sp = d > np.abs(tp[sl])
            out[sl] = np.where(sp, np.where(inside, 1, -1), 0)
        return out


def measure(g, h, which):
    t, x, z = g.world()
    c = h.classify(t, x, z)
    return g.dA[c == which].sum(), g.dA[c == 0].sum()


if __name__ == '__main__':
    print('check area formula: numeric vs 2/eps - KAP/l for l=1:', Strip((0, 0), (0, 1)).area(), 2 / EPS - KAP)
    for P in ([(0.0, 0.0), (0.044, 0.317), (-0.031, 1.737), (0.041, 2.14)],
              [(0.0, 0.0), (0.0, 0.317), (0.0, 1.737), (0.0, 2.14)],
              [(0.0, 0.0), (0.10, 0.25), (-0.10, 1.70), (0.05, 2.0)]):
        g02, g13, g12, g03 = Strip(P[0], P[2]), Strip(P[1], P[3]), Strip(P[1], P[2]), Strip(P[0], P[3])
        a1, s1 = measure(g02, g13, 1)
        a2, s2 = measure(g13, g02, 1)
        b1, _ = measure(g02, g13, -1)
        b2, _ = measure(g13, g02, -1)
        # HRT of B: connected strip surface vs nothing else (single interval)
        SB, SABC = g12.area(), g03.area()
        print('points', P)
        print(f'  S(B) = {SB:.5f}  K0(B) = {a1 + a2:.5f}  K0-S = {a1 + a2 - SB:+.5f}   shadow areas {s1:.4f},{s2:.4f}')
        print(f'  S(ABC) = {SABC:.5f}  K1(ABC) = {b1 + b2:.5f}  K1-S = {b1 + b2 - SABC:+.5f}')
