"""Independent exact check (root finding, no bins) of the simplest failure of the naive label graph.

Pure Poincare AdS3, boundary points P0..P3 on a spacelike zigzag; parties A=(P0,P1), B=(P1,P2), C=(P2,P3).
gamma_AB = g02, gamma_BC = g13 (single geodesics), gamma_B = g12.
Wedge-label cut for B (convention C0: shadow -> 0):
      K0(B) = |g02 inside int EW(BC)| + |g13 inside int EW(AB)|          (EW of an interval = causal wedge)
Wedge-label cut for ABC (convention C1: shadow -> 1, i.e. label 0 iff inside int EW(complement)):
      K1(ABC) = |g02 inside int EW((BC)^c)| + |g13 inside int EW((AB)^c)|
The static triangle inequality gives K >= S; we exhibit K < S.
"""
import math
import numpy as np
from scipy.optimize import brentq

EPS = 1e-6


class Geo:
    def __init__(self, a, b):
        (ta, xa), (tb, xb) = a, b
        dx, dt = xb - xa, tb - ta
        self.tc, self.xc, self.beta = (ta + tb) / 2, (xa + xb) / 2, dt / dx
        self.gam = 1 / math.sqrt(1 - self.beta ** 2)
        self.R = math.sqrt(dx * dx - dt * dt) / 2

    def pt(self, th):
        c = math.cos(th)
        return (self.tc + self.gam * self.beta * self.R * c, self.xc + self.gam * self.R * c, self.R * math.sin(th))

    def rest(self, p):
        t, x, z = p
        dt, dx = t - self.tc, x - self.xc
        tp = self.gam * (dt - self.beta * dx)
        xp = self.gam * (dx - self.beta * dt)
        return tp, math.hypot(xp, z)

    def f_in(self, p):   # >0 iff p in open inner causal wedge
        tp, r = self.rest(p)
        return self.R - abs(tp) - r

    def f_out(self, p):  # >0 iff p in open outer wedge
        tp, r = self.rest(p)
        return r - self.R - abs(tp)

    def length(self, th1, th2):
        return math.log(math.tan(th2 / 2)) - math.log(math.tan(th1 / 2))

    def th0(self):
        return math.asin(EPS / self.R)


def measure(g, h, which):
    """regulated length of g inside the open wedge of h ('in' or 'out')"""
    f = (lambda th: h.f_in(g.pt(th))) if which == 'in' else (lambda th: h.f_out(g.pt(th)))
    a, b = g.th0(), math.pi - g.th0()
    grid = np.linspace(a, b, 20001)
    vals = np.array([f(t) for t in grid])
    tot = 0.0
    k = 0
    while k < len(grid) - 1:
        if vals[k] > 0:
            # find start
            s = grid[k] if k == 0 else brentq(f, grid[k - 1], grid[k])
            j = k
            while j < len(grid) - 1 and vals[j + 1] > 0:
                j += 1
            e = grid[-1] if j == len(grid) - 1 else brentq(f, grid[j], grid[j + 1])
            tot += g.length(s, e)
            k = j + 1
        else:
            k += 1
    return tot


def full(g):
    return g.length(g.th0(), math.pi - g.th0())


if __name__ == '__main__':
    for P in ([(0.0, 0.0), (0.044, 0.317), (-0.031, 1.737), (0.041, 2.14)],
              [(0.0, 0.0), (0.0, 0.317), (0.0, 1.737), (0.0, 2.14)]):
        g02, g13, g12, g03 = Geo(P[0], P[2]), Geo(P[1], P[3]), Geo(P[1], P[2]), Geo(P[0], P[3])
        K0 = measure(g02, g13, 'in') + measure(g13, g02, 'in')
        K1 = measure(g02, g13, 'out') + measure(g13, g02, 'out')
        print('points', P)
        print(f'  S(B)  = |g12| = {full(g12):.6f}   K0(B)  = {K0:.6f}   K0-S = {K0 - full(g12):+.6f}')
        print(f'  S(ABC)= |g03| = {full(g03):.6f}   K1(ABC)= {K1:.6f}   K1-S = {K1 - full(g03):+.6f}')
        sh = full(g02) - measure(g02, g13, 'in') - measure(g02, g13, 'out')
        print(f'  causal-shadow length of g13 on g02: {sh:.6f}')
