"""Hadamard surfaces with -1 <= K <= 0 in Fermi coordinates about the common perpendicular.

Every simply connected complete surface with K <= 0 that contains two disjoint geodesics A, B with
a common perpendicular sigma can be written globally as

        g = dy^2 + G(x,y)^2 dx^2 ,   G(x,0) = 1, G_y(x,0) = 0,   G_yy = -K G ,

where sigma = {y = 0}, A = {x = 0}, B = {x = d}; A(t) = (0,t), B(s) = (d,s) are arclength
parametrisations from the feet.  We prescribe m = 1 + K in [0,1] (m = 8 pi G rho) and solve the
Riccati equation p = G_y/G, dp/dy = (1-m) - p^2, p(x,0) = 0, H = log G, on a grid (RK4).

Unit-speed geodesics, tangent T = sin(al) e_x + cos(al) e_y  (e_x = d_x/G, e_y = d_y):
        x' = sin(al) e^{-H},   y' = cos(al),   al' = -p sin(al)
(the connection form of dy^2 + G^2 dx^2 is -G_y dx).
All distance computations below are well conditioned two-point problems:
  * r_A(t) = dist(A(t),B): normal geodesic from B(s), stopped at height y = t, solve x = 0 for s;
  * r_B(s) = dist(B(s),A): normal geodesic from A(t), stopped at y = s, solve x = d for t;
  * D(u)   = dist(A(u),B(u)): geodesics from the lowest point (x_m,y_m) (horizontal tangent),
             stopped at y = u, 2x2 Newton for x_left = 0, x_right = d.
"""
import math
import numpy as np
from numba import njit
from scipy.optimize import brentq

r0 = math.asinh(1.0)


# ------------------------------------------------------------------ grid + interpolation
@njit(cache=True)
def _riccati(mgrid, hy):
    # mgrid[i, k] = m(x_i, k*hy/2) for k = 0..2n ; returns p, H at k*hy, k = 0..n
    nx, n2 = mgrid.shape
    n = (n2 - 1) // 2
    P = np.zeros((nx, n + 1)); Hh = np.zeros((nx, n + 1))
    for i in range(nx):
        p = 0.0; H = 0.0
        for k in range(n):
            m0 = mgrid[i, 2 * k]; m1 = mgrid[i, 2 * k + 1]; m2 = mgrid[i, 2 * k + 2]
            k1 = (1 - m0) - p * p
            k2 = (1 - m1) - (p + hy / 2 * k1) ** 2
            k3 = (1 - m1) - (p + hy / 2 * k2) ** 2
            k4 = (1 - m2) - (p + hy * k3) ** 2
            pn = p + hy / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
            # H increment by Simpson; midpoint value of p from cubic Hermite with slopes k1, f2
            f2 = (1 - m2) - pn * pn
            pm = 0.5 * (p + pn) + hy / 8 * (k1 - f2)
            H = H + hy / 6 * (p + 4 * pm + pn)
            p = pn
            P[i, k + 1] = p; Hh[i, k + 1] = H
    return P, Hh


@njit(cache=True)
def _interp(F, x0, hx, y0, hy, x, y):
    nx, ny = F.shape
    fx = (x - x0) / hx; fy = (y - y0) / hy
    i = int(math.floor(fx)); j = int(math.floor(fy))
    if i < 1: i = 1
    if i > nx - 3: i = nx - 3
    if j < 1: j = 1
    if j > ny - 3: j = ny - 3
    tx = fx - i; ty = fy - j
    # cubic Lagrange weights on nodes -1,0,1,2
    wx0 = -tx * (tx - 1) * (tx - 2) / 6; wx1 = (tx + 1) * (tx - 1) * (tx - 2) / 2
    wx2 = -(tx + 1) * tx * (tx - 2) / 2; wx3 = (tx + 1) * tx * (tx - 1) / 6
    wy0 = -ty * (ty - 1) * (ty - 2) / 6; wy1 = (ty + 1) * (ty - 1) * (ty - 2) / 2
    wy2 = -(ty + 1) * ty * (ty - 2) / 2; wy3 = (ty + 1) * ty * (ty - 1) / 6
    s = 0.0
    for a in range(4):
        wa = wx0 if a == 0 else (wx1 if a == 1 else (wx2 if a == 2 else wx3))
        row = 0.0
        ii = i - 1 + a
        row = (wy0 * F[ii, j - 1] + wy1 * F[ii, j] + wy2 * F[ii, j + 1] + wy3 * F[ii, j + 2])
        s += wa * row
    return s


@njit(cache=True)
def _rhs(Hg, Pg, x0, hx, y0, hy, x, y, a):
    H = _interp(Hg, x0, hx, y0, hy, x, y)
    p = _interp(Pg, x0, hx, y0, hy, x, y)
    s = math.sin(a)
    return s * math.exp(-H), math.cos(a), -p * s


@njit(cache=True)
def _step(Hg, Pg, x0, hx, y0, hy, x, y, a, h):
    a1, b1, c1 = _rhs(Hg, Pg, x0, hx, y0, hy, x, y, a)
    a2, b2, c2 = _rhs(Hg, Pg, x0, hx, y0, hy, x + h / 2 * a1, y + h / 2 * b1, a + h / 2 * c1)
    a3, b3, c3 = _rhs(Hg, Pg, x0, hx, y0, hy, x + h / 2 * a2, y + h / 2 * b2, a + h / 2 * c2)
    a4, b4, c4 = _rhs(Hg, Pg, x0, hx, y0, hy, x + h * a3, y + h * b3, a + h * c3)
    return (x + h / 6 * (a1 + 2 * a2 + 2 * a3 + a4), y + h / 6 * (b1 + 2 * b2 + 2 * b3 + b4),
            a + h / 6 * (c1 + 2 * c2 + 2 * c3 + c4))


@njit(cache=True)
def _shoot_y(Hg, Pg, x0, hx, y0, hy, xs, ys, a, Yt, xlo, xhi, h, smax):
    """integrate until y = Yt. returns (x at event, length); x = -1e300/+1e300 if the geodesic
    leaves the strip xlo < x < xhi first; nan if smax reached."""
    x = xs; y = ys; s = 0.0
    sg = 1.0 if Yt > ys else -1.0
    while s < smax:
        xn, yn, an = _step(Hg, Pg, x0, hx, y0, hy, x, y, a, h)
        if sg * (yn - Yt) >= 0:
            hh = h * (Yt - y) / (yn - y)
            for _ in range(5):
                xr, yr, ar = _step(Hg, Pg, x0, hx, y0, hy, x, y, a, hh)
                vy = math.cos(ar)
                if abs(vy) < 1e-14:
                    break
                hh = hh - (yr - Yt) / vy
            xr, yr, ar = _step(Hg, Pg, x0, hx, y0, hy, x, y, a, hh)
            return xr, s + hh
        if xn < xlo:
            return -1e300, np.nan
        if xn > xhi:
            return 1e300, np.nan
        x = xn; y = yn; a = an; s += h
    return np.nan, np.nan


@njit(cache=True)
def _shoot_x(Hg, Pg, x0, hx, y0, hy, xs, ys, a, Xt, h, smax):
    """integrate until x = Xt; returns (y at event, length)."""
    x = xs; y = ys; s = 0.0
    sg = 1.0 if Xt > xs else -1.0
    while s < smax:
        xn, yn, an = _step(Hg, Pg, x0, hx, y0, hy, x, y, a, h)
        if sg * (xn - Xt) >= 0:
            hh = h * (Xt - x) / (xn - x)
            for _ in range(5):
                xr, yr, ar = _step(Hg, Pg, x0, hx, y0, hy, x, y, a, hh)
                vx = math.sin(ar) * math.exp(-_interp(Hg, x0, hx, y0, hy, xr, yr))
                hh = hh - (xr - Xt) / vx
            xr, yr, ar = _step(Hg, Pg, x0, hx, y0, hy, x, y, a, hh)
            return yr, s + hh
        x = xn; y = yn; a = an; s += h
    return np.nan, np.nan


class Surface:
    def __init__(self, mfun, d, Y=21.0, hy=0.01, hx=0.02, margin=0.1, h=0.01):
        self.d = d; self.Y = Y; self.h = h
        self.hx = hx; self.hy = hy
        nxm = int(math.ceil(margin / hx)) + 2
        self.x0 = -nxm * hx
        nx = int(math.ceil((d + 2 * nxm * hx) / hx)) + 1
        xg = self.x0 + hx * np.arange(nx)
        self.xg = xg
        n = int(round(Y / hy))
        yh = np.arange(2 * n + 1) * (hy / 2)
        Pp, Hp = _riccati(np.clip(mfun(xg[:, None], yh[None, :]), 0, 1).astype(float), hy)
        Pm, Hm = _riccati(np.clip(mfun(xg[:, None], -yh[None, :]), 0, 1).astype(float), hy)
        self.y0 = -n * hy
        self.Hg = np.ascontiguousarray(np.concatenate([Hm[:, ::-1], Hp[:, 1:]], axis=1))
        self.Pg = np.ascontiguousarray(np.concatenate([-Pm[:, ::-1], Pp[:, 1:]], axis=1))
        self.xlo = self.x0 + 2 * hx; self.xhi = xg[-1] - 2 * hx
        self.mfun = mfun
        self.k = math.sinh(d / 2); self.b = -math.log(self.k)

    def H(self, x, y):
        return _interp(self.Hg, self.x0, self.hx, self.y0, self.hy, x, y)

    def sy(self, xs, ys, a, Yt, smax=100.0):
        return _shoot_y(self.Hg, self.Pg, self.x0, self.hx, self.y0, self.hy, xs, ys, a, Yt,
                        self.xlo, self.xhi, self.h, smax)

    # --------------------------------------------------------------------------------
    @staticmethod
    def _clip(x, big=50.0):
        if x != x:          # nan: treat as having left towards -x
            return -big
        return max(-big, min(big, x))

    def rA(self, t, xtol=1e-14):
        """r_A(t) = dist(A(t), B) and the parameter s of the projection of A(t) onto B.
        Normal geodesic from B(s), stopped at height t; x(s) is monotone in s; solve x = 0."""
        if t == 0:
            return self.d, 0.0
        f = lambda s: self._clip(self.sy(self.d, s, -math.pi / 2, t)[0])
        e = 1e-11 * max(1.0, abs(t))
        lo, hi = (1e-15, t - e) if t > 0 else (t + e, -1e-15)
        edge = hi if t > 0 else lo
        if f(edge) <= 0:
            # flat strip: the normal from B(t) stays at height t; then s = t
            y, L = _shoot_x(self.Hg, self.Pg, self.x0, self.hx, self.y0, self.hy, self.d, t, -math.pi / 2, 0.0, self.h, 100.0)
            return L, t
        s = brentq(f, lo, hi, xtol=xtol, rtol=1e-15, maxiter=200)
        return self.sy(self.d, s, -math.pi / 2, t)[1], s

    def rB(self, s, xtol=1e-14):
        """r_B(s) = dist(B(s), A) and the parameter t of the projection of B(s) onto A."""
        if s == 0:
            return self.d, 0.0
        f = lambda t: self._clip(self.sy(0.0, t, math.pi / 2, s)[0]) - self.d
        e = 1e-11 * max(1.0, abs(s))
        lo, hi = (1e-15, s - e) if s > 0 else (s + e, -1e-15)
        edge = hi if s > 0 else lo
        if f(edge) >= 0:
            y, L = _shoot_x(self.Hg, self.Pg, self.x0, self.hx, self.y0, self.hy, 0.0, s, math.pi / 2, self.d, self.h, 100.0)
            return L, s
        t = brentq(f, lo, hi, xtol=xtol, rtol=1e-15, maxiter=200)
        return self.sy(0.0, t, math.pi / 2, s)[1], t

    def _turn(self, xm, ym, u):
        xR, LR = self.sy(xm, ym, math.pi / 2, u)
        xL, LL = self.sy(xm, ym, -math.pi / 2, u)
        return xL, xR, LL + LR

    def D(self, u):
        """dist(A(u), B(u)), via the extremal-height point (xm, ym) of the connecting geodesic:
        shots from (xm, ym) with horizontal tangent, stopped at height u; xL = 0, xR = d."""
        d = self.d
        if abs(u) < 1e-9:
            return d
        def xm_of(ym):
            f = lambda xm: self._clip(self.sy(xm, ym, -math.pi / 2, u)[0])
            if f(d) <= 0:
                return d
            return brentq(f, 0.0, d, xtol=1e-15, rtol=1e-15, maxiter=200)
        def g(ym):
            xm = xm_of(ym)
            return self._clip(self.sy(xm, ym, math.pi / 2, u)[0]) - d
        if u > 0:
            lo, hi = 1e-9, u * (1 - 1e-12)
        else:
            lo, hi = u * (1 - 1e-12), -1e-9
        edge = hi if u > 0 else lo
        ge = g(edge)
        if ge == 0 or ((ge > 0) if u > 0 else (ge < 0)):
            # flat strip at height u: the connecting geodesic is the horizontal segment y = u
            y, L = _shoot_x(self.Hg, self.Pg, self.x0, self.hx, self.y0, self.hy, 0.0, u, math.pi / 2, d, self.h, 100.0)
            if abs(y - u) < 1e-6:
                return L
        try:
            ym = brentq(g, lo, hi, xtol=1e-15, rtol=1e-15, maxiter=200)
        except ValueError:
            # nearly flat strip at height u (lowest point within ~1e-12 of u): direct shooting from
            # A(u) is well conditioned there
            def fy(al):
                y, L = _shoot_x(self.Hg, self.Pg, self.x0, self.hx, self.y0, self.hy, 0.0, u, al, d, self.h, 100.0)
                return (y - u) if y == y else 50.0
            al = brentq(fy, math.pi / 2 - 0.3, math.pi / 2 + 0.3, xtol=1e-15, rtol=1e-15, maxiter=200)
            return _shoot_x(self.Hg, self.Pg, self.x0, self.hx, self.y0, self.hy, 0.0, u, al, d, self.h, 100.0)[1]
        xm = xm_of(ym)
        xL, xR, L = self._turn(xm, ym, u)
        return L


# ------------------------------------------------------------------- hyperbolic model formulas
def Dh(u, d):
    return 2 * np.arcsinh(np.sinh(d / 2) * np.cosh(u))


def rh(s, d):
    return np.arcsinh(np.sinh(d) * np.cosh(s))


def vlag(r, d):
    return np.arccosh(np.maximum(1.0, np.sinh(r) / math.sinh(d)))


def phi(v, d):
    return 2 * np.arcsinh(np.sinh(d / 2) * np.cosh(v)) - v
