#!/usr/bin/env python3
"""Numerical checks for the dominance argument (see DOMINANCE.md).

1. Tetrahedral seed: four right-angled hexagons, seams s_RA = s_BC = s, others eps = e^{-t}.
   Check H(t) = 4t + log16 + 4 log cosh(s/2) - 2 log sinh(s/2) + o(1).
2. Funnel = flat half-cylinder of height pi/2 (so Y = double of X with height-pi cylinders).
3. Embedded half-width w of the band around each seam (inside its two hexagons), computed by
   building the hexagons in the hyperboloid model; w = min(adjacent cuff sides, dist to opposite side).
4. Extremal-length bound for each doubled seam on Y:
      EL <= Area_g(A)/(2w)^2,  Area_g(A) = 4*pi*w + 4*seam*sinh(w),   l_Y <= pi*EL  (Maskit).
   Compare with the claimed  l_Y <= pi(3+2pi)/(2w)  (valid when seam*sinh(w) <= 1.5 w).
5. Smallness needed for the gap  pi^3/l_max - 6pi^3 - 2C_3 > 0  as a function of the unknown C_3.
"""
import mpmath as mp

mp.mp.dps = 200


def mink(u, v):
    return -u[0] * v[0] + u[1] * v[1] + u[2] * v[2]


def hexagon(sides):
    """Walk a right-angled hexagon with the given 6 side lengths. Returns normals of side lines
    and the closure error. Frame = (point p, unit tangent v, unit normal w)."""
    p = mp.matrix([1, 0, 0]); v = mp.matrix([0, 1, 0]); w = mp.matrix([0, 0, 1])
    normals = []
    for L in sides:
        normals.append(w.copy())
        p, v = mp.cosh(L) * p + mp.sinh(L) * v, mp.sinh(L) * p + mp.cosh(L) * v
        v, w = w, -v  # left turn by pi/2
    err = mp.norm(p - mp.matrix([1, 0, 0])) + mp.norm(v - mp.matrix([0, 1, 0]))
    return normals, err


def opp(a, b, c):
    """cuff side opposite seam c, between seams a and b."""
    return mp.acosh((mp.cosh(c) + mp.cosh(a) * mp.cosh(b)) / (mp.sinh(a) * mp.sinh(b)))


def face(sa, sb, sc):
    """Hexagon with seams (sa, sb, sc) in cyclic order seam,cuff,seam,cuff,seam,cuff.
    Cuff after seam sa lies between sa and sb, opposite sc, etc."""
    ca = opp(sa, sb, sc); cb = opp(sb, sc, sa); cc = opp(sc, sa, sb)
    sides = [sa, ca, sb, cb, sc, cc]
    normals, err = hexagon(sides)
    return sides, normals, err


def band_halfwidth(sides, normals, i):
    """Max half-width of the Fermi band around seam i inside this hexagon."""
    n = len(sides)
    adj = [sides[(i - 1) % n], sides[(i + 1) % n]]
    d_opp = mp.acosh(abs(mink(normals[i], normals[(i + 3) % n])))
    return min(adj + [d_opp]), d_opp


def seed(s, t):
    e = mp.e ** (-t)
    S = {('R', 'A'): s, ('B', 'C'): s, ('R', 'B'): e, ('R', 'C'): e, ('A', 'B'): e, ('A', 'C'): e}
    sl = lambda x, y: S.get((x, y), S.get((y, x)))
    faces = [('R', 'A', 'B'), ('R', 'B', 'C'), ('R', 'A', 'C'), ('A', 'B', 'C')]
    cuff = {v: mp.mpf(0) for v in 'RABC'}
    width = {}
    maxerr = 0
    for (x, y, z) in faces:
        sides, normals, err = face(sl(x, y), sl(y, z), sl(z, x))
        maxerr = max(maxerr, err)
        # cuff after seam xy is at vertex y, after yz at z, after zx at x
        cuff[y] += sides[1]; cuff[z] += sides[3]; cuff[x] += sides[5]
        for idx, key in ((0, frozenset((x, y))), (2, frozenset((y, z))), (4, frozenset((z, x)))):
            w, _ = band_halfwidth(sides, normals, idx)
            width[key] = min(width.get(key, mp.inf), w)
    return S, cuff, width, maxerr


def el_bound(seam, w):
    area = 4 * mp.pi * w + 4 * seam * mp.sinh(w)
    EL = area / (2 * w) ** 2
    return mp.pi * EL


if __name__ == '__main__':
    print('funnel conformal height  int_0^inf drho/cosh rho =', mp.quad(lambda r: 1 / mp.cosh(r), [0, mp.inf]),
          ' (pi/2 =', mp.pi / 2, ')')
    for s in [mp.mpf('0.5'), mp.mpf('0.1'), mp.mpf('1e-3')]:
        print('\n=== s =', s)
        for t in [10, 20, 40, 80]:
            S, cuff, width, err = seed(s, t)
            Hpred = 4 * t + mp.log(16) + 4 * mp.log(mp.cosh(s / 2)) - 2 * mp.log(mp.sinh(s / 2))
            lines = []
            lmax = 0
            for (x, y), seam in S.items():
                w = width[frozenset((x, y))] * (1 - mp.mpf('1e-12'))
                l = el_bound(seam, w)
                claimed = mp.pi * (3 + 2 * mp.pi) / (2 * w)
                ok_claim = seam * mp.sinh(w) <= 1.5 * w
                lmax = max(lmax, l)
                lines.append(f'  seam {x}{y}: len={mp.nstr(seam,4):>10} w={mp.nstr(w,6):>9} '
                             f'l_Y<={mp.nstr(l,5):>8} (pi^2/w={mp.nstr(mp.pi**2/w,5)}) claimed<={mp.nstr(claimed,5)} '
                             f'[claim hyp ok: {ok_claim}]')
            print(f't={t}: closure err {mp.nstr(err,3)}; cuffs', {k: mp.nstr(v - Hpred, 3) for k, v in cuff.items()},
                  '(H - Hpred)')
            print('\n'.join(lines))
            print(f'  l_max bound = {mp.nstr(lmax,5)};  collar => non-P curves >= 1 needs l_max <= 2.8: {lmax <= 2.8}')
    # smallness threshold
    print('\nGap condition pi^3/l_max > 6 pi^3 + 2 C3  <=>  l_max < 1/(6 + 2 C3/pi^3).')
    for C3 in [0, 10, 100, 1000]:
        target = 1 / (6 + 2 * mp.mpf(C3) / mp.pi ** 3)
        # s-seam curve bound with w ~ arsinh(1/sinh(s/2)) at large t: find s with bound = target
        f = lambda logs: el_bound(mp.e ** logs, mp.asinh(1 / mp.sinh(mp.e ** logs / 2))) - target
        logs0 = mp.findroot(f, -70)
        print(f'  C3={C3:5}: need l_max < {mp.nstr(target,4)}  ->  s < ~ 10^{mp.nstr(logs0/mp.log(10),4)}')
