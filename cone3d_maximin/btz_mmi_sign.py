"""The second-order time-odd correction is NOT sign-definite on facet combinations.
Planar rotating BTZ (r_+=1, r_-=delta), three adjacent intervals A,B,C of lengths la, lb, lc on t=0.
Exact HRT lengths: S(L) = log[(b+ b-/pi^2) sinh(pi L/b+) sinh(pi L/b-)], unions by the 2+1 matching rule
(AC = min(S(A)+S(C), S(ABC)+S(B))).  We print -I3 (MMI combination) exactly, and the delta^2 coefficient
split into the slice part and the time-odd part sum_C t(C) Q(chi_C), with t(L) from btz_second_order.T2.
Run: python3 -I -W ignore btz_mmi_sign.py
"""
import numpy as np, importlib.util, os, contextlib, io
spec = importlib.util.spec_from_file_location('b2', os.path.join(os.path.dirname(os.path.abspath(__file__)), 'btz_second_order.py'))
b2 = importlib.util.module_from_spec(spec)
with contextlib.redirect_stdout(io.StringIO()):
    spec.loader.exec_module(b2)

def S(L, dl):
    return b2.exact(L, dl)

def negI3(la, lb, lc, dl, which=None):
    A, B, C = S(la, dl), S(lb, dl), S(lc, dl)
    AB, BC, ABC = S(la+lb, dl), S(lb+lc, dl), S(la+lb+lc, dl)
    disc, conn = A + C, ABC + B
    AC = min(disc, conn) if which is None else (disc if which == 'disc' else conn)
    return AB + BC + AC - A - B - C - ABC, ('disc' if disc <= conn else 'conn')

for (la, lb, lc) in [(1, 1, 1), (1, 0.3, 1), (2, 0.5, 2), (0.5, 2, 0.5)]:
    v0, ph = negI3(la, lb, lc, 0.0)
    t = {L: b2.T2(L) for L in {la, lb, lc, la+lb, lb+lc, la+lb+lc}}
    if ph == 'disc':   # components: A,B,C,AB,BC,ABC geodesics; AC = A u C
        qt = t[la+lb] + t[lb+lc] - t[lb] - t[la+lb+lc]
    else:              # AC = ABC u B
        qt = t[la+lb] + t[lb+lc] - t[la] - t[lc]
    dl = 0.02
    v, _ = negI3(la, lb, lc, dl, ph)
    print(f'A,B,C={la},{lb},{lc}  AC phase={ph}:  -I3(delta=0)={v0:.6f}  -I3(delta={dl})={v:.6f}  '
          f'[delta^2 coeff total={(v-v0)/dl**2:+.6f}, time-odd part sum t(C)Q(chi_C)={qt:+.6f}]')
