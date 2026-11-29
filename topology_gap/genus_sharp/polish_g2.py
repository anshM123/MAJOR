"""Polish the best genus-2 surface: Newton on the active system when square, otherwise
report the active set; then certify a nearby fixed-H surface with positive margin."""
import sys, json, numpy as np, mpmath as mp
from hexsurf import *
from mpsurf import MPSurface
from opt_gen import build_constraints_k, solve_gen
from fixedH import max_margin
src = sys.argv[1]
tri = tet_cover(3, find_cocycle(3))
a = np.array([float(v) for v in json.load(open(src))['arcs']])
# re-converge tightly
a, h, m, E = solve_gen(tri, a, kmax=3, delta=0.6, tr=0.05)
S = Surface(tri, a); H = S.h.mean()
geos = enumerate_fast(S, 2*H + 0.6, lenmax=2*H + 0.5)
curves = distinct_curves(S, geos)
cons = build_constraints_k(S, curves, 1e-6, 3)
print("H=%.12f margin=%.2e active=%d (square needs %d)" % (H, m, len(cons), tri['nE'] - 3))
for ix, r in cons:
    print("   req %dH  lengths %s" % (r, [round(curves[i]['len'], 6) for i in ix]))
d0 = 2*np.arcsinh(1/np.tanh(H/2))
print("arcs:", np.round(a, 6), " #arcs at d0(H)=%.6f: %d" % (d0, np.sum(abs(a - d0) < 1e-6)))
out = dict(H=float(H), arcs=[float(v) for v in a], margin=float(m))
if len(cons) == tri['nE'] - 3:
    mp.mp.dps = 30
    words = [c['states'] for c in curves]
    def F(*x):
        M = MPSurface(tri, x); Hm = sum(M.h)/4
        return [M.h[v] - M.h[0] for v in (1, 2, 3)] + [sum(M.word_length(words[i]) for i in ix) - r*Hm for ix, r in cons]
    x = mp.findroot(F, [mp.mpf(v) for v in a], tol=mp.mpf(10)**-25, maxsteps=40)
    xs = [x[i] for i in range(tri['nE'])]
    Hm = sum(MPSurface(tri, xs).h)/4
    print("polished H_2 candidate =", mp.nstr(Hm, 25))
    out['H'] = str(Hm); out['arcs'] = [str(v) for v in xs]
    S = Surface(tri, [float(v) for v in xs]); print("double margin after polish:", margin_fast(S, L=2*S.h.mean()+0.3)[0])
# certificate slightly below
Hc_ = float(out['H']) - 0.01
ac, hc, mc = max_margin(tri, np.array([float(v) for v in out['arcs']]), Hc_, kmax=3)
print("certificate at H=%.4f: margin %.5f" % (Hc_, mc))
out['cert'] = dict(H=Hc_, arcs=[float(v) for v in ac], margin=float(mc))
json.dump(out, open('g2_opt.json', 'w'), indent=1)
