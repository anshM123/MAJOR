import sys, json, math, glob
from collections import Counter
r0 = math.asinh(1.0)
res = []
for f in sys.argv[1:] or glob.glob("run_tests_*.json"):
    res += json.load(open(f))
err = [o for o in res if 'error' in o]
ok = [o for o in res if 'error' not in o]
print("metrics:", len(res), " errors:", len(err), Counter(o['fam'] for o in err))
print("cases:", Counter(o['case'] for o in ok))
print("by family x case:", sorted(Counter((o['fam'], o['case']) for o in ok).items()))
C = [o for o in ok if o['case'] == 'C']
B = [o for o in ok if o['case'] == 'B']
A = [o for o in ok if o['case'].startswith('A')]
def mn(L, key):
    v = [(key(o), o) for o in L]
    return min(v, key=lambda t: t[0]) if v else (None, None)
def mx(L, key):
    v = [(key(o), o) for o in L]
    return max(v, key=lambda t: t[0]) if v else (None, None)
print("\n--- case C (weak, |I_A| < 8 r0):", len(C))
print("  b range: %.2e .. %.3f ; max |I_A| = %.3f ; max lamA = %.3f ; max lamB = %.3f" % (
    min(o['b'] for o in C), max(o['b'] for o in C), max(o['IA'] for o in C),
    max(max(o['lamA']) for o in C), max(max(o['lamB']) for o in C)))
for name, key in [("(i) literal slack 14sqrt(b)+lamB(s+)+lamB(s-)-|I_A|", lambda o: o['i_lit_slack']),
                  ("(i) literal, sharp constant: 10.97sqrt(b)+lamB+lamB-|I_A|", lambda o: o['i_lit_slack'] - (14 - 10.97) * math.sqrt(o['b'])),
                  ("(ii) slack Delta-(2b+lamA+ +lamA-)", lambda o: o['ii_A_slack']),
                  ("(ii) slack Delta-(2b+lamB(s+)+lamB(s-))", lambda o: o['ii_B_slack']),
                  ("projection lemma slack", lambda o: o['proj_lemma_slack']),
                  ]:
    v, o = mn(C, key)
    print("  min %-58s = %+.3e   (b=%.3g, fam=%s)" % (name, v, o['b'], o['fam']))
v, o = mx(C, lambda o: abs(o['i_A_slack']))
print("  max |identity |I_A| - 2V - lamA+ - lamA-|                           = %.2e" % v)
v, o = mx(C, lambda o: o['weight'])
print("  max weight L_bd/(sqrt(b) Delta)  = %.4f  (claim 8, proved 1.732)  b=%.3g fam=%s" % (v, o['b'], o['fam']))
v, o = mx(C, lambda o: o.get('u_min', 0))
print("  max u_min (smallest u giving Delta >= 2b+lamA) = %.3f (claim uses u = b+1/2log(4/b)+12)" % v)
print("  ratio Delta/(2b+lamA+ +lamA-): min = %.3f" % min(o['Delta'] / (2 * o['b'] + sum(o['lamA'])) for o in C))
print("\n--- all cases with a four-point evaluation:")
W = [o for o in ok if 'Delta' in o]
for name, key in [("sigma-Fermi comparison D(+-u) <= D_h(u)", lambda o: min(o['Dh_slack'])),
                  ("lemma D(u) <= u + phi(v_A(u))", lambda o: min(o['lemma_A_slack'])),
                  ("lemma D(u) <= u + phi(v_B(u))", lambda o: min(o['lemma_B_slack'])),
                  ("shadow half-length - log coth(d/2)", lambda o: o['shadow_slack'])]:
    v, o = mn(W, key)
    print("  min slack %-45s = %+.3e" % (name, v))
print("  lambda_A >= 0 and nondecreasing on all grids:", all(o['lam_monotone'] for o in W))
print("\n--- case B (strong, b >= 1, |I_A| < 8r0):", len(B))
if B:
    print("  min Delta(u_b) - 2b = %+.4f ; max L_bd/Delta = %.4f (claim 4)" % (
        min(o['Delta'] - 2 * o['b'] for o in B), max(o['Lbd'] / o['Delta'] for o in B)))
print("\n--- case A (long):", len(A), " (bound Delta_A >= |I_A| - 4r0 is a triangle inequality; L_A <= |I_A|)")
