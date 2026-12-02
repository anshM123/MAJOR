"""agentO1M2: checks of every PROVED step in PROOF.md, plus exact refutations.  run: python3 -I chk_o1m2.py"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from m2lib import *
rng = np.random.default_rng(2026)
SQ2 = 1/np.sqrt(2); TS = [0.3, 0.5, 0.6, 2/3, SQ2, 0.8, 0.9, 1.0]
out = []
def rep(tag, val, note=''):
    s = f"[{tag}] {val:+.3e}  {note}"; print(s); out.append(s)

def families(m, d, n, rng):
    D = d**m; L = []
    for i in range(n):
        k = i % 6
        if k == 0: v = [randstate(D, rng) for _ in range(4)]
        elif k == 1:                                   # near diagonal
            b = [randstate(D, rng), randstate(D, rng)]; e = 10**rng.uniform(-3, 0)
            v = [b[0], unit(b[0]+e*randstate(D, rng)), b[1], unit(b[1]+e*randstate(D, rng))]
        elif k == 2 and d == 2:                        # phi0, chi0 products
            v = [kron(*[randstate(2, rng) for _ in range(m)]), randstate(D, rng), kron(*[randstate(2, rng) for _ in range(m)]), randstate(D, rng)]
        elif k == 3:                                   # real
            v = [randstate(D, rng, real=True) for _ in range(4)]
        elif k == 4:                                   # half-spectator
            p = randstate(D, rng); v = [p, p, randstate(D, rng), randstate(D, rng)]
        else:                                          # all close to a common product
            z = kron(*[randstate(d, rng) for _ in range(m)]); e = 10**rng.uniform(-2, 0)
            v = [unit(z+e*randstate(D, rng)) for _ in range(4)]
        L.append(v)
    return L

# ---------------------------------------------------------------- 0. library vs brute force
mx = 0
for m, d in [(1, 2), (2, 2), (2, 3), (3, 2)]:
    for v in families(m, d, 12, rng):
        for t in (2/3, 1.0):
            a = QX(*v, m, d, t); b = brute(*v, m, d, t)
            mx = max(mx, abs(a['gap']-b['gap']), abs(a['aZ']-abs(b['Z'])), abs(a['e00']-b['e00']))
rep('LIB', mx, 'max |library - brute force| (gap, |Z|, e00), m<=3')

# ---------------------------------------------------------------- 1. reduction (O1) <= (S4') + (AQ)
mx = -9
for m, d in [(1, 2), (2, 2), (2, 3), (3, 2)]:
    for v in families(m, d, 60, rng):
        for t in TS:
            q = QX(*v, m, d, t)
            lhs = q['gap']; rhs = t*q['gapS4p'] + t*q['gapAQ']
            mx = max(mx, lhs - rhs)
rep('RED', mx, 'max( O1gap - t*S4pgap - t*AQgap ) <= 0 (identity |Z| <= oU oV + |c|)')

# ---------------------------------------------------------------- 2. AQ at m = 2 = sitewise AH_2
mx = 0; mxg = -9
for d in (2, 3):
    for v in families(2, d, 60, rng):
        for t in TS:
            q = QX(*v, 2, d, t)
            # D^A_U^2 = 2 piU_{A}, A = first site <-> bitmask 0b10 ; B <-> 0b01
            DA = np.sqrt(max(4*q['piU'][2].real*q['piV'][2].real, 0)); DB = np.sqrt(max(4*q['piU'][1].real*q['piV'][1].real, 0))
            mx = max(mx, abs(t*(DA+DB) - 2*t*q['Bodd']))
            mxg = max(mxg, q['gapAQ'])
rep('AQid', mx, 'm=2: |t(D^A_U D^A_V + D^B_U D^B_V) - 2t B_odd|')
rep('AQ2', mxg, 'm=2 (d=2,3), all t in TS: max AQ gap (PROVED via AH_2 sitewise; must be <= 0)')

# ---------------------------------------------------------------- 3. wrong-pairing theorem (Thm 3 route), t <= 1/sqrt2
mx1 = -9; mx2 = -9; mxT3 = -9
for m, d in [(1, 2), (2, 2), (2, 3), (3, 2)]:
    for v in families(m, d, 60, rng):
        for t in [0.3, 0.5, 0.6, 2/3, SQ2]:
            q = QX(*v, m, d, t)
            mxT3 = max(mxT3, q['gapT3'])
            bound = t*q['sqpi0'] + (1-t)/2*q['s00'] + (1+t)/2*q['s01']
            mx1 = max(mx1, t*q['aZ'] - bound)
            if q['s01'] <= q['s00']: mx2 = max(mx2, q['gap'])
rep('T3', mxT3, 'agentS1 Theorem 3 (refined) on samples: max(oU oV - T3) <= 0')
rep('WP', mx1, 'max( t|Z| - [t sqrt(piU0 piV0) + (1-t)/2 s00 + (1+t)/2 s01] ) <= 0, t <= 1/sqrt2')
rep('WPO1', mx2, 'max O1 gap on samples with e01 e10 <= e00 e11')

# ---------------------------------------------------------------- 4. S4' structure
# 4a: m = 1, S4' without energy: u v <= sigma - alpha <= sigma - (2t-1) alpha
mx = -9
for _ in range(3000):
    v = [randstate(2, rng) for _ in range(4)]
    for t in TS:
        q = QX(*v, 1, 2, t)
        mx = max(mx, q['oU']*q['oV'] - (q['Beven'] - (2*t-1)*q['Bodd']))
rep('S4m1', mx, "m=1: max( oU oV - [B_even - (2t-1) B_odd] ) <= 0 (no energy)")
# 4b: weight lemma for tensor stability: omega_{E1} omega_{E2} <= omega_{E1 u E2}, t in [1/2,1]
def om(k, t): return t**k if k % 2 == 0 else -(2*t-1)*t**(k-1)
mx = -9
for t in np.linspace(0.5, 1, 51):
    for k1 in range(9):
        for k2 in range(9): mx = max(mx, om(k1, t)*om(k2, t) - om(k1+k2, t))
rep('TSw', mx, 'max( omega_k1 omega_k2 - omega_{k1+k2} ), t in [1/2,1]')
# 4c: S4' on product quadruples (tensor closure of m = 1), with and without energy
mx = -9; mx0 = -9
for m in (2, 3):
    for _ in range(300):
        sites = [[randstate(2, rng) for _ in range(4)] for _ in range(m)]
        v = [kron(*[s[k] for s in sites]) for k in range(4)]
        for t in [0.5, 0.6, 2/3, SQ2, 0.9, 1.0]:
            q = QX(*v, m, 2, t)
            mx = max(mx, q['gapS4p']); mx0 = max(mx0, q['oU']*q['oV'] - (q['Beven'] - (2*t-1)*q['Bodd']))
rep('S4prod', mx, "S4' on all-product quadruples, m=2,3, t in [1/2,1]")
rep('S4prod0', mx0, "same without the energy term (energy-free form, tensor closure of m=1)")
# 4d: half-spectator: S4' = (S1) of agentS1 (proved t <= 1/sqrt2)
mx = 0; mxg = -9
for m, d in [(2, 2), (3, 2), (2, 3)]:
    for _ in range(80):
        p = randstate(d**m, rng); c0 = randstate(d**m, rng); c1 = unit(c0 + 10**rng.uniform(-2, 0.5)*randstate(d**m, rng))
        for t in [0.5, 0.6, 2/3, SQ2]:
            q = QX(p, p, c0, c1, m, d, t)
            mx = max(mx, abs(q['Bodd'])); mxg = max(mxg, q['gapS4p'])
rep('S4half', mxg, "half-spectator phi0=phi1: max S4' gap (= (S1) gap; B_odd = 0 exactly, max |B_odd| = %.1e)" % mx)
# 4e: t <= 1/2: S4' <= Prop S (agentO1)
mx = -9
for m, d in [(2, 2), (3, 2), (2, 3)]:
    for v in families(m, d, 60, rng):
        for t in [0.2, 0.3, 0.4, 0.5]:
            q = QX(*v, m, d, t)
            propS = q['sqpi0'] + q['s00']/(2*t)
            xs = q['Beven'] - (2*t-1)*q['Bodd'] + (1-t)/t*q['s00']
            mx = max(mx, propS - xs - 0*1, q['gapS4p'])   # need propS <= xs and S4'gap <= 0
rep('S4low', mx, "t <= 1/2: max( PropS bound - S4' rhs , S4' gap ) <= 0")

# ---------------------------------------------------------------- 5. exact threshold family at m = 2
def thr_gap(t, eps):
    p = ket('00'); c = unit([1, 0, 0, eps])
    return Q(p, p, c, c, 2, 2, t)['gap']
def thr_closed(t, eps):
    e = (2*t+t*t)*eps**2/(1+eps**2); B = np.sqrt(1 - eps**2/(1+eps**2)**2)
    return t - t*B - (1-t)*e
mx = 0
for t in TS:
    for eps in [1e-3, 1e-2, 0.1, 0.5, 1.0]:
        mx = max(mx, abs(thr_gap(t, eps) - thr_closed(t, eps)))
rep('THRcf', mx, 'closed form of the gap on phi0=phi1=|00>, chi0=chi1 ~ |00>+eps|11>')
ts = (np.sqrt(7)-1)/2
rep('THR+', thr_gap(ts+1e-3, 1e-2), 'gap at t = t*+1e-3, eps = 1e-2 (> 0: violation)')
rep('THR-', thr_gap(ts-1e-3, 1e-2), 'gap at t = t*-1e-3, eps = 1e-2 (< 0)')
rep('THR1', thr_gap(1.0, 1.0), 'gap at t = 1, eps = 1 (= 1 - sqrt(3)/2 = %.6f)' % (1-np.sqrt(3)/2))
print(f"t* = (sqrt7-1)/2 = {ts:.7f}")

# F1-W at m = 3: phi0=phi1=|000>, chi0=chi1=W_3 ; gap t - sqrt(2/3) up to positive factor; S4' fails too
for t in (np.sqrt(2/3)-1e-3, np.sqrt(2/3)+1e-3, 0.82):
    q = QX(ket('000'), ket('000'), wst(3), wst(3), 3, 2, t)
    rep('THR3', q['gap'], 'F1-W m=3 (O1) gap at t=%.5f (sqrt(2/3)=%.5f); S4p gap %.2e' % (t, np.sqrt(2/3), q['gapS4p']))

# ---------------------------------------------------------------- 6. refutations
# C3 at m = 1 split: phi0=chi0=|0>, phi1=chi1=|1>
for t in (2/3, SQ2):
    q = QX(ket('0'), ket('1'), ket('0'), ket('1'), 1, 2, t)
    rep('REF-C3', q['gapC3'], 'C3 (Thm3 bound + |c| in O1) at m=1 split, t=%.4f; exact t(t-1/2) = %.4f' % (t, t*(t-.5)))
v = list(np.load(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'best_S4c_free_m2_d2_t0.6667.npy')))
q = QX(*v, 2, 2, 2/3)
rep('REF-S4c', q['gapS4c'], "S4c (sqrt(piU0 piV0) -> |<A0|Pi_0|A1>| in S4'), m=2, t=2/3 (saved point); S4' gap there %.3f" % q['gapS4p'])
for f, m, t in [('best_S4t_free_m3_d2_t0.6667.npy', 3, 2/3), ('best_S4t_free_m3_d2_t0.7071.npy', 3, 1/np.sqrt(2))]:
    v = list(np.load(os.path.join(os.path.dirname(os.path.abspath(__file__)), f)))
    q = QX(*v, m, 2, t); b = brute(*v, m, 2, t)
    rep('REF-S4t', q['gapS4t'], "S4t (signed budget sum_E (-t)^|E| sqrt(piU piV)) at %s; S4' gap %.3f, O1 gap %.3f (brute %.3f)" % (f, q['gapS4p'], q['gap'], b['gap']))
open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'chk_o1m2.out'), 'w').write('\n'.join(out)+'\n')
