import numpy as np, sys, itertools
from ycore import *; from anchors import *; from symsdp import *; from advsym import *
fam = sys.argv[1]; seed = int(sys.argv[2]); outer = int(sys.argv[3]) if len(sys.argv) > 3 else 40
rng = np.random.default_rng(seed)
logf = open('log_adv_%s_%d%s.txt' % (fam, seed, '_lp' if len(sys.argv) > 4 else ''), 'w')
def log(s): print(s, flush=True); logf.write(s + '\n'); logf.flush()
if fam == 'k2schmidt':
    S = Setup(2); basis = np.stack([word('00').real, word('11').real, word('22').real], 1)
    th0 = np.abs(rng.normal(size=3))
elif fam == 'sym3':
    S = Setup(3)
    combos = list(itertools.combinations_with_replacement(range(3), 3))
    cols = []
    for c in combos:
        v = sum(word(''.join(map(str, p))) for p in set(itertools.permutations(c))).real
        cols.append(v/np.linalg.norm(v))
    basis = np.stack(cols, 1); th0 = rng.normal(size=len(cols))
elif fam == 'wghz':   # support {100,010,001,222} + {000, 111}: W-plus-GHZ-type sparse family (Xiong 6.3 family)
    S = Setup(3); ws = ['100', '010', '001', '222', '000']
    basis = np.stack([word(w).real for w in ws], 1); th0 = np.abs(rng.normal(size=len(ws)))
elif fam == 'sparse4':  # support on 4 random words (big torus)
    S = Setup(3); ws = [''.join(map(str, rng.integers(0, 3, 3))) for _ in range(4)]
    basis = np.stack([word(w).real for w in ws], 1); th0 = rng.normal(size=len(ws))
log('family %s basis words/cols %d' % (fam, basis.shape[1]))
a0 = basis @ th0
if fam == 'sym3':
    W = word_list(3); idx = {w: i for i, w in enumerate(W)}
    perms = [np.array([idx[tuple(w[s[r]] for r in range(3))] for w in W]) for s in itertools.permutations(range(3))]
    charges = np.zeros((27, 0), int)
else:
    perms, charges = stabiliser(a0.astype(complex), S.k)
lp = float(sys.argv[4]) if len(sys.argv) > 4 else None
inn = int(sys.argv[5]) if len(sys.argv) > 5 else 40
eta = float(sys.argv[6]) if len(sys.argv) > 6 else 0.3
hist = run(S, basis, th0, perms, charges, outer=outer, tag=fam, log=log, lowpen=lp, inner_it=inn, eta=eta)
tb = min(h[0] for h in hist); i = int(np.argmin([h[0] for h in hist]))
log('MIN t3 lower bound seen %.6f at it %d theta %s' % (tb, i, np.round(hist[i][2], 4)))
np.save('adv_%s_%d%s.npy' % (fam, seed, '_lp' if len(sys.argv) > 4 else ''), np.array([np.concatenate([[h[0], h[1]], h[2]]) for h in hist]))
