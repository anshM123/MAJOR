"""Single-excitation anchors p = sum_t w_t |1>_t (x) |0...> (every vector of a single-excitation range plane is LU
equivalent to one of these), where the repo's (Wu-Zou / Mishra-Senthilkumar) anchor condition T_p <= I, i.e. raw
W - Q_p >= 0, fails for >= 3 nonzero weights.  Test Xiong's repaired completions: strong (t3) and ordinary,
and perturbations p + eps |2...2> (closedness of the completable set gives the eps -> 0 limit)."""
import numpy as np, sys, time
from ycore import *; from anchors import *; from chargefo import *
k = int(sys.argv[1]); wl = [tuple(float(x) for x in s.split(':')) for s in sys.argv[2].split(',')]
epss = [float(x) for x in sys.argv[3].split(',')]; modes = sys.argv[4].split(',') if len(sys.argv) > 4 else ['strong']
logf = open('log_se_k%d.txt' % k, 'a')
def log(s): print(s, flush=True); logf.write(s + '\n'); logf.flush()
S = Setup(k)
for w in wl:
    p = sum(w[t]*word(''.join('1' if r == t else '0' for r in range(k))) for t in range(k)).real
    for eps in epss:
        a = p + eps*word('2'*k).real; a = a/np.linalg.norm(a)
        for mode in modes:
            t0 = time.time()
            cf = ChargeFO(S, a, mode=mode)
            raw = cf.margins(cf.B0)
            t, Y = cf.solve(betas=(100, 300, 1000, 3000, 10000), maxiter=300, verbose=False)
            log('k=%d w=%s eps=%g mode=%s raw(up,%s J)=%s  t3>=%.6f margins=%s  (%.0fs)' % (k, w, eps, mode,
                'lo,' if mode == 'strong' else '', np.round(raw, 5), t, np.round(cf.margins(Y), 6), time.time()-t0))
