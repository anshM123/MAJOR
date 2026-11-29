"""k = 2 sanity scan: every two-copy anchor is LU-equivalent to s0|00>+s1|11>+s2|22> (Schmidt form);
the SDP is LU-covariant (Xiong Sec 2.1), so scanning the Schmidt chamber covers all anchors."""
import numpy as np, time
from ycore import *; from anchors import *; from symsdp import *
S = Setup(2)
pts = []
for w1 in np.linspace(0, 0.5, 6):
    for w2 in np.linspace(0, w1, max(1, int(round(w1/0.1))+1)):
        w0 = 1 - w1 - w2
        if w0 >= w1 - 1e-12: pts.append((w0, w1, w2))
pts += [(0.98, 0.01, 0.01), (0.9, 0.09, 0.01), (0.5, 0.49, 0.01), (0.34, 0.33, 0.33)]
for w in pts:
    s = np.sqrt(np.array(w)); a = ghz(2, s).real
    sf = SymFO(S, a)
    raw = sf.margins(sf.B0)
    t, Y = sf.solve(verbose=False, betas=(100, 300, 1000, 3000, 10000))
    print('w=(%.3f,%.3f,%.3f) raw=%s  t3>=%.6f margins=%s' % (w + (np.round(raw, 4), t, np.round(sf.margins(Y), 6))), flush=True)
