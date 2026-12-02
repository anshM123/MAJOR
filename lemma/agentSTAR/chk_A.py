import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(1, os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '../agentCCKW')))
import numpy as np
from slib import *
from vplaneA import VA
from vplane import Vplane
from roof import roof
from vproj import V3
rng = np.random.default_rng(3)
for f in sys.argv[1:]:
    P = np.load(f); P = P/np.linalg.norm(P); s = sigma(P); Cs = [conc(P, p) for p in PL]
    R, _ = roof(s, 3, rng=rng, starts=6)
    print(f, f'C_pi {np.round(Cs, 5)} sumC2 {sum(c*c for c in Cs):.6f} V_A {VA(s, Cs, rng, 10):.6f} V_plane {Vplane(s, rng, 8):.6f} V3 {V3(s, rng, 10):.6f} V(roof) {Tval(P)-R:.6f}', flush=True)
