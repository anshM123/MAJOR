import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tri import *
rng = np.random.default_rng(0)
for f in ['../agentSTAR/twoout_counter.npy', '../agentSTAR/starA_counter.npy', '../agentSTAR/plane_counter.npy']:
    P = normP(np.load(f)); Ms = Mmats(P)
    hc = [hn(Ms, np.eye(3)[c]) for c in range(3)]
    # check vs plane concurrences: plane pi = {a,b} <-> vertex c not in pi
    pc = {2: conc(P, (0, 1)), 1: conc(P, (0, 2)), 0: conc(P, (1, 2))}
    print(os.path.basename(f), 'h(e_c)', np.round(hc, 6), 'planes^2', np.round([pc[c]**2 for c in range(3)], 6))
    E = rng.standard_normal((20000, 3)) + 1j*rng.standard_normal((20000, 3)); hv = np.array([hn(Ms, e) for e in E])
    print('   min h over 20000 random n:', hv.min(), ' frac zero:', np.mean(hv < 1e-12), ' max h', hv.max())
