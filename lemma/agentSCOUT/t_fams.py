import sys; sys.path.insert(0, "/home/user/MAJOR/lemma/agentSCOUT")
from fams import *
for n in (2,3,4):
    for name, C in families(n).items():
        sv = np.linalg.svd(C, compute_uv=False)
        print(n, f"{name:28s} rank~{(sv>1e-9*sv[0]).sum()}  R/mu={ratio(C,n):.5f}")
