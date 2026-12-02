"""Small supplements to a1_os: qutrit-L sanity at d = 3 sites, and GHZ_3 (x)|0>_L vs 4-party GHZ."""
import numpy as np, sys, os, importlib.util
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'a1_os.py')).read()
cut = src.index('print("== [OS-adv]')
exec(src[:cut])           # reuse only my own helper definitions from a1_os.py
print("qutrit sites, qutrit L (3,3,3,3): max lambda_max =", "%.4f" % ascent([3,3,3,3], 8), "(agentMON advD: +0.444)")
g3 = np.zeros(8); g3[0] = g3[7] = 1/np.sqrt(2); v = np.kron(g3, [1, 0]).astype(complex)
print("GHZ_3 on sites (x) |0>_L: lambda_max = %.4f" % lmax(Mmap(np.outer(v, v.conj()), [2,2,2,2])))
g4 = np.zeros(16); g4[0] = g4[15] = 1/np.sqrt(2)
print("4-party GHZ (sites+L): lambda_max = %.2e" % lmax(Mmap(np.outer(g4, g4), [2,2,2,2])))
