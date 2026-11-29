import numpy as np, sys
from orbits4 import orbit_table
n = int(sys.argv[1])
M, codes, uniq, inv = orbit_table(n)
np.savez('orb4_n%d.npz' % n, codes=codes, uniq=uniq, inv=inv)
