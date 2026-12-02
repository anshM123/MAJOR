import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from linlib import *
import lib
B = basis(3); rng = np.random.default_rng(4)
for _ in range(3):
    U, V = lib.rand_frame(rng); print(F(product_psi(U,V), B, 3).item(), lib.G3(U,V))
B2 = basis(2)
