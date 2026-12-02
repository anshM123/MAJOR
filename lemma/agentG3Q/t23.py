"""Exact abstract counterexample: Psi = Z Z^T, Z = [s^{(x)3}, three all-triplet vectors] -> total -24."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'t2.py')).read().split('# check against physical')[0])
Z = np.array([B[(0,0,0)], B[(1,1,1)], B[(2,2,2)], B[(3,3,3)]]).T
print('abstract example total =', total_from_Psi(Z @ Z.T)[0])
