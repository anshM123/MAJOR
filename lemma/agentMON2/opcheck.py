"""NUMERICAL block-positivity checks (L-BFGS over pure phi, chi + seesaw polish):
  (a) operator star (Conj M, -M form) at d = 4 (proved for all d; adversarial sanity check)
  (b) qubit GS operator gauge M_n(phi) = C(n,2)/2 (phi_L + phi_[n]) + 2 sum_{|R|=n-2} phi_R - sum_{|Q|=2} phi_{QL} - (n-1) sum_{|R|=n-1} phi_R
      at d = 2, n = 3, 4, 5 and at d = 3, n = 3 (fails)."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import math
from bpcheck import check
def gMn(n):
    g=[[0.0,0.0] for _ in range(n+1)]
    g[0][1]+=math.comb(n,2)/2; g[n][0]+=math.comb(n,2)/2; g[n-2][0]+=2; g[2][1]+=-1; g[n-1][0]+=-(n-1)
    return g
if __name__=='__main__':
    which=sys.argv[1]
    if which=='star4': print('[OPC-a] -M (operator star) d=4 n=3: min B =',check(3,4,[[0,3],[1,-2],[0,0],[0,0]],starts=10),flush=True)
    if which=='gs':
        for n,d,st in [(3,2,30),(4,2,30),(5,2,16),(3,3,20)]:
            print(f'[OPC-b] M_{n} qubit-GS gauge, d={d}: min B =',check(n,d,gMn(n),starts=st),flush=True)
