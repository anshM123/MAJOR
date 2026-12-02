"""min over rank-2 PSD C on (C^d)^n of sum_k a_k P_k / sum_{k>=1} P_k  (a given as comma list or keyword)."""
import sys; sys.path.insert(0,'.')
from advgs import run
import math
from fractions import Fraction as Fr
T=Fr(2,3); LAM=1+2*T
def c1(k): return (-1)**k*(LAM**k-1)+(2*T if k%2 else 0)
def H(m,n): return [(-1)**(k-m)*math.comb(k,m) for k in range(n+1)]
if __name__=='__main__':
    n,d=int(sys.argv[1]),int(sys.argv[2]); spec=sys.argv[3]; starts=int(sys.argv[4]) if len(sys.argv)>4 else 12
    if spec=='T1-GS':
        a=[float(c1(k)-4*(T+T**2)*(-1)**k*math.comb(k,2)) for k in range(n+1)]
    elif spec.startswith('H'):
        a=[float(x) for x in H(int(spec[1:]),n)]
    else:
        a=[float(Fr(x)) for x in spec.split(',')]
    v,x=run(n,d,a,starts=starts)
    print(f'n={n} d={d} spec={spec} a={[round(z,4) for z in a]} min={v:.4e}',flush=True)
