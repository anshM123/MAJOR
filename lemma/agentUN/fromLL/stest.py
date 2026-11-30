# product-norm of Gamma_s = (1/s) (x)(I - s F_i) - (1/s - 1) I : lam_k = (-s)^k / s (k>=1), lam_0 = 1
import sys
from lamtest import run
n=int(sys.argv[1]); 
for s in [float(t) for t in sys.argv[2].split(',')]:
    lam=[1.]+[(-s)**k/s for k in range(1,n+1)]
    print(n,'s',s,'lam',[round(l,4) for l in lam],'max',run(n,lam,starts=6),flush=True)
