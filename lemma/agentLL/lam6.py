from lamtest import run
import sys
n=int(sys.argv[1]); lam=[1.]+[2*(-.5)**k for k in range(1,n+1)]
print(n,'geo',run(n,lam,starts=int(sys.argv[2]),seed=int(sys.argv[3])),flush=True)
