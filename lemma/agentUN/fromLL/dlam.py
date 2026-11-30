# product-norm of R = sum_J lam_{|J|} F_J, local dim d. usage: n d lam2,lam3,...
import sys
from dtest import search
n=int(sys.argv[1]); d=int(sys.argv[2]); lam=[1.,-1.]+[float(t) for t in sys.argv[3].split(',')]
print('n',n,'d',d,'lam',lam,'max',search(n,d,lam),flush=True)
