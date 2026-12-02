import sys; sys.path.insert(0,'.')
from olib import *
from plp4 import build
from convlp import a_coeffs
from scipy.optimize import linprog
from fractions import Fraction
n=5
A=build(n)
mix=a_coeffs(n)[1:]; lb=np.array([1/min(2**m,2*2**(n-m)) for m in range(1,n+1)])
for extra in [None,[0,0,1,3,3,-30],[0,0,1,0,0,-30]]:
    Ae=A if extra is None else np.r_[A,[np.array(extra,float)]]
    for wn,w in [('T1',wT1),('MON',wMON)]:
        c=np.array([float(w(k,n,2)) for k in range(n+1)])
        sol=linprog(c,A_ub=np.r_[-Ae,-mix],b_ub=np.r_[np.zeros(len(Ae)),-lb],A_eq=[np.ones(n+1)],b_eq=[1],bounds=[(0,1)]*(n+1),method='highs')
        print(extra,wn,'min',round(sol.fun,6),'P*',[str(Fraction(x).limit_denominator(2000)) for x in sol.x])
