import sys; sys.path.insert(0,'.')
from olib import *
from plp import families
from scipy.optimize import linprog
from fractions import Fraction
n,d=int(sys.argv[1]),int(sys.argv[2]); w=wMON if (len(sys.argv)<4 or sys.argv[3]=='MON') else wT1
A,names,allT=families(n,d)
# symmetric dual: variables P_k (k=0..n), p_T = P_k/C(n,k)
S=np.zeros((2**n,n+1))
for i,T in enumerate(allT): S[i,len(T)]=1/math.comb(n,len(T))
As=A@S
# dedupe rows
As=np.unique(np.round(As,12),axis=0)
b=np.array([float(w(k,n,d)) for k in range(n+1)])  # target sum_k w(k) P_k
sol=linprog(b,A_ub=-As,b_ub=np.zeros(len(As)),A_eq=[np.ones(n+1)],b_eq=[1],bounds=[(0,1)]*(n+1),method='highs')
print('min',sol.fun); P=sol.x; print('P_k',np.round(P,6), [str(Fraction(x).limit_denominator(1000)) for x in P])
tight=[i for i in range(len(As)) if abs(As[i]@P)<1e-9]; print('tight rows',len(tight))
