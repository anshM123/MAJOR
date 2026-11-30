# SDP relaxation test of the (x)(I+eps_i F_i) certificate family for CP / SC.
# Variables: F_J (4x4 PSD Gram of f_J(L)=||Tr_J XLY^dag||^2), F_empty = I.
# Valid constraints: (sum_J eps^J F_J)^Gamma >= 0 for every eps in {+-1}^n  [= Xi_eps >= 0],
# slice: F_J v = 0 for |J|>=2, v = vec diag(s1,s2).
# Objective: min <v|G|v> (SC) or min lambda_min(G) (CP), G = sum_J (-1)^|J| F_J.
import cvxpy as cp, numpy as np, itertools, sys
n=int(sys.argv[1]); r=float(sys.argv[2])
subsets=[J for k in range(n+1) for J in itertools.combinations(range(n),k)]
F={J:(np.eye(4) if len(J)==0 else cp.Variable((4,4),hermitian=True)) for J in subsets}
def PT(M):  # partial transpose on second qubit index of 4x4 (kl),(k'l') -> (kl'),(k'l)
    rows=[]
    for k in range(2):
        for l in range(2):
            rows.append([M[2*k+lp,2*kp+l] for kp in range(2) for lp in range(2)])
    return cp.bmat(rows)
v=np.array([1,0,0,r])/np.sqrt(1+r*r)
cons=[]
for J in subsets:
    if len(J)>0: cons.append(F[J]>>0)
    if len(J)>=2: cons.append(F[J]@v==0)
for eps in itertools.product([1,-1],repeat=n):
    M=sum(np.prod([eps[i] for i in J])*F[J] for J in subsets)
    cons.append(PT(M)>>0)
G=sum((-1)**len(J)*F[J] for J in subsets)
obj=cp.Minimize(cp.real(v@G@v))
p=cp.Problem(obj,cons); p.solve(solver='CLARABEL')
print('n',n,'r',r,'min <v|G|v> (=2S-S1 normalised by S... here Q(C)/S) =',p.value)
t=cp.Variable(); p2=cp.Problem(cp.Minimize(t),cons+[G+t*np.eye(4)>>0]); p2.solve(solver='CLARABEL')
print('   min lambda_min(G) =',-p2.value)
