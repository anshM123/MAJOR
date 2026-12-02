"""Symmetric LP: add 'measured' GS: after measuring s sites (2-design), GS_{n-s} on the branch:
   sum_k C(n-k,s)/C(n,s) (-1)^k C(k,2) P_k >= 0, s=0..n-3; also measured convexity (all Delta^2 b on branches)."""
import sys; sys.path.insert(0,'.')
from olib import *
from convlp import a_coeffs
from scipy.optimize import linprog
def measured_rows(n, base_rows_fn):
    rows=[]
    for s in range(0,n-2):
        nn=n-s
        for r in base_rows_fn(nn):   # r: coefficients over P'_k (k=0..nn) on branch
            row=np.zeros(n+1)
            for k in range(nn+1): row[k]+= r[k]*math.comb(n-k,s)/math.comb(n,s)
            rows.append(row)
    return rows
def gs_rows(nn): return [np.array([(-1)**k*math.comb(k,2) for k in range(nn+1)],float)]
def conv_rows(nn):
    A=a_coeffs(nn); B=A[::-1]; return [B[j+2]-2*B[j+1]+B[j] for j in range(nn-1)]
def run(n,d,w,fams):
    rows=[]
    if 'gs' in fams: rows+=measured_rows(n,gs_rows)
    if 'conv' in fams: rows+=measured_rows(n,conv_rows)
    A=a_coeffs(n)
    mix=[A[m] for m in range(1,n+1)]; lb=[1/min(d**m,2*d**(n-m)) for m in range(1,n+1)]
    Aub=np.r_[-np.array(rows),-np.array(mix)]; bub=np.r_[np.zeros(len(rows)),-np.array(lb)]
    c=np.array([float(w(k,n,d)) for k in range(n+1)])
    sol=linprog(c,A_ub=Aub,b_ub=bub,A_eq=[np.ones(n+1)],b_eq=[1],bounds=[(0,1)]*(n+1),method='highs')
    return sol.fun,sol.x
if __name__=='__main__':
    for n in range(5,9):
        for d in [2,3]:
            for wn,w in [('T1',wT1),('MON',wMON)]:
                v1,x1=run(n,d,w,['gs']); v2,x2=run(n,d,w,['gs','conv'])
                print(n,d,wn,f'measured-GS {v1:+.5f}   measured-GS+conv {v2:+.5f}  P*={np.round(x2,4)}',flush=True)
