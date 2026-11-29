"""Which families of valid (tight-at-N*) law-of-N functionals imply M_k at x?  LP: is -x^n in cone(F) + R1 ?
Families: T = tails 1[n>=m]; E = EP_k functional -(-1/2)^n; B_j = -g_j, g_j(n) = sum_i C(n,i)C(k-n,j-i)(-1/2)^i
(Agent M's b_j >= 0)."""
import numpy as np
from math import comb
from scipy.optimize import linprog
def fam(k):
    n=np.arange(k+1)
    F={}
    for m in range(1,k+1): F[f"T{m}"]=(n>=m).astype(float)
    F["E"]=-(-0.5)**n
    for j in range(1,k):
        F[f"B{j}"]=-np.array([sum(comb(a,i)*comb(k-a,j-i)*(-0.5)**i for i in range(j+1)) for a in n])
    return F
def inside(target,gens):
    # target = c0*1 + sum c_i g_i, c_i>=0, c0 free
    A=np.column_stack([np.ones_like(target)]+gens); bounds=[(None,None)]+[(0,None)]*len(gens)
    r=linprog(np.zeros(A.shape[1]),A_eq=A,b_eq=target,bounds=bounds,method='highs')
    return r.status==0
for k in (2,3,4,5,6):
    F=fam(k); n=np.arange(k+1)
    sets={"T":[f"T{m}" for m in range(1,k+1)], "T+E":[f"T{m}" for m in range(1,k+1)]+["E"],
          "B+E":[f"B{j}" for j in range(1,k)]+["E"], "T+E+B1":[f"T{m}" for m in range(1,k+1)]+["E","B1"],
          "T+E+B_{k-1}":[f"T{m}" for m in range(1,k+1)]+["E",f"B{k-1}"] if k>1 else []}
    print(f"k={k}")
    for name,S in sets.items():
        ok=[x for x in np.linspace(-0.5,1,31) if inside(-(x**n),[F[s] for s in S])]
        print(f"   {name:12s}: -x^n in cone for x in {('['+f'{min(ok):.2f},{max(ok):.2f}'+'] ('+str(len(ok))+'/31 grid pts)') if ok else 'none'}")
print("--- minimal sets of B_j added to T+E that give all x in [-1/2,1] ---")
import itertools
for k in (3,4,5,6,7):
    F=fam(k); n=np.arange(k+1); xs=np.linspace(-0.5,1,61)
    base=[F[f"T{m}"] for m in range(1,k+1)]+[F["E"]]
    found=[]
    for r in range(0,k):
        for Sj in itertools.combinations(range(1,k),r):
            if any(set(f)<=set(Sj) for f in found): continue
            if all(inside(-(x**n),base+[F[f"B{j}"] for j in Sj]) for x in xs): found.append(Sj)
    print(f"k={k}: minimal B-sets: {found}")
