# Exact check: C = (x1 x2^T - x2 x1^T) sigma_y^{(x)3}, x1 = |000>+|111>, x2 = W (unnormalised), on qubits,
# embedded in qutrits and padded: C5 = C (x) |0><1| (x) |0><1| on (C^3)^{(x)5}.
import sympy as sp, itertools
from functools import reduce
def kron(*Ms): return reduce(lambda a,b: sp.kronecker_product(a,b), Ms)
I=sp.I
def ket3(bits, d=3):
    v=sp.zeros(d**len(bits),1); idx=0
    for b in bits: idx=idx*d+b
    v[idx]=1; return v
d=3
x1=ket3((0,0,0))+ket3((1,1,1)); x2=ket3((1,0,0))+ket3((0,1,0))+ket3((0,0,1))
sy=sp.Matrix([[0,-I,0],[I,0,0],[0,0,0]])   # sigma_y on the qubit span{0,1} of a qutrit
A=x1*x2.T-x2*x1.T
C3=A*kron(sy,sy,sy)
E=sp.zeros(3,3); E[0,1]=1
n=5
C=kron(C3,E,E)
D=3**n
def ptrace(M, J, n, d=3):
    # trace out sites in J
    keep=[i for i in range(n) if i not in J]
    dk=d**len(keep); out=sp.zeros(dk,dk)
    for r in range(D):
        rb=[(r//d**(n-1-i))%d for i in range(n)]
        for c in range(D):
            if M[r,c]==0: continue
            cb=[(c//d**(n-1-i))%d for i in range(n)]
            if all(rb[j]==cb[j] for j in J):
                ri=0; ci=0
                for i in keep: ri=ri*d+rb[i]; ci=ci*d+cb[i]
                out[ri,ci]+=M[r,c]
    return out
fro=lambda M: sp.nsimplify(sum(abs(z)**2 for z in M))
normC=fro(C)
S1=sum(fro(ptrace(C,[i],n)) for i in range(n))
S2=sum(fro(ptrace(C,list(J),n)) for J in itertools.combinations(range(n),2))
print("||C||^2 =",normC," S1 =",S1," pair-trace mass S2 =",S2," ratio S1/||C||^2 =",sp.nsimplify(S1/normC))
print("rank C =",C.rank())
# m = dim(ran C + ran C*)
print("m =", C.row_join(C.H).rank())
