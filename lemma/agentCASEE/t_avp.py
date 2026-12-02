# A-valued Ptolemy at c (AVP): sum_{S'} t^S' |C_S'| <= sqrt(W(u0,u1)W(v0,v1)) + sqrt(W(u0,v0)W(u1,v1)),
# C_S' = z_{S' u c}/t, W(x,y) = sum_{f<g} ||x_f y_g - x_g y_f||_H^2  (H = H_A).  Also variant with plain norm in the D-part.
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentCASEE")
from core import *
n=int(sys.argv[1]); starts=int(sys.argv[2]); var=sys.argv[3]; rng=np.random.default_rng(int(sys.argv[4])); D=3**n; nA=n-1; m=2**nA
def W(x,y,plain=False):
    X=peel(x,nA); Y=peel(y,nA); tot=0
    for f in range(3):
        for g in range(f+1,3):
            T=torch.kron(X[f],Y[g])-torch.kron(X[g],Y[f]); tot=tot+nrm2(T)
            if not plain and nA>0:
                tot=tot+(formA(X[f],Y[g],X[f],Y[g],nA)+formA(X[g],Y[f],X[g],Y[f],nA)-2*formA(X[f],Y[g],X[g],Y[f],nA).real).real
    return tot
def f(x):
    u0=cvec(x[:2*D]);u1=cvec(x[2*D:4*D]);v0=cvec(x[4*D:6*D]);v1=cvec(x[6*D:])
    zs=sectors(Fvals(u0,v1,u1,v0,n),n)
    lhs=sabs(zs[m:]).sum()/t
    if var=='H': rhs=torch.sqrt(W(u0,u1)*W(v0,v1)+1e-30)+torch.sqrt(W(u0,v0)*W(u1,v1)+1e-30)
    else: rhs=torch.sqrt(wed2(u0,u1)*wed2(v0,v1)+1e-30)+torch.sqrt(W(u0,v0)*W(u1,v1)+1e-30)
    return (rhs-lhs)/rhs
best=9
for s in range(starts):
    val,x=minimize(f,rng.standard_normal(8*D),iters=300); best=min(best,val)
print('AVP',var,'n',n,'min rel %.3e'%best)
