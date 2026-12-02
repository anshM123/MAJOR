# PA-form conjecture: sum_T ((1+2t)^|T|-1) |<Pi_T u0v1, Pi_T u1v0>| <= t DU DV + sqrt(e0 e1), Pi_T = P_a^T P_s^{T^c}
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentCASEE")
from core import *
n=int(sys.argv[1]); starts=int(sys.argv[2]); th=sys.argv[3]; rng=np.random.default_rng(int(sys.argv[4])); D=3**n
# w_T from F-values: Pi_T = prod_{j in T} (I-F_j)/2 prod_{j notin T}(I+F_j)/2 ; <.|F_K|.> = Fvals
Ks,perms,Mb,sizes=setup(n)
W=np.zeros((len(Ks),len(Ks)))
for a,T in enumerate(Ks):
    for b,K in enumerate(Ks):
        # coefficient of F_K in prod_j (I + s_j F_j)/2, s_j=-1 if j in T else +1
        c=1.0
        for j in range(n):
            if K[j]: c*= (-1 if T[j] else 1)
        W[a,b]=c/2**n
W=torch.tensor(W,dtype=CD); cT=torch.tensor([(1+2*t)**s-1 for s in sizes.tolist()],dtype=torch.float64)
def f(x):
    u0=cvec(x[:2*D]);u1=cvec(x[2*D:4*D]);v0=cvec(x[4*D:6*D]);v1=cvec(x[6*D:])
    if th!='free':
        c=np.cos(float(th)); s=np.sin(float(th))
        u1=c*u0+s*unit(u1-torch.vdot(u0,u1)*u0); v1=c*v0+s*unit(v1-torch.vdot(v0,v1)*v0)
    w=W@Fvals(u0,v1,u1,v0,n)
    lhs=(cT*sabs(w)).sum()
    rhs,_=ah_rhs(u0,u1,v0,v1,n)
    return (rhs-lhs)/rhs
best=9
for s in range(starts):
    val,x=minimize(f,rng.standard_normal(8*D),iters=300); best=min(best,val)
print('PA n',n,'th',th,'min rel %.3e'%best)
