# relaxed geometric form of sharp HEL (2-letter):
# a^2+A^2+B^2+C^2 + t||sX1-g(X2+X3)-sX4||^2 + 2*max(0,Re<X1,X4>-AB) >= (a+t*theta)^2/(1+t s^2),
# theta=||s^2 X1 - s g (X2+X3) + g^2 X4||, norms a,A,B,C of X1..X4 (any vectors in C^4)
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentOVL")
import numpy as np, torch
from aht import minimize
torch.set_default_dtype(torch.float64)
t=2/3
gs=[float(x) for x in sys.argv[1].split(',')]; starts=int(sys.argv[2]); useH=int(sys.argv[3])
rng=np.random.default_rng(4)
def f(p,g):
    s=np.sqrt(1-g*g)
    X=torch.complex(p[:16],p[16:]).reshape(4,4)
    X=X/torch.linalg.norm(X)
    n=[torch.linalg.vector_norm(X[i]) for i in range(4)]
    a,A,B,C=n
    th=torch.linalg.vector_norm(s*s*X[0]-s*g*(X[1]+X[2])+g*g*X[3])
    lhs=a*a+A*A+B*B+C*C+t*torch.linalg.vector_norm(s*X[0]-g*(X[1]+X[2])-s*X[3])**2
    if useH: lhs=lhs+2*torch.clamp(torch.vdot(X[0],X[3]).real-A*B,min=0)
    rhs=(a+t*th)**2/(1+t*s*s)
    return (lhs-rhs)/(lhs+rhs)
for g in gs:
    best=9
    for st in range(starts):
        val,x=minimize(lambda p: f(p,g),rng.standard_normal(32),iters=300)
        best=min(best,val)
    print('GEO useH',useH,'g',g,'min rel slack %.3e'%best,flush=True)
