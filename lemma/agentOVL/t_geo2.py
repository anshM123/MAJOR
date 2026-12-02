# relaxation with H_{n-1} constraints on ALL crossed frames in the c-letter plane (angle grid)
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentOVL")
import numpy as np, torch, itertools
from aht import minimize
torch.set_default_dtype(torch.float64)
t=2/3
gs=[float(x) for x in sys.argv[1].split(',')]; starts=int(sys.argv[2]); ng=int(sys.argv[3])
rng=np.random.default_rng(4)
angs=np.linspace(0,np.pi,ng,endpoint=False)
fr=[]
for p1,p2 in itertools.combinations(angs,2):
    for q1,q2 in itertools.combinations(angs,2):
        fr.append((p1,p2,q1,q2))
fr=np.array(fr)
def Xf(X,ph,ps):
    # f=(cos ph, sin ph) in basis (a,e); g=(cos ps, sin ps) in basis (b,q)
    c1=np.cos(ph); s1=np.sin(ph); c2=np.cos(ps); s2=np.sin(ps)
    return (c1*c2)[:,None]*X[0]+(c1*s2)[:,None]*X[1]+(s1*c2)[:,None]*X[2]+(s1*s2)[:,None]*X[3]
def f(p,g):
    s=np.sqrt(1-g*g)
    X=torch.complex(p[:16],p[16:]).reshape(4,4)
    X=X/torch.linalg.norm(X)
    a,A,B,C=[torch.linalg.vector_norm(X[i]) for i in range(4)]
    th=torch.linalg.vector_norm(s*s*X[0]-s*g*(X[1]+X[2])+g*g*X[3])
    lhs=a*a+A*A+B*B+C*C+t*torch.linalg.vector_norm(s*X[0]-g*(X[1]+X[2])-s*X[3])**2
    P1,P2,Q1,Q2=[torch.tensor(fr[:,i]) for i in range(4)]
    Xa=Xf(X,P1,Q2); Xb=Xf(X,P2,Q1); Xc=Xf(X,P1,Q1); Xd=Xf(X,P2,Q2)
    cross=(Xa.conj()*Xb).sum(1).abs()
    prodn=torch.linalg.vector_norm(Xc,dim=1)*torch.linalg.vector_norm(Xd,dim=1)
    det=torch.abs(torch.sin(P1-P2)*torch.sin(Q1-Q2))
    Wp=torch.clamp(((cross-prodn)/(t*det)).max(),min=0)
    lhs=lhs+2*t*Wp
    rhs=(a+t*th)**2/(1+t*s*s)
    return (lhs-rhs)/(lhs+rhs)
for g in gs:
    best=9
    for st in range(starts):
        val,x=minimize(lambda p: f(p,g),rng.standard_normal(32),iters=300)
        best=min(best,val)
    print('GEO2 ng',ng,'g',g,'min rel slack %.3e'%best,flush=True)
