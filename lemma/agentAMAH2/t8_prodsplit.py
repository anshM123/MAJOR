# Product anchors u0=a(x)a', v0=b(x)b' at n=2. Theorem-1-style Hoelder split of the FD sectors:
#   Z_A = t g(x)w', Z_B = t w(x)g', Z_AB = t^2 g(x)g',  w=|b><a|, g=|e><beta| - c P3
# T1 := sum over rank-one / projector pieces of |coef| sqrt(<f|S|f><g|R|g>)  (>= FD LHS >= AMAH LHS)
# Question: is T1 <= RHS ?  (if not, the naive split is dead)
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentAMAH2")
import numpy as np, torch
from core import *
t=float(eval(sys.argv[1])); r=int(sys.argv[2]); starts=int(sys.argv[3]); rng=np.random.default_rng(int(sys.argv[4]))
c1=float(sys.argv[5]); c2=float(sys.argv[6])
w3=torch.tensor([t,t,t*t]); D=9
def site(c):
    a=torch.tensor([1,0,0],dtype=CD); b=torch.tensor([c,np.sqrt(1-c*c),0],dtype=CD)
    s=np.sqrt(1-c*c); e=(b-c*a)/s; be=(a-c*b)/s; P3=torch.diag(torch.tensor([0,0,1],dtype=CD))
    return a,b,e,be,P3,s
a,b,e,be,P3,s1=site(c1); a2,b2,e2,be2,P32,s2=site(c2)
def k(x,y): return torch.kron(x,y)
def proj(v): return torch.outer(v,v.conj())
def parts(x):
    G=torch.complex(x[:D*r],x[D*r:2*D*r]).reshape(D,r); H=torch.complex(x[2*D*r:3*D*r],x[3*D*r:4*D*r]).reshape(D,r)
    G=G/torch.linalg.norm(G); H=H/torch.linalg.norm(H); R=G@G.conj().T; S=H@H.conj().T
    q=lambda M,v: torch.vdot(v,M@v).real
    tq=lambda M,P: torch.trace(M@P).real
    sq=lambda x: torch.sqrt(torch.clamp(x,min=0)+1e-30)
    T1 = t*( sq(q(S,k(e,b2))*q(R,k(be,a2))) + c1*sq(tq(S,k(P3,proj(b2)))*tq(R,k(P3,proj(a2)))) ) \
       + t*( sq(q(S,k(b,e2))*q(R,k(a,be2))) + c2*sq(tq(S,k(proj(b),P32))*tq(R,k(proj(a),P32))) ) \
       + t*t*( sq(q(S,k(e,e2))*q(R,k(be,be2))) + c2*sq(tq(S,k(proj(e),P32))*tq(R,k(proj(be),P32)))
              + c1*sq(tq(S,k(P3,proj(e2)))*tq(R,k(P3,proj(be2)))) + c1*c2*sq(tq(S,k(P3,P32))*tq(R,k(P3,P32))) )
    u0=k(a,a2); v0=k(b,b2)
    A=torch.trace(R).real-q(R,u0); B=torch.trace(S).real-q(S,v0)
    Us=torch.stack([G[:,j].reshape(3,3) for j in range(r)]); Vs=torch.stack([H[:,j].reshape(3,3) for j in range(r)])
    e0=(w3*Evec(u0.reshape(3,3)[None],v0.reshape(3,3)[None])).sum(); E1=(w3*Evec(Us,Vs)).sum()
    rhs=t*sq(A*B)+sq(e0*E1)
    lhs=sum((w3*sabs(zeta(u0.reshape(3,3),Us[j],v0.reshape(3,3),Vs[j]))).sum() for j in range(r))
    return T1,rhs,lhs
def f(x):
    T1,rhs,_=parts(x); return (rhs-T1)/rhs
best=9
for st in range(starts):
    val,x=minimize(f,rng.standard_normal(4*D*r),iters=400); 
    if val<best: best=val; bx=x
T1,rhs,lhs=parts(bx)
print('c=(%.2f,%.2f) t=%s r=%d: min (RHS-T1)/RHS = %.4f  [T1 %.4f RHS %.4f true AMAH lhs %.4f]'%(c1,c2,sys.argv[1],r,best,T1,rhs,lhs))
