# Product anchors: after Pluecker at each crossed term, the D-part closes by Cauchy-Schwarz.
# Test whether the collected ENERGY pieces fit in sqrt(e0*E1) for various Pluecker orderings.
# mode 12: AB term site-1 first (site-1 wedge slices beta',e'; site-2 slices e,beta)
# mode 21: AB term site-2 first (site-2 slices beta,e ; site-1 slices e',beta')
# mode full: AB term via one two-site Pluecker: t^2 sqrt(1-c^2c'^2) ||u^v||_full
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentAMAH2")
import numpy as np, torch
from core import *
t=float(eval(sys.argv[1])); K=int(sys.argv[2]); starts=int(sys.argv[3]); rng=np.random.default_rng(int(sys.argv[4]))
c1=float(sys.argv[5]); c2=float(sys.argv[6]); mode=sys.argv[7]; COMB=len(sys.argv)>8
w3=torch.tensor([t,t,t*t])
def site(c):
    s=np.sqrt(1-c*c)
    a=torch.tensor([1,0,0],dtype=CD); e=torch.tensor([0,1,0],dtype=CD); f=torch.tensor([0,0,1],dtype=CD)
    b=c*a+s*e; be=s*a-c*e
    return a,e,f,b,be,s
a,e,f,b,be,s1=site(c1); a2,e2,f2,b2,be2,s2=site(c2)
def sl1(U,g): return U@g.conj()       # site-1 vector, site 2 sliced at g
def sl2(U,g): return U.T@g.conj()     # site-2 vector, site 1 sliced at g
def w2(x,y): return (torch.vdot(x,x).real*torch.vdot(y,y).real-torch.vdot(x,y).abs()**2)
def P(Us,Vs,fx,gx,fy,gy): return sum(w2(fx(U,gx),fy(V,gy)) for U in Us for V in Vs)
sq=lambda x: torch.sqrt(torch.clamp(x,min=0)+1e-30)
def parts(x):
    Us=[torch.complex(x[18*k:18*k+9],x[18*k+9:18*k+18]).reshape(3,3) for k in range(K)]
    o=18*K; Vs=[torch.complex(x[o+18*k:o+18*k+9],x[o+18*k+9:o+18*k+18]).reshape(3,3) for k in range(K)]
    nU=sq(sum((U.abs()**2).sum() for U in Us)); nV=sq(sum((V.abs()**2).sum() for V in Vs))
    Us=[U/nU for U in Us]; Vs=[V/nV for V in Vs]
    En = t*s1*sq(P(Us,Vs,sl1,a2,sl1,b2)) + t*s2*sq(P(Us,Vs,sl2,a,sl2,b)) \
       + t*t*c2*s1*sq(P(Us,Vs,sl1,f2,sl1,f2)) + t*t*c1*s2*sq(P(Us,Vs,sl2,f,sl2,f))
    if mode=='12': En=En+t*t*s1*sq(P(Us,Vs,sl1,be2,sl1,e2))+t*t*s2*sq(P(Us,Vs,sl2,e,sl2,be))
    if mode=='21': En=En+t*t*s2*sq(P(Us,Vs,sl2,be,sl2,e))+t*t*s1*sq(P(Us,Vs,sl1,e2,sl1,be2))
    if mode=='ie':
        def L12(U,V):
            x=U.reshape(-1); y=V.reshape(-1)
            return None
        # inclusion-exclusion: site-1 slices (e',beta'), site-2 slices (e,beta), plus s s' sqrt(E^12)
        En=En+t*t*s1*sq(P(Us,Vs,sl1,e2,sl1,be2))+t*t*s2*sq(P(Us,Vs,sl2,e,sl2,be))
        E12=Evec(torch.stack(Us),torch.stack(Vs))[2]
        En=En+t*t*s1*s2*sq(E12)
    if mode=='full':
        full=sum(w2(U.reshape(-1),V.reshape(-1)) for U in Us for V in Vs)
        En=En+t*t*np.sqrt(1-c1*c1*c2*c2)*sq(full)
    Ut=torch.stack(Us); Vt=torch.stack(Vs)
    u0=torch.outer(a,a2); v0=torch.outer(b,b2)
    e0=(w3*Evec(u0[None],v0[None])).sum(); E1=(w3*Evec(Ut,Vt)).sum()
    q=lambda U,g: torch.vdot(g,U.reshape(-1)).abs()**2
    def Rf(g): return sum(q(U,g) for U in Us)
    def Sf(g): return sum(q(V,g) for V in Vs)
    kr=torch.kron
    Dt = t*(sq(Rf(kr(e,a2))*Sf(kr(be,b2)))+c1*sq(Rf(kr(f,a2))*Sf(kr(f,b2)))+sq(Rf(kr(a,e2))*Sf(kr(b,be2)))+c2*sq(Rf(kr(a,f2))*Sf(kr(b,f2)))) \
       + t*t*(sq(Rf(kr(e,e2))*Sf(kr(be,be2)))+c2*sq(Rf(kr(e,f2))*Sf(kr(be,f2)))+c1*sq(Rf(kr(f,e2))*Sf(kr(f,be2)))+c1*c2*sq(Rf(kr(f,f2))*Sf(kr(f,f2))))
    A=1-Rf(kr(a,a2)); B=1-Sf(kr(b,b2))
    if COMB: return En+Dt, t*sq(A*B)+sq(e0*E1)
    return En, sq(e0*E1)
def obj(x):
    En,r=parts(x); return (r-En)/r
best=9
for st in range(starts):
    val,x=minimize(obj,rng.standard_normal(36*K),iters=400); best=min(best,val)
print('mode',mode,'c=(%.2f,%.2f) t=%s K=%d: min (sqrt(e0E1)-Energy)/sqrt(e0E1) = %.4f'%(c1,c2,sys.argv[1],K,best))
