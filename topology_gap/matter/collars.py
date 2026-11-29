"""Task 1(c)/2: comparison-geometry collision radius for K in [-1,0).
Model facts (hyperbolic Fermi coords around a geodesic segment, metric dy^2+cosh^2 y dx^2):
 true metric dy^2+G^2dx^2 with G<=cosh y (K>=-1)  =>  true dist <= model dist of same coords.
 D_hyp(s,t,d): cosh D = cosh s cosh t cosh d - sinh s sinh t  (same-side Saccheri/Lambert distance)
 collar lemma for K in [-1,0]: dist(a,b) >= w(a) = arsinh(1/sinh(a/2)).
"""
import numpy as np
from scipy.optimize import brentq
from numpy import sinh,cosh,arcsinh as ash,arccosh as ach,tanh
D=lambda s,t,d: ach(np.maximum(1.0,cosh(s)*cosh(t)*cosh(d)-sinh(s)*sinh(t)))
w=lambda a: ash(1/sinh(a/2))
# --- surgery claim in (c): t=5/8, d<1/2
s=5/8; d=0.5
print("Saccheri D(5/8,5/8,1/2) =",D(s,s,d)," Fermi crude d cosh s =",d*cosh(s))
print("saving 4s-2D =",4*s-2*D(s,s,d)," (needs > J_ij, J_ij<=1);  crude:",4*s-2*d*cosh(s))
print("collar w(5/4) =",w(1.25)," (>1/2, covers cuffs shorter than 2t)")
# check model formula vs direct geodesic integration in Fermi coordinates (sanity)
def model_dist(p,q):
    (x1,y1),(x2,y2)=p,q
    return ach(cosh(y1)*cosh(y2)*cosh(x1-x2)-sinh(y1)*sinh(y2))
# points (x=0,y=s) on a~, (x=d,y=t) on b~ in Fermi coords around the common perpendicular (y along a,b)
print("model check:",model_dist((0,0.3),(0.7,0.9)),D(0.3,0.9,0.7))
# --- joining case: contradiction iff max_{s<=a/2,t<=b/2} s+t-D(s,t,d) > J/2 ; max at s=a/2,t=b/2
def d_join(a,b,J=0.0):
    f=lambda d: a/2+b/2-D(a/2,b/2,d)-J/2
    if f(1e-9)<=0: return 0.0
    return brentq(f,1e-9,30)
# closed form check: a=b, J=0: sinh(d/2)=tanh(a/2)
print("a=b=3: d_join",d_join(3,3)," 2 ash(tanh(1.5))",2*ash(tanh(1.5)))
def r_join(M,J=0.0,n=120):
    best=np.inf
    A=np.linspace(1e-2,M,n)
    for a in A:
        for b in A[A>=a]:
            dd=max(d_join(a,b,J),w(a),w(b))
            best=min(best,dd)
    return best/2
# --- returning case: arc from c to itself splitting c into u, c-u; J=0 (singleton minimality)
g=lambda s,d: 2*s-2*ash(sinh(d/2)*cosh(s))
def d_ret(c,n=201):
    # smallest d consistent: exists u with g(u/2)+g((c-u)/2) <= 0 ; feasibility monotone in d
    U=np.linspace(0,c,n)
    feas=lambda d: np.min(g(U/2,d)+g((c-U)/2,d))<=0
    lo,hi=1e-9,50.0
    if feas(lo): return 0.0
    for _ in range(80):
        m=(lo+hi)/2
        if feas(m): hi=m
        else: lo=m
    return hi
def r_ret(M,n=200):
    C=np.linspace(1e-3,M,n)
    return min(max(d_ret(c),w(c)) for c in C)/2
if __name__=="__main__":
    print("\n M   r_join(J=0) r_join(J=1) r_ret   vacuum r_M=ash(coth(M/2))  sinh r*: ")
    for M in [1,2,4,8,16,40]:
        rj0=r_join(M); rj1=r_join(M,1.0); rr=r_ret(M); rs=min(rj0,rr)
        print(f"{M:4} {rj0:.4f} {rj1:.4f} {rr:.4f}   {ash(1/tanh(M/2)):.4f}   r*={rs:.4f} sinh={sinh(rs):.4f}")
    print("limit M->inf joining a=b: 2ash(1)=",2*ash(1.0),"; returning u->0 limit r>=log(3)/2=",np.log(3)/2)
# check: hyperbolic half-range X(d) of geodesic tangent to equidistant y=d (Fermi coords about a~)
from scipy.integrate import quad
for dd in [0.2,0.7,1.5]:
    # dx/dy = cot(theta)/cosh y with cos(theta)=cosh d/cosh y ; substitute y=d+v^2 to tame endpoint
    f=lambda v: 2*v*(np.cosh(dd)/np.cosh(dd+v*v))/np.sqrt(1-(np.cosh(dd)/np.cosh(dd+v*v))**2)/np.cosh(dd+v*v) if v>0 else 2/np.sqrt(2*np.tanh(dd))/np.cosh(dd)
    X=quad(f,0,8,limit=200)[0]
    print(f"d={dd}: X={X:.6f}, arsinh(1/sinh d)={ash(1/sinh(dd)):.6f}")
