import numpy as np
from fractions import Fraction
from tklib import svd2,Bnorm2
from sectors import sector_report
from examples import ehat, word
n=4
e=[ehat(n,i,0,np.eye(3)[1]) for i in range(n)]; h=[ehat(n,i,1,np.eye(3)[0]) for i in range(n)]
g=word([2,2,2,2]); f=(word([2,1,1,1])+word([1,2,1,1])+word([1,1,2,1])+word([1,1,1,2]))/2
def rat(x): return str(Fraction(x).limit_denominator(5000))
def show(lab,X,Y):
    s,x1,y1,x2,y2=svd2(np.column_stack(X),np.column_stack(Y))
    SB=s[0]**2*Bnorm2(x1,y1,n)+s[1]**2*Bnorm2(x2,y2,n); r=sector_report(s,x1,y1,x2,y2,n,SB)
    H=r['Hk']; S=r['S']
    print(f"{lab}: S={rat(S)} S1/S={r['S1']/S:.4f} 2SB={rat(2*SB)} H1..H4={[rat(x) for x in H[1:]]} N=3H2+15H4={rat(r['N'])} kappa_N=2SB/N={2*SB/r['N']:.4f} 2SB+S/2-N={2*SB+S/2-r['N']:.4f} idD={r['idD']:.1e}")
z=(e[0]+e[1])/np.sqrt(2); a=(e[2]+e[3])/np.sqrt(2); b=(h[2]+h[3])/np.sqrt(2); v=-(h[0]+h[1])/np.sqrt(2)
for lam,mu in [(0,0),(0.5,0.5),(1,1)]:
    show(f"(b) sec1 pert lam={lam} mu={mu}",(z+lam*g,a),(b+mu*f,v))
u=np.ones(4)/2; w=np.array([1,2,3,-6])/np.sqrt(50)
ue=sum(u[i]*e[i] for i in range(4)); we=sum(w[i]*e[i] for i in range(4)); uh=sum(u[i]*h[i] for i in range(4)); wh=sum(w[i]*h[i] for i in range(4))
for lam,mu in [(0,0),(0.25,0.25),(0.5,0.5),(1,1),(1,0),(0,1),(2,2),(3,0.5),(0.5,3),(5,5)]:
    show(f"K4 lam={lam} mu={mu}",(ue+lam*g,-we),(wh+mu*f,uh))
