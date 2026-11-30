# Explicit even-case extremal family at n=2 (all four singular vectors product):
#   x_k = a_k (x) b_k, y_k = a_k (x) d_k, a1=|0>, a2=|1>;  site 2 real qubit plane:
#   b1 = e(-D/2), d1 = e(-D/2+th1), b2 = e(D/2)... chosen so <b1,b2><d2,d1> = cos^2(D/2), D = th2-th1,
#   cos th1 = sqrt(3 eta), cos th2 = -sqrt(3 kappa), rho = sqrt(eta/kappa)  (Tr C = 0).
# Checks lambda_max(P) = Lam(eta,kappa) via the generic sector code (dlib), and the slice / H1 values.
import torch, math, numpy as np
from dlib import *
def e(t): return torch.tensor([math.cos(t),math.sin(t),0],dtype=CD)
def fam(eta,kap,embed_n=2):
    th1=math.acos(math.sqrt(3*eta)); th2=math.acos(-math.sqrt(3*kap)); D=th2-th1
    b1=e(0.); d1=e(th1); b2=e(-D/2+0.)  # placeholder, fixed below
    # want <b1,b2><d2,d1> = cos phi * cos(phi + th2 - th1) max: b2 = e(phi), d2 = e(phi+th2), phi=-D/2
    phi=-D/2; b2=e(phi); d2=e(phi+th2)
    a1=torch.tensor([1,0,0],dtype=CD); a2=torch.tensor([0,1,0],dtype=CD)
    x1=torch.kron(a1,b1); x2=torch.kron(a2,b2); y1=torch.kron(a1,d1); y2=torch.kron(a2,d2)
    rho=math.sqrt(eta/kap); s1=1/math.sqrt(1+rho**2); s2=rho*s1
    for _ in range(embed_n-2):   # traceless spectator |0><1| keeps the slice
        z=torch.tensor([1,0,0],dtype=CD); o=torch.tensor([0,1,0],dtype=CD)
        x1,x2,y1,y2=[torch.kron(v,w) for v,w in ((x1,z),(x2,z),(y1,o),(y2,o))]
    return s1*torch.outer(x1,y1.conj())+s2*torch.outer(x2,y2.conj())
def Lam(eta,kap):
    m3=(1+math.sqrt(eta*kap)+math.sqrt((1-3*eta)*(1-3*kap)))/2
    return ((2+eta+kap)+math.sqrt((eta-kap)**2+4*m3**2))/6
for eta,kap,n in [(0.0005,0.05,2),(0.0125,0.05,2),(0.0081,0.01,2),(0.003,0.3,2),(0.02,0.2,3),(0.1,0.1,2)]:
    C=fam(eta,kap,n); d=sector_data(C,n)
    Ct=C.reshape((3,)*(2*n)); sl=max((ptrace(Ct,J,n).abs()**2).sum().item() for r in range(2,n+1) for J in itertools.combinations(range(n),r))
    print('eta %.4f kap %.3f n %d | rho %.4f slice %.1e H1 %.5f H2 %.5f beta-check 1+b1=2-3h1-H1=%.6f | lmax %.6f Lam %.6f'%(
        eta,kap,n,d['rho'],sl,d['H1'],d['H2'],2-3*d['h'][1]-d['H1'],d['FO1'],Lam(eta,kap)))
