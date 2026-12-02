# sector quantities: g_xy = <P^{xy}(u0 v1), P^{xy}(u1 v0)>, E_xy^i, G_xy^U
import numpy as np
from pl import fs
# P^{xy} = (I +- F_A)(I +- F_B)/4 ; coefficients on (1, F_A, F_B, F_AB)
CO={'ss':np.array([1,1,1,1])/4,'sa':np.array([1,1,-1,-1])/4,'as':np.array([1,-1,1,-1])/4,'aa':np.array([1,-1,-1,1])/4}
def secx(X0,Y1,X1,Y0):  # <x0 y1|P|x1 y0>
    f=fs(X0,Y1,X1,Y0); return {k:f@c for k,c in CO.items()}
def allsec(U0,U1,V0,V1):
    g=secx(U0,V1,U1,V0)
    E0={k:v.real for k,v in secx(U0,V0,U0,V0).items()}
    E1={k:v.real for k,v in secx(U1,V1,U1,V1).items()}
    GU={k:v.real for k,v in secx(U0,U1,U0,U1).items()}
    GV={k:v.real for k,v in secx(V0,V1,V0,V1).items()}
    return g,E0,E1,GU,GV
def sq(a,b): return np.sqrt(max(a,0)*max(b,0))
