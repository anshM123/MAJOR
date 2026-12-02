import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rslib import *
def Fj(psi,j):
    l=wootters_lams(rho_jL(psi,j)); return l.sum()**2, (l**2).sum()
rng=np.random.default_rng(5); w1=9; w2=9
for t in range(300):
    U=rand_frame(rng); V=rand_frame(rng)
    if t%3==0:
        V=[U[0]+0.2*(rng.standard_normal(8)+1j*rng.standard_normal(8)),U[1]+0.2*rng.standard_normal(8)]; Q,_=np.linalg.qr(np.stack(V,1)); V=[Q[:,0],Q[:,1]]
    pu=psi_of(*U); pv=psi_of(*V); DU,XU,_=comps(pu); DV,XV,_=comps(pv); s=0
    for j in range(3):
        g=gval_P(Pj(U,V,j)); fu,tu=Fj(pu,j); fv,tv=Fj(pv,j); b=2*np.sqrt(fu*fv)-4*np.sqrt(tu*tv)
        w1=min(w1,g-b); s+=b
    w2=min(w2,s+2*DU@DV-6*XU*XV)
print('GEOM per-site min',w1,'  summed FO# with GEOM min',w2)
