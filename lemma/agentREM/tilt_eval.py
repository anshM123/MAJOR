import sys; sys.path.insert(0,'.')
from extra import *
n=3
print('theta  sin2  R/mu-1   SCI-1   EGS-1   NC-1   GSCI-1   DSCI-ratio  (slack/mu_n of each, best site)')
for th in [0.05,0.1,0.2,0.4,0.8,1.2,np.pi/2]:
    Y,Z=tilted(n,th); C=from_YZ(Y,Z)
    Rn=R(C,n).item(); m,per,_=min_contraction(C,n,starts=6)
    eg=max(x.item() for x in egs_ratios(C,n)); nc=max(x.real.item() for x in noclick_ratios(C,n))
    g=min(gsci_min(Y,Z,n,i,starts=3) for i in range(n))
    Dn,f2=Dk(Y,Z,n); dm=dsci_min(Y,Z,n,starts=2)
    print(f'{th:.2f} {np.sin(th)**2:.4f} {Rn/mu(n)-1:.5f} {Rn/(0.6*m)-1:.5f} {eg-1:.5f} {nc-1:.5f} {Rn/(0.6*g)-1:.5f}  D_n/|C|^2={(Dn/f2).item():.2e} minD={dm:.2e}')
