import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from feats import *
rng=np.random.default_rng(31)
mn1=9; mn2=9; mn3=9
cases=list(fams().values())+[(rand_frame(rng),rand_frame(rng)) for _ in range(300)]
for U,V in cases:
    f=feats(U,V)
    b1=4*np.abs(f['e2'])-2*np.sqrt(f['t']*f['tp'])
    mn1=min(mn1,(f['g']-b1).min())
    # summed bilinear chain vs FO# requirement
    S=4*abs(1.25*f['HUHV']+2*f['detN'])-2*np.sqrt(f['t'].sum()*f['tp'].sum())
    need=-2*f['DU']@f['DV']+6*f['XU']*f['XV']
    mn2=min(mn2,S-need)
    mn3=min(mn3,abs(f['e2'].sum()-(1.25*f['HUHV']+2*f['detN'])))
print('B1 per-site min slack %.4f ; summed B1-chain minus FO# RHS min %.4f ; identity check %.1e'%(mn1,mn2,mn3))
