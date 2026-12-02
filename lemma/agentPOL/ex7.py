import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from feats import *
rng=np.random.default_rng(12)
def supR(t,tp,xm,xpm,n=60):
    X=np.linspace(0,xm,n)[:,None]; Xp=np.linspace(0,xpm,n)[None,:]
    R=(np.sqrt(np.clip(t-X**2,0,None))-np.sqrt(np.clip(tp-Xp**2,0,None)))**2-(X-Xp)**2; return R.max()
mn=9; worst=None
cases=list(fams().values())+[None]*300
for c in cases:
    U,V=c if c is not None else (rand_frame(rng),rand_frame(rng))
    fu=feats(U,U); fv=feats(V,V); f=feats(U,V); base=f['g']-0.5*(fu['g']+fv['g'])
    for j in range(3):
        s=supR(f['t'][j],f['tp'][j],0.5*np.sqrt(f['F'][j]),0.5*np.sqrt(f['Fp'][j]))
        if base[j]-s<mn: mn=base[j]-s; worst=(base[j],s,f['t'][j],f['tp'][j],f['F'][j],f['Fp'][j])
print('LM2 min slack %.4f'%mn, np.round(worst,4))
