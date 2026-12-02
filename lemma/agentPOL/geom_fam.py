import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from feats import *
rng=np.random.default_rng(41); mn=9
for nm,(U,V) in fams().items():
    for a,b in [(U,V),(V,U)]:
        f=feats(a,b); s=f['g']-(2*np.sqrt(f['F']*f['Fp'])-4*np.sqrt(f['t']*f['tp'])); mn=min(mn,s.min())
    print('%-12s GEOM slack per site'%nm,np.round(s,4))
for it in range(500):
    f=feats(rand_frame(rng),rand_frame(rng)); mn=min(mn,(f['g']-(2*np.sqrt(f['F']*f['Fp'])-4*np.sqrt(f['t']*f['tp']))).min())
print('GEOM min slack (families + 500 random pairs) %.3e'%mn)
