import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from feats import *
rng=np.random.default_rng(9)
def exc(U,V): return feats(U,V)['exc']
mn=9;mnp=9
for it in range(300):
    U=rand_frame(rng); V=rand_frame(rng) if it%2 else [ (U[0]+0.3*rand_frame(rng)[0]), U[1]+0.3*rand_frame(rng)[1]]
    V=orthf(V)
    fu=feats(U,U); fv=feats(V,V); f=feats(U,V)
    mn=min(mn,f['exc']-0.5*(fu['exc']+fv['exc']))
    d=f['g']-0.5*(fu['g']+fv['g'])-(f['DU']-f['DV'])**2+(f['XU']-f['XV'])**2
    mnp=min(mnp,d.min())
print('min exc(UV)-mean(exc UU,exc VV): %.4f   per-site min %.4f'%(mn,mnp))
for nm,(U,V) in fams().items():
    print(nm, '%.4f'%(exc(U,V)-0.5*(exc(U,U)+exc(V,V))))
