import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from feats import *
rng=np.random.default_rng(21)
mn={'LM':9,'MID':9,'MIDsq':9}
for it in range(400):
    U=rand_frame(rng); V=rand_frame(rng) if it%2 else orthf([U[0]+0.4*rand_frame(rng)[0],U[1]+0.4*rand_frame(rng)[1]])
    fu=feats(U,U); fv=feats(V,V); f=feats(U,V)
    base=f['g']-0.5*(fu['g']+fv['g'])
    mn['LM']=min(mn['LM'],(base-np.abs(f['t']-f['tp'])).min())
    mn['MID']=min(mn['MID'],(base-(f['DU']-f['DV'])**2+(f['XU']-f['XV'])**2).min())
    mn['MIDsq']=min(mn['MIDsq'],(base-(np.sqrt(f['t'])-np.sqrt(f['tp']))**2).min())
print({k:round(v,5) for k,v in mn.items()})
for nm,(U,V) in fams().items():
    fu=feats(U,U); fv=feats(V,V); f=feats(U,V); base=f['g']-0.5*(fu['g']+fv['g'])
    print('%-12s'%nm, np.round(base,4), ' |t-t\'|',np.round(np.abs(f['t']-f['tp']),4), ' Mink',np.round((f['DU']-f['DV'])**2-(f['XU']-f['XV'])**2,4))
