import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from feats import *
rng=np.random.default_rng(5)
np.set_printoptions(precision=4,suppress=True)
def report(name,U,V):
    f=feats(U,V); best=(f['g']+1+4*f['DU']*f['DV']-f['cU']*f['cV'])/2
    G1=np.sqrt(f['F']*f['Fp'])
    tgt=1.5+f['DU']@f['DV']-1.5*f['cU']*f['cV']+0.75*f['hU']*f['hV']
    print('%-12s exc %.4f | Gbest'%(name,f['exc']),best,' sqrtFF',G1,' sumGbest-tgt %.4f  sum sqrtFF - tgt %.4f'%(best.sum()-tgt,G1.sum()-tgt))
for nm,(U,V) in fam_list().items(): report(nm,U,V)
mn=[9,9,9]
for it in range(300):
    U=rand_frame(rng); V=rand_frame(rng); f=feats(U,V)
    best=(f['g']+1+4*f['DU']*f['DV']-f['cU']*f['cV'])/2; G1=np.sqrt(f['F']*f['Fp'])
    tgt=1.5+f['DU']@f['DV']-1.5*f['cU']*f['cV']+0.75*f['hU']*f['hV']
    mn[0]=min(mn[0],(best-G1).min()); mn[1]=min(mn[1],G1.sum()-tgt); mn[2]=min(mn[2],f['exc'])
print('random: min(Gbest-sqrtFF) %.4f  min(sum sqrtFF - tgt) %.4f  min exc %.4f'%tuple(mn))
