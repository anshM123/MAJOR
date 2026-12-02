import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentOVL")
from ovlproof import *
from adv import run
torch.set_num_threads(1)
mode=sys.argv[1]
if mode=='random':
    rng=np.random.default_rng(7)
    for nA in [1,2]:
        DA=3**nA
        for g in [0.0,0.1,0.3,0.5,1/np.sqrt(3)]:
            worst={}
            for tr in range(60 if nA==1 else 25):
                x=torch.tensor(rng.standard_normal(npar(nA)))
                th=[None,0.5,1.2][tr%3]
                al,be,u0,v0,u1,v1=build(x,g,nA,th)
                C=chain(al,be,u1,v1,g,nA)
                for nm,l,r in C['steps']:
                    sl=(r-l).item()/max(abs(r.item()),1e-12)
                    worst[nm]=min(worst.get(nm,9),sl)
            print('nA',nA,'g %.4f'%g,' '.join('%s:%.2e'%(k,v) for k,v in worst.items()),flush=True)
elif mode=='adv':
    nA=int(sys.argv[2]); starts=int(sys.argv[3]); gs=[float(x) for x in sys.argv[4].split(',')]; which=sys.argv[5]
    for g in gs:
        def fun(al,be,u1,v1,g,nA):
            C=chain(al,be,u1,v1,g,nA)
            for nm,l,r in C['steps']:
                if nm==which: return (r-l)/(r.abs()+l.abs()+1e-12)
        b,_=run(fun,nA,g,None,starts,11)
        print('ADV',which,'nA',nA,'g %.4f'%g,'min rel slack %.3e'%b,flush=True)
