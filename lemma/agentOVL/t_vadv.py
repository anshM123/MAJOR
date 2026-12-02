import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentOVL")
from ovlproof import *
from adv import run
from seeds import seedlist
nA=int(sys.argv[1]); starts=int(sys.argv[2]); gs=[float(x) for x in sys.argv[3].split(',')]
steps=sys.argv[4].split('|'); ths=[None if x=='N' else float(x) for x in sys.argv[5].split(',')]
seeded=int(sys.argv[6]) if len(sys.argv)>6 else 0
rng=np.random.default_rng(21)
for g in gs:
  for th in ths:
    for which in steps:
        def fun(al,be,u1,v1,g,nA):
            C=chain(al,be,u1,v1,g,nA)
            for nm,l,r in C['steps']:
                if nm==which: return (r-l)/(r.abs()+l.abs()+1e-12)
        x0s=seedlist(g,starts,rng) if (seeded and th is None) else None
        b,_=run(fun,nA,g,th,starts,int(1000*g)+7,x0s=x0s)
        print('VADV nA',nA,'g %.5f'%g,'th',th,'[%s]'%which,'min rel slack %.3e'%b,flush=True)
