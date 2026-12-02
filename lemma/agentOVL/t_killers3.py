# n=4 (nA=3): overlap site c + killer anchors on A (GHZ, qutrit GHZ, C_k, GSCI)
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentOVL")
from ovlproof import *
from seeds import kv
import t_pchain as PC
import itertools
torch.set_num_threads(1)
def nv(v): return v/torch.linalg.vector_norm(v)
lev=sum(np.sign(np.linalg.det(np.eye(3)[list(p)]))*kv(list(p)) for p in itertools.permutations(range(3)))
K={'ghz(+,-)':(nv(kv([0,0,0])+kv([1,1,1])),nv(kv([0,0,0])-kv([1,1,1]))),
   'qutritGHZ/shift':(nv(kv([0,0,0])+kv([1,1,1])+kv([2,2,2])),nv(kv([0,1,2])+kv([1,2,0])+kv([2,0,1]))),
   'C_k(k=2)':(nv(2*kv([0,0,0])-kv([1,1,0])),nv(2*kv([1,0,0])-kv([0,0,2])-kv([2,1,1]))),
   'GSCI':(nv(lev),nv(kv([0,0,0])+kv([1,1,1])+kv([2,2,2])))}
rng=np.random.default_rng(41); nA=3; DA=27; D=81
gs=[float(x) for x in sys.argv[1].split(',')]; starts=int(sys.argv[2])
for name,(al,be) in K.items():
    for g in gs:
        res={}
        for which in ['AH','chain','HEL']:
            best=9
            for st in range(starts):
                def f(p):
                    u1=cvec(p[:2*D]); v1=cvec(p[2*D:])
                    if which=='AH':
                        F=frame(al,be,u1,v1,g,nA); return (F['rhs']-F['lhs'])/F['rhs']
                    if which=='chain':
                        B,F=PC.Bchain(al,be,u1,v1,g,nA); return (F['rhs']-B)/F['rhs']
                    C=chain(al,be,u1,v1,g,nA)
                    for nm,l,r in C['steps']:
                        if nm=='energy lemma (HEL)': return (r-l)/(r.abs()+l.abs()+1e-12)
                val,_=minimize(f,rng.standard_normal(4*D),iters=200)
                best=min(best,val)
            res[which]=best
        print('KILLER3 %-16s g %.4f  AH %.3e  chain %.3e  HEL %.3e'%(name,g,res['AH'],res['chain'],res['HEL']),flush=True)
