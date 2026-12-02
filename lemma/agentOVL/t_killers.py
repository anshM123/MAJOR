# overlap-site versions of killer anchors: u0=a(x)alpha, v0=b(x)beta with (alpha,beta) a killer pair on A
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentOVL")
from ovlproof import *
from seeds import kv
import t_pchain as PC
torch.set_num_threads(1)
def nv(v): return v/torch.linalg.vector_norm(v)
K={
 'bell(phi+,psi+)': (2, nv(kv([0,0])+kv([1,1])), nv(kv([0,1])+kv([1,0]))),
 'bell(phi+,phi+)': (2, nv(kv([0,0])+kv([1,1])), nv(kv([0,0])+kv([1,1]))),
 'block(00,11)':   (2, kv([0,0]), kv([1,1])),
 'O3-A(11,00)':    (2, kv([1,1]), kv([0,0])),
 'qutritGHZ2':     (2, nv(kv([0,0])+kv([1,1])+kv([2,2])), nv(kv([0,1])+kv([1,2])+kv([2,0]))),
 'Ck-trunc':       (2, nv(2*kv([0,0])-kv([1,1])), nv(2*kv([1,0])-kv([0,2])-kv([2,1]))),
 'O1-site1':       (1, nv(kv([0])+kv([1])), kv([0])),
 'O1-site2':       (1, kv([0]), nv(0.6*kv([0])+0.8*kv([1]))),
}
OVG={'O1-site1':0.6,'O1-site2':1/np.sqrt(2)}
rng=np.random.default_rng(31)
gs=[float(x) for x in sys.argv[1].split(',')]; starts=int(sys.argv[2])
for name,(nA,al,be) in K.items():
    DA=3**nA; D=3*DA
    for g in ([OVG[name]] if name in OVG else gs):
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
                val,_=minimize(f,rng.standard_normal(4*D),iters=300)
                best=min(best,val)
            res[which]=best
        print('KILLER %-18s nA %d g %.4f  AH %.3e  chain %.3e  HEL %.3e'%(name,nA,g,res['AH'],res['chain'],res['HEL']),flush=True)
