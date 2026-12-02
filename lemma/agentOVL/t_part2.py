import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentOVL")
from adv import *
sys.argv=[sys.argv[0],'1','1','0.5','N']+sys.argv[1:]
import t_part as TP
nA=1; starts=int(sys.argv[5]); sel=[int(c) for c in sys.argv[6]]
gs=[float(x) for x in sys.argv[7].split(',')]
P=[TP.PARTS[i] for i in sel]
def fun(al,be,u1,v1,g,nA):
    F=frame(al,be,u1,v1,g,nA)
    B=torch.stack([TP.Bpart(al,be,F,g,p) for p in P]).min()
    return (F['rhs']-B)/F['rhs']
for g in gs:
    b,_=run(fun,nA,g,None,starts,int(g*100)+19)
    print('parts',[TP.PARTS[i] for i in sel],'g',g,'min rel slack %.3e'%b,flush=True)
