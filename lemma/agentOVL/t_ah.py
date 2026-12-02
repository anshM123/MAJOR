import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentOVL")
from adv import *
nA=int(sys.argv[1]); starts=int(sys.argv[2])
def fun(al,be,u1,v1,g,nA):
    F=frame(al,be,u1,v1,g,nA); return (F['rhs']-F['lhs'])/F['rhs']
for g in [0.1,0.3,0.5,0.7,0.9,0.99]:
    for th in [None,0.5,1.2]:
        b,_=run(fun,nA,g,th,starts,int(g*100)+7)
        print('AH nA',nA,'g',g,'th',th,'min rel slack %.3e'%b,flush=True)
