import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentOVL")
from adv import *
nA=int(sys.argv[1]); starts=int(sys.argv[2]); which=sys.argv[3]
def fun(al,be,u1,v1,g,nA):
    F=frame(al,be,u1,v1,g,nA); w=F['w']; s=F['s']; U=F['U']; V=F['V']
    uq=s*U[0]-g*U[1]; ve=V[1]
    zqe=zA(al,uq,be,ve,nA); zrr=w[2,2]
    if which=='T1':
        L=sabs(F['zN']).sum()+t*sabs(zqe).sum()+t*g*sabs(zrr).sum()
    elif which=='T2':
        L=sabs(F['zN']).sum()+t*sabs(zqe[1:]).sum()+t*g*sabs(zrr[1:]).sum()+t*sabs(zqe[0]-g*zrr[0])
    elif which=='T3':  # split c sector as s w_ae and g(w_ee+w_rr)
        L=sabs(F['zN']).sum()+t*s*sabs(w[0,1]).sum()+t*g*sabs(w[1,1]+w[2,2]).sum()
    return (F['rhs']-L)/F['rhs']
for g in [0.3,0.7,0.9]:
    for th in [None,0.5]:
        b,_=run(fun,nA,g,th,starts,int(g*100)+11)
        print(which,'nA',nA,'g',g,'th',th,'min rel slack %.3e'%b,flush=True)
