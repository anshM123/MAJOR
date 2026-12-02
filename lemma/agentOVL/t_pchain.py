# the proof-chain bound B = AMAH(member0 + r) + t*AH(c-member incl empty) + t g |<al,ur>||<be,vr>|  vs RHS
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentOVL")
from seeds import *
from ovlproof import *
from adv import run
if __name__=="__main__": nA=int(sys.argv[1]); K=int(sys.argv[2]); gs=[float(x) for x in sys.argv[3].split(",")]; seeded=int(sys.argv[4])
def Bchain(al,be,u1,v1,g,nA):
    C=chain(al,be,u1,v1,g,nA); st=dict((nm,(l,r)) for nm,l,r in C['steps'])
    F=C['F']; U=F['U']; V=F['V']
    B=st['AMAH_{n-1} member0+r'][1]+t*st['AH_{n-1} c-member (+empty)'][1]+t*g*torch.vdot(al,U[2]).abs()*torch.vdot(be,V[2]).abs()
    return B,F
def fun(al,be,u1,v1,g,nA):
    B,F=Bchain(al,be,u1,v1,g,nA); return (F['rhs']-B)/F['rhs']
if __name__=="__main__":
  rng=np.random.default_rng(9)
  for g in gs:
      x0s=seedlist(g,K,rng) if seeded else None
      b,_=run(fun,nA,g,None,K,int(100*g)+1,x0s=x0s)
      print('PCHAIN nA',nA,'seeded',seeded,'g',g,'min rel slack %.3e'%b,flush=True)
