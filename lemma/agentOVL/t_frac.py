# fractional grouping chain: member0 split (1-lam) alone + lam with c-members (q,e),(r,r)
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentOVL")
from adv import *
nA=int(sys.argv[1]); starts=int(sys.argv[2]); two=int(sys.argv[3])
gs=[float(x) for x in sys.argv[4].split(',')]
ths=[None if x=='N' else float(x) for x in sys.argv[5].split(',')]
LAMS=[float(x) for x in sys.argv[6].split(',')] if len(sys.argv)>6 else [0,0.25,0.5,0.75,1.0]
def Bfrac(al,be,F,g,lam):
    s=F['s']; U=F['U']; V=F['V']; eps=F['eps']
    ua=U[0]; uq=s*U[0]-g*U[1]; ur=U[2]; vb=g*V[0]+s*V[1]; ve=V[1]; vr=V[2]
    E0=t*torch.vdot(al,uq).abs()*torch.vdot(ve,be).abs()+t*g*torch.vdot(al,ur).abs()*torch.vdot(vr,be).abs()
    A=(1-lam)*(t*torch.sqrt(wed2(al,ua)*wed2(be,vb)+1e-30)+torch.sqrt(torch.clamp(eps*eA(ua,vb,nA),min=0)+1e-30))
    xs=[ua,uq,ur]; ys=[vb,ve,vr]; om=[lam,t,t*g]
    Du=sum(om[k]*wed2(al,xs[k]) for k in range(3)); Dv=sum(om[k]*wed2(be,ys[k]) for k in range(3))
    EG=sum(om[k]*om[l]*eA(xs[k],ys[l],nA) for k in range(3) for l in range(3))
    return E0+A+t*torch.sqrt(Du*Dv+1e-30)+torch.sqrt(torch.clamp(eps*EG,min=0)+1e-30)
def fun(al,be,u1,v1,g,nA):
    F=frame(al,be,u1,v1,g,nA)
    B=torch.stack([Bfrac(al,be,F,g,l) for l in LAMS]).min()
    return (F['rhs']-B)/F['rhs']
if __name__=='__main__':
  bld=build2 if two else build
  for g in gs:
    for th in ths:
        b,_=run(fun,nA,g,th,starts,int(g*100)+31,bld=bld)
        print('FRAC two',two,'nA',nA,'g',g,'th',th,'lams',LAMS,'min rel slack %.3e'%b,flush=True)
