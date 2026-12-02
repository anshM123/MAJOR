# AMAH-F chain with asymmetric scalings (kappa per family member), coherent empty term optional
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentOVL")
from adv import *
nA=int(sys.argv[1]); starts=int(sys.argv[2]); coh=int(sys.argv[3])
gs=[float(x) for x in sys.argv[4].split(',')]
ths=[None if x=='N' else float(x) for x in sys.argv[5].split(',')] if len(sys.argv)>5 else [None,0.5]
KS=[0.25,0.5,1.0,2.0,4.0]
def Bk(al,be,F,g,k2,k3):
    s=F['s']; U=F['U']; V=F['V']
    ua=U[0]; uq=s*U[0]-g*U[1]; ur=U[2]; vb=g*V[0]+s*V[1]; ve=V[1]; vr=V[2]
    xs=[ua,uq,ur]; ys=[vb,ve,vr]; om=[1,t,t*g]; ka=[1,k2,k3]
    lam=[om[k]*ka[k] for k in range(3)]; mu=[om[k]/ka[k] for k in range(3)]   # squared scalings
    Du=sum(lam[k]*wed2(al,xs[k]) for k in range(3)); Dv=sum(mu[k]*wed2(be,ys[k]) for k in range(3))
    EF=sum(lam[k]*mu[l]*eA(xs[k],ys[l],nA) for k in range(3) for l in range(3))
    if coh: E0=t*(torch.vdot(al,uq)*torch.vdot(ve,be)-g*torch.vdot(al,ur)*torch.vdot(vr,be)).abs()
    else: E0=t*torch.vdot(al,uq).abs()*torch.vdot(ve,be).abs()+t*g*torch.vdot(al,ur).abs()*torch.vdot(vr,be).abs()
    return t*torch.sqrt(Du*Dv+1e-30)+torch.sqrt(torch.clamp(F['eps']*EF,min=0)+1e-30)+E0
def Bbest(al,be,u1,v1,g,nA):
    F=frame(al,be,u1,v1,g,nA)
    Bs=torch.stack([Bk(al,be,F,g,k2,k3) for k2 in KS for k3 in ([1.0] if g==0 else KS)])
    return Bs.min(),F
def fun(al,be,u1,v1,g,nA):
    B,F=Bbest(al,be,u1,v1,g,nA); return (F['rhs']-B)/F['rhs']
if __name__=='__main__':
  for g in gs:
    for th in ths:
        b,_=run(fun,nA,g,th,starts,int(g*100)+5)
        print('AMAH-K coh',coh,'nA',nA,'g',g,'th',th,'min rel slack %.3e'%b,flush=True)
