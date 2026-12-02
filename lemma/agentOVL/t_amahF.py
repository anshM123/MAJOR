# chain: LHS <= AMAH_{n-1}(family F=(u_a,v_b),(sqrt t u_q, sqrt t v_e),(sqrt(tg) u_r, sqrt(tg) v_r)) + empty terms = B ; test B <= RHS
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentOVL")
from adv import *
nA=int(sys.argv[1]); starts=int(sys.argv[2]); wmode=sys.argv[3]
gs=[float(x) for x in sys.argv[4].split(',')] if len(sys.argv)>4 else [0.1,0.3,0.5,0.7,0.9,0.99]
def Bparts(al,be,u1,v1,g,nA):
    F=frame(al,be,u1,v1,g,nA); s=F['s']; U=F['U']; V=F['V']
    ua=U[0]; uq=s*U[0]-g*U[1]; ur=U[2]; vb=g*V[0]+s*V[1]; ve=V[1]; vr=V[2]
    xs=[ua,uq,ur]; ys=[vb,ve,vr]; om=[1,t,t*g]
    Du=sum(om[k]*wed2(al,xs[k]) for k in range(3)); Dv=sum(om[k]*wed2(be,ys[k]) for k in range(3))
    if wmode=='sqrt':
        EF=sum(np.sqrt(om[k]*om[l])*eA(xs[k],ys[l],nA) for k in range(3) for l in range(3))
    else:
        EF=sum(om[k]*om[l]*eA(xs[k],ys[l],nA) for k in range(3) for l in range(3))
    B=t*torch.sqrt(Du*Dv+1e-30)+torch.sqrt(torch.clamp(F['eps']*EF,min=0)+1e-30)+t*torch.vdot(al,uq).abs()*torch.vdot(ve,be).abs()+t*g*torch.vdot(al,ur).abs()*torch.vdot(vr,be).abs()
    return B,F
def fun(al,be,u1,v1,g,nA):
    B,F=Bparts(al,be,u1,v1,g,nA); return (F['rhs']-B)/F['rhs']
if __name__=='__main__':
  for g in gs:
    for th in [None,0.5]:
        b,_=run(fun,nA,g,th,starts,int(g*100)+3)
        print('AMAH-F',wmode,'nA',nA,'g',g,'th',th,'min rel slack %.3e'%b,flush=True)
