import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentOVL")
from adv import *
nA=int(sys.argv[1]); starts=int(sys.argv[2]); sel=[int(c) for c in sys.argv[3]]
gs=[float(x) for x in sys.argv[4].split(',')]
ths=[None if x=='N' else float(x) for x in sys.argv[5].split(',')]
iters=int(sys.argv[6]) if len(sys.argv)>6 else 400
PARTS=[[[0,1,2]],[[0],[1],[2]],[[0,1],[2]],[[0,2],[1]],[[0],[1,2]]]
def Bpart(al,be,F,g,P):
    s=F['s']; U=F['U']; V=F['V']
    ua=U[0]; uq=s*U[0]-g*U[1]; ur=U[2]; vb=g*V[0]+s*V[1]; ve=V[1]; vr=V[2]
    xs=[ua,uq,ur]; ys=[vb,ve,vr]; om=[1,t,t*g]
    B=t*torch.vdot(al,uq).abs()*torch.vdot(ve,be).abs()+t*g*torch.vdot(al,ur).abs()*torch.vdot(vr,be).abs()
    for G in P:
        Du=sum(om[k]*wed2(al,xs[k]) for k in G); Dv=sum(om[k]*wed2(be,ys[k]) for k in G)
        EG=sum(om[k]*om[l]*eA(xs[k],ys[l],nA) for k in G for l in G)
        B=B+t*torch.sqrt(Du*Dv+1e-30)+torch.sqrt(torch.clamp(F['eps']*EG,min=0)+1e-30)
    return B
P=[PARTS[i] for i in sel]
def fun(al,be,u1,v1,g,nA):
    F=frame(al,be,u1,v1,g,nA)
    B=torch.stack([Bpart(al,be,F,g,p) for p in P]).min()
    return (F['rhs']-B)/F['rhs']
if __name__=='__main__':
  for g in gs:
    for th in ths:
        b,_=run(fun,nA,g,th,starts,int(g*100)+23,iters=iters)
        print('nA',nA,'parts',P,'g',g,'th',th,'min rel slack %.3e'%b,flush=True)
