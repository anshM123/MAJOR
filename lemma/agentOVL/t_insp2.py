import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentOVL")
sys.argv=[sys.argv[0],'1','1','prod']+sys.argv[1:]
from t_amahF import *
np.set_printoptions(precision=5,suppress=True,linewidth=160)
g=float(sys.argv[4])
b,x=run(fun,1,g,None,1,0)
torch.save(x,'cfg_amahF_fail_g%.2f.pt'%g)
al,be,u0,v0,u1,v1=build(x,g,1,None)
B,F=Bparts(al,be,u1,v1,g,1)
s=F['s']; U=F['U']; V=F['V']; nA=1
ua=U[0]; uq=s*U[0]-g*U[1]; ur=U[2]; vb=g*V[0]+s*V[1]; ve=V[1]; vr=V[2]
z1=zA(al,ua,be,vb,nA); z2=zA(al,uq,be,ve,nA); z3=zA(al,ur,be,vr,nA)
T1=sabs(z1[1:]).sum()+t*sabs(z2).sum()+t*g*sabs(z3).sum()
xs=[ua,uq,ur]; ys=[vb,ve,vr]; om=[1,t,t*g]
amahL=sabs(z1[1:]).sum()+t*sabs(z2[1:]).sum()+t*g*sabs(z3[1:]).sum()
Du=sum(om[k]*wed2(al,xs[k]) for k in range(3)); Dv=sum(om[k]*wed2(be,ys[k]) for k in range(3))
EF=sum(om[k]*om[l]*eA(xs[k],ys[l],nA) for k in range(3) for l in range(3))
amahR=t*torch.sqrt(Du*Dv)+torch.sqrt(F['eps']*EF)
print('LHS',F['lhs'].item(),'T1',T1.item(),'RHS',F['rhs'].item(),'B',B.item())
print('AMAH lhs',amahL.item(),'AMAH rhs',amahR.item(),' D part',(t*torch.sqrt(Du*Dv)).item(),' E part',torch.sqrt(F['eps']*EF).item())
print('empty terms', (t*torch.vdot(al,uq).abs()*torch.vdot(ve,be).abs()).item(), (t*g*torch.vdot(al,ur).abs()*torch.vdot(vr,be).abs()).item())
print('RHS parts tDD',(t*torch.sqrt(F['DU2']*F['DV2'])).item(),' sqrt(e0e1)',torch.sqrt(F['e0']*F['e1']).item())
print('Du',Du.item(),'DU2',F['DU2'].item(),'Dv',Dv.item(),'DV2',F['DV2'].item(),'EF',EF.item(),'e1',F['e1'].item(),'diag',F['diag'].item(),'pairH',F['pairH'].item())
print('al',al.detach().numpy(),'be',be.detach().numpy()); print('U',U.detach().numpy()); print('V',V.detach().numpy())
