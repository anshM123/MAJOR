import sys; sys.path.insert(0,'/home/user/MAJOR/lemma/agentMID'); from midlib import *
n=3;s=.4;mu=.072
for th in (0.3,0.8,math.pi/2):
    a=torch.tensor([1,0,0],dtype=CD); b=torch.tensor([math.cos(th),math.sin(th),0],dtype=CD)
    P=torch.diag(torch.tensor([1,1,0],dtype=CD)); C=torch.kron(torch.kron(P,torch.outer(a,a)),torch.outer(a,b.conj()))
    v=(q(C,n,s)/torch.sum(abs(C)**2)).item(); d=dist2_M(C,n,starts=4)
    print(f'theta={th:.3f} slack/mu={(v-mu)/mu:.4f} pred={(2/3)*math.sin(th)**2:.4f} d2M={d:.4f} pred={1-((1+math.cos(th))/2)**2:.4f}')
