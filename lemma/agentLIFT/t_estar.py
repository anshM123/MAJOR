# (E*): e1 >= (1+t) sum_{i in {0,1}} e(u_i,v_2) + t (||u_P|| ||v_2|| - ||u_2|| ||v_P||)_+^2 ; site c first, u1,v1 on c(x)A
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentLIFT")
import numpy as np, torch
from aht import *
torch.set_num_threads(1)
nA=int(sys.argv[1]); n=nA+1; DA=3**nA; D=3**n; rng=np.random.default_rng(int(sys.argv[2])); starts=int(sys.argv[3])
def eA(a,b): return sectors(Fvals(a,b,a,b,nA),nA)[1:].sum().real
def parts(x):
    u1=cvec(x[:2*D]); v1=cvec(x[2*D:4*D])
    zs,e00,e1,_,_=quantities(u1,u1,v1,v1,n)
    U=u1.reshape(3,DA); V=v1.reshape(3,DA)
    eps1=eA(U[0],V[2])+eA(U[1],V[2])
    P=torch.sqrt(torch.vdot(U[0],U[0]).real+torch.vdot(U[1],U[1]).real)*torch.linalg.vector_norm(V[2])
    Q=torch.linalg.vector_norm(U[2])*torch.sqrt(torch.vdot(V[0],V[0]).real+torch.vdot(V[1],V[1]).real)
    return e1,(1+t)*eps1+t*torch.clamp(P-Q,min=0)**2
def f(x):
    a,b=parts(x); return (a-b)/(a+b+1e-12)
best=9
for s in range(starts):
    val,x=minimize(f,rng.standard_normal(4*D),iters=600)
    if val<best: best=val; bx=x
    print('start',s,'%.3e'%val,flush=True)
print('nA',nA,'best',best,[q.item() for q in parts(bx)])
u1=cvec(bx[:2*D]).detach(); v1=cvec(bx[2*D:4*D]).detach()
U=u1.reshape(3,DA); V=v1.reshape(3,DA)
np.set_printoptions(precision=3,suppress=True,linewidth=150)
print('norms u_a',[torch.linalg.vector_norm(U[a]).item() for a in range(3)],'v_a',[torch.linalg.vector_norm(V[a]).item() for a in range(3)])
for a in range(3):
    for b in range(3):
        print('e(u%d,v%d)=%.4f'%(a,b,eA(U[a],V[b]).item()),end='  ')
    print()
print('schmidt u_a', [np.linalg.svd(U[a].numpy().reshape(3,-1),compute_uv=False) for a in range(3)])
print('schmidt v_a', [np.linalg.svd(V[a].numpy().reshape(3,-1),compute_uv=False) for a in range(3)])
