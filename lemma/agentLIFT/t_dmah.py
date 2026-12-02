# Doubly mixed AH: anchors in H(x)C^r0 (contract u0 with v0), pair1 in H(x)C^r1 (contract u1 with v1)
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentLIFT")
import numpy as np, torch
from aht import *
torch.set_num_threads(1)
n=int(sys.argv[1]); r0=int(sys.argv[2]); r1=int(sys.argv[3]); rng=np.random.default_rng(int(sys.argv[4])); starts=int(sys.argv[5]); D=3**n
sz=[D*r0,D*r1,D*r0,D*r1]
def unpack(x):
    out=[];o=0
    for s,r in zip(sz,[r0,r1,r0,r1]):
        M=torch.complex(x[o:o+s],x[o+s:o+2*s]).reshape(D,r); o+=2*s; out.append(M/torch.linalg.norm(M))
    return out
def parts(x):
    U0,U1,V0,V1=unpack(x)
    z=sum(sectors(Fvals(U0[:,i],V1[:,j],U1[:,j],V0[:,i],n),n) for i in range(r0) for j in range(r1))[1:]
    e0=sum(sectors(Fvals(U0[:,i],V0[:,j],U0[:,i],V0[:,j],n),n)[1:].sum().real for i in range(r0) for j in range(r0))
    e1=sum(sectors(Fvals(U1[:,i],V1[:,j],U1[:,i],V1[:,j],n),n)[1:].sum().real for i in range(r1) for j in range(r1))
    R0=U0@U0.conj().T;R1=U1@U1.conj().T;S0=V0@V0.conj().T;S1=V1@V1.conj().T
    a=1-torch.trace(R0@R1).real; b=1-torch.trace(S0@S1).real
    return z,e0,e1,a,b
def f(x):
    z,e0,e1,a,b=parts(x)
    rhs=t*torch.sqrt(torch.clamp(a*b,min=0)+1e-30)+torch.sqrt(torch.clamp(e0*e1,min=0)+1e-30)
    return (rhs-sabs(z).sum())
best=9
for s in range(starts):
    val,x=minimize(f,rng.standard_normal(2*sum(sz)),iters=600)
    if val<best: best=val; bx=x
    print('start',s,'val %.3e'%val,flush=True)
z,e0,e1,a,b=parts(bx)
print('best',best,'e0',e0.item(),'e1',e1.item(),'a',a.item(),'b',b.item(),'|z|',np.abs(z.detach().numpy()))
