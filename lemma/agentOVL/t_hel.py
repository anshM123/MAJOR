# HEL-sep: e1 >= e(u_a,v_b) + (t/s^2)[ e(u_q,v_e) + (|u_q||v_e| - |u_e||v_q|)_+^2 ]   (2-letter at c)
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentOVL")
from ovl import *
torch.set_num_threads(1)
nA=int(sys.argv[1]); starts=int(sys.argv[2]); gs=[float(x) for x in sys.argv[3].split(',')]
DA=3**nA
def parts(p,g):
    s=np.sqrt(1-g*g)
    U=torch.complex(p[:2*DA],p[2*DA:4*DA]).reshape(2,DA); V=torch.complex(p[4*DA:6*DA],p[6*DA:8*DA]).reshape(2,DA)
    nn=torch.sqrt(nrm2(U.reshape(-1))*nrm2(V.reshape(-1))); U=U/torch.sqrt(nrm2(U.reshape(-1))); V=V/torch.sqrt(nrm2(V.reshape(-1)))
    ua,ue=U[0],U[1]; va,ve=V[0],V[1]
    vb=g*va+s*ve; vq=s*va-g*ve; uq=s*ua-g*ue
    diag=sum(eA(U[k],V[l],nA) for k in range(2) for l in range(2))
    W=torch.kron(ua,ve)-torch.kron(ue,va)
    e1=diag+t*(nrm2(W)+eA2(ua,ve,ue,va,nA))
    PQ=torch.sqrt(nrm2(uq)*nrm2(ve))-torch.sqrt(nrm2(ue)*nrm2(vq))
    rhs=eA(ua,vb,nA)+(t/s**2)*(eA(uq,ve,nA)+torch.clamp(PQ,min=0)**2)
    return e1,rhs
rng=np.random.default_rng(1)
for g in gs:
    best=9
    for st in range(starts):
        f=lambda p: (lambda a,b: (a-b)/(a+b+1e-12))(*parts(p,g))
        val,x=minimize(f,rng.standard_normal(8*DA),iters=400)
        best=min(best,val)
    print('HEL-sep nA',nA,'g',g,'min rel slack %.3e'%best,flush=True)
