# HEL-sep*: e1 >= (sqrt e(u_a,v_b) + t sqrt e(u_q,v_e))^2/(1+t s^2) + (t/s^2)(|u_q||v_e| - |u_e||v_q|)_+^2   (2-letter)
# mode 'w': weak HEL-sep: e1 >= e(u_a,v_b) + (t/s^2)[e(u_q,v_e) + (P-Q)^2]
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentOVL")
from ovl import *
torch.set_num_threads(1)
nA=int(sys.argv[1]); starts=int(sys.argv[2]); gs=[float(x) for x in sys.argv[3].split(',')]; mode=sys.argv[4]
DA=3**nA
def parts(p,g):
    s=np.sqrt(1-g*g)
    U=torch.complex(p[:2*DA],p[2*DA:4*DA]).reshape(2,DA); V=torch.complex(p[4*DA:6*DA],p[6*DA:8*DA]).reshape(2,DA)
    U=U/torch.sqrt(nrm2(U.reshape(-1))); V=V/torch.sqrt(nrm2(V.reshape(-1)))
    ua,ue=U[0],U[1]; va,ve=V[0],V[1]
    vb=g*va+s*ve; vq=s*va-g*ve; uq=s*ua-g*ue
    diag=sum(eA(U[k],V[l],nA) for k in range(2) for l in range(2))
    e1=diag+t*(nrm2(torch.kron(ua,ve)-torch.kron(ue,va))+eA2(ua,ve,ue,va,nA))
    PQ=torch.sqrt(nrm2(uq)*nrm2(ve))-torch.sqrt(nrm2(ue)*nrm2(vq))
    E00=eA(ua,vb,nA); Et=eA(uq,ve,nA)
    if mode=='s': rhs=(torch.sqrt(E00+1e-30)+t*torch.sqrt(Et+1e-30))**2/(1+t*s*s)+(t/s**2)*torch.clamp(PQ,min=0)**2
    else: rhs=E00+(t/s**2)*(Et+PQ**2)
    return e1,rhs
rng=np.random.default_rng(2)
for g in gs:
    best=9
    for st in range(starts):
        f=lambda p: (lambda a,b: (a-b)/(a+b+1e-12))(*parts(p,g))
        val,x=minimize(f,rng.standard_normal(8*DA),iters=400)
        best=min(best,val)
    print('HEL-sep',mode,'nA',nA,'g',g,'min rel slack %.3e'%best,flush=True)
