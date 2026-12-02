# family version (K members) of Theorem OVL: check AMAH_n LHS <= chain bound <= AMAH_n RHS and family energy lemma
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentOVL")
from ovl import *
from aht import minimize
torch.set_num_threads(1)
nA=int(sys.argv[1]); K=int(sys.argv[2]); starts=int(sys.argv[3]); gs=[float(x) for x in sys.argv[4].split(',')]
DA=3**nA; D=3*DA; n=nA+1
def parts(p,g):
    s=np.sqrt(1-g*g)
    al=cvec(p[:2*DA]); be=cvec(p[2*DA:4*DA]); o=4*DA
    us=[torch.complex(p[o+2*k*D:o+2*k*D+D],p[o+2*k*D+D:o+2*k*D+2*D]) for k in range(K)]; o+=2*K*D
    vs=[torch.complex(p[o+2*k*D:o+2*k*D+D],p[o+2*k*D+D:o+2*k*D+2*D]) for k in range(K)]
    nu=torch.sqrt(sum(nrm2(u) for u in us)); nv=torch.sqrt(sum(nrm2(v) for v in vs))
    us=[u/nu for u in us]; vs=[v/nv for v in vs]
    a=torch.tensor([1,0,0],dtype=CD); b=torch.tensor([g,s,0],dtype=CD)
    u0=torch.kron(a,al); v0=torch.kron(b,be)
    L=0
    for k in range(K):
        zs,_,_,_,_=quantities(u0,us[k],v0,vs[k],n); L=L+sabs(zs).sum()
    eps=eA(al,be,nA); e0=(1+t*s*s)*eps+t*s*s
    E1=sum(sectors(Fvals(us[k],vs[l],us[k],vs[l],n),n)[1:].sum().real for k in range(K) for l in range(K))
    DU2=sum(wed2(u0,u) for u in us); DV2=sum(wed2(v0,v) for v in vs)
    RHS=t*torch.sqrt(DU2*DV2+1e-30)+torch.sqrt(torch.clamp(e0*E1,min=0)+1e-30)
    Us=[u.reshape(3,DA) for u in us]; Vs=[v.reshape(3,DA) for v in vs]
    ua=[U[0] for U in Us]; ue=[U[1] for U in Us]; ur=[U[2] for U in Us]; uq=[s*U[0]-g*U[1] for U in Us]
    vb=[g*V[0]+s*V[1] for V in Vs]; vq=[s*V[0]-g*V[1] for V in Vs]; ve=[V[1] for V in Vs]; vr=[V[2] for V in Vs]
    lr=t*g
    Dl=sum(wed2(al,ua[k])+lr*wed2(al,ur[k]) for k in range(K)); Dr=sum(wed2(be,vb[k])+lr*wed2(be,vr[k]) for k in range(K))
    E0r=sum(eA(ua[k],vb[l],nA)+lr*(eA(ua[k],vr[l],nA)+eA(ur[k],vb[l],nA))+lr*lr*eA(ur[k],vr[l],nA) for k in range(K) for l in range(K))
    Et=sum(eA(uq[k],ve[l],nA) for k in range(K) for l in range(K))
    Aq=sum(wed2(al,x) for x in uq); Bq=sum(wed2(be,y) for y in ve)
    emp=sum(torch.vdot(al,uq[k]).abs()*torch.vdot(be,ve[k]).abs() for k in range(K))
    empr=sum(torch.vdot(al,ur[k]).abs()*torch.vdot(be,vr[k]).abs() for k in range(K))
    B=t*torch.sqrt(Dl*Dr+1e-30)+torch.sqrt(torch.clamp(eps*E0r,min=0)+1e-30)+t*(t*torch.sqrt(Aq*Bq+1e-30)+torch.sqrt(torch.clamp(eps*Et,min=0)+1e-30)+emp)+t*g*empr
    PP=torch.sqrt(sum(nrm2(x) for x in uq)*sum(nrm2(y) for y in ve)); QQ=torch.sqrt(sum(nrm2(x) for x in ue)*sum(nrm2(y) for y in vq))
    HEL=E0r+(t/s**2)*(Et+(PP-QQ)**2)
    return L,B,RHS,E1,HEL
rng=np.random.default_rng(17)
for g in gs:
    res={}
    for which in ['AMAHn','chain','famHEL']:
        best=9
        for st in range(starts):
            def f(p):
                L,B,R,E1,H=parts(p,g)
                if which=='AMAHn': return (R-L)/R
                if which=='chain': return (R-B)/R
                return (E1-H)/(E1+H)
            val,_=minimize(f,rng.standard_normal(4*DA+4*K*D),iters=300)
            best=min(best,val)
        res[which]=best
    print('FAMILY nA',nA,'K',K,'g %.4f'%g,' '.join('%s %.3e'%(k,v) for k,v in res.items()),flush=True)
