import numpy as np, sys
from flowlib import *
mode=sys.argv[1]; n=int(sys.argv[2])
C=prodvec_point(n) if mode=='pv' else (padded2_point(n) if mode=='pad2' else spectator_point())
X0,Y0=to_XY(C); pt=Point(X0,Y0,n); pt.build_A(); pt.analyse()
ev,Z,Zc,rs=zero_modes(pt)
dg=pt.digits; rq=np.all(dg<2,axis=1)
Cds=pt.Cdot((pt.K@Zc).T)
# charge vector of each entry: per site (#2 in row) - (#2 in col)
def charge_proj(Cd,ch):
    M=np.zeros_like(Cd)
    for r in range(pt.D):
        for c in range(pt.D):
            if tuple((dg[r]==2).astype(int)-(dg[c]==2).astype(int))==ch: M[r,c]=Cd[r,c]
    return M
chs=set()
for Cd in Cds:
    for r,c in np.argwhere(abs(Cd)>1e-9): chs.add(tuple((dg[r]==2).astype(int)-(dg[c]==2).astype(int)))
print('charges present in zero modes:',sorted(chs))
rng=np.random.default_rng(3)
for ch in sorted(chs):
    # zero-mode subspace in this charge: project and orthonormalise in K-coords
    P=[]
    for j in range(Zc.shape[1]):
        Cp=charge_proj(Cds[j],ch); c,r1,r2=pt.coords(Cp); P.append(c)
    P=np.array(P).T; u,s,_=np.linalg.svd(P,full_matrices=False); B=u[:,s>1e-6*s[0]]
    c=B@rng.standard_normal(B.shape[1]); hv=c@pt.H@c/(c@pt.G@c)
    v=pt.K@c; Cd=pt.Cdot(v[None])[0]; v=v/np.linalg.norm(Cd)
    out=[]
    for t in [0.04,0.01]:
        Xd,Yd=pt.XY(v[None]); X=pt.X0+t*Xd[0]; Y=pt.Y0+t*Yd[0]
        Cm,f,pen=descend(X,Y,n); out.append((t,np.linalg.norm(Cm-X@Y.conj().T)/t,f))
    print('charge',ch,'dim',B.shape[1],'H(v)=%.1e'%hv,' '.join(f't={t}: d/t={d:.2e} f={f:.1e}' for t,d,f in out),flush=True)
# obstruction for cross-sector combos
_,sv,Vh=None,None,None
U,sv,Vh=np.linalg.svd(pt.A,full_matrices=False); Ur=U[:,:pt.rank]
def quad(c1,c2):
    v1=pt.K@c1; v2=pt.K@c2; X1,Y1=pt.XY(v1[None]); X2,Y2=pt.XY(v2[None])
    O=X1[0]@Y2[0].conj().T+X2[0]@Y1[0].conj().T; l=Lop(O[None],n)[0]; y=np.concatenate([l.real,l.imag]); return np.linalg.norm(y-Ur@(Ur.T@y))
bases={}
for ch in sorted(chs):
    P=[]
    for j in range(Zc.shape[1]):
        Cp=charge_proj(Cds[j],ch); c,r1,r2=pt.coords(Cp); P.append(c)
    P=np.array(P).T; u,s,_=np.linalg.svd(P,full_matrices=False); bases[ch]=u[:,s>1e-6*s[0]]
ks=sorted(chs)
for a in range(len(ks)):
    for b in range(a,len(ks)):
        Ba,Bb=bases[ks[a]],bases[ks[b]]
        m=max(quad(Ba[:,i],Bb[:,j]) for i in range(Ba.shape[1]) for j in range(Bb.shape[1]))
        print('max cross-obstruction',ks[a],ks[b],'%.2e'%m)
# explicit V-curve along v_q + v_l and f scaling
import torch
cq=bases[tuple([0]*n)][:,0]; cl=bases[ks[-1]][:,0]
for name,c in [('qubit+leak',cq/np.sqrt(cq@pt.G@cq)+cl/np.sqrt(cl@pt.G@cl)),('qubit only',cq/np.sqrt(cq@pt.G@cq))]:
    v=pt.K@c; Xd,Yd=pt.XY(v[None])
    for t in [0.04,0.02,0.01]:
        X=pt.X0+t*Xd[0]; Y=pt.Y0+t*Yd[0]
        # min-norm Newton onto slice (in X,Y)
        p=torch.tensor(np.stack([X.real,X.imag,Y.real,Y.imag]))
        for it in range(30):
            pp=p.clone().requires_grad_(True)
            def g(q):
                Xc=torch.complex(q[0],q[1]); Yc=torch.complex(q[2],q[3]); C=Xc@Yc.conj().T; T=C.reshape((3,)*(2*n)); out=[]
                for i,j in itertools.combinations(range(n),2):
                    tt=torch.diagonal(torch.diagonal(T,dim1=j,dim2=j+n).sum(-1),dim1=i,dim2=i+n-1).sum(-1).reshape(-1); out+=[tt.real,tt.imag]
                return torch.cat(out)
            r=g(p)
            if torch.linalg.norm(r)<1e-14: break
            J=torch.autograd.functional.jacobian(g,p).reshape(r.shape[0],-1)
            p=p-torch.linalg.lstsq(J,r.unsqueeze(1),rcond=1e-10 if False else None).solution.reshape(p.shape) if False else p-(torch.linalg.pinv(J,rtol=1e-10)@r).reshape(p.shape)
        Xc=torch.complex(p[0],p[1]); Yc=torch.complex(p[2],p[3]); f,pen,C=torch_f(Xc,Yc,n)
        Cn=C.numpy(); dist0=np.linalg.norm(Cn-X@Y.conj().T)
        Cm,fm,penm=descend(p[0].numpy()+1j*p[1].numpy(),p[2].numpy()+1j*p[3].numpy(),n,iters=3000)
        print(f'{name} t={t}: slice-proj move {dist0:.1e}, f(C_t)={float(f):.3e} f/t^4={float(f)/t**4:.3f}  descent: f->{fm:.1e}, moved/t={np.linalg.norm(Cm-Cn)/t:.3f}',flush=True)
