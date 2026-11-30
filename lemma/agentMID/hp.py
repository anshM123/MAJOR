# Hessian of F = q_{2/5} - mu_n |C|^2 at the product minimiser C0 = P_G (x) |0..0><0..0| (|C0|=1), metric |dC|^2
import sys,time; sys.path.insert(0,'/home/user/MAJOR/lemma/agentMID'); from midlib import *
import scipy.linalg as sla
torch.set_num_threads(4)
s=0.4
for n in [int(a) for a in sys.argv[1:]]:
    t0=time.time(); D=3**n; mu=(1-2*s)*(1-s)**(n-1)
    U=torch.zeros(D,2,dtype=CD); U[0,0]=1; U[3**(n-1),1]=1   # |0 0..0>, |1 0..0>
    X0=U/2**.5; Y0=U.clone()
    p0=torch.stack([X0.real,X0.imag,Y0.real,Y0.imag]).reshape(-1)
    def Cof(v): p=v.reshape(4,D,2); return torch.complex(p[0],p[1])@torch.complex(p[2],p[3]).conj().T
    C0=Cof(p0); print('n',n,'q(C0)=',q(C0,n,s).item(),'mu',mu)
    F=lambda v: q(Cof(v),n,s)-mu*torch.sum(Cof(v).real**2+Cof(v).imag**2)
    def J(v):
        p=v.reshape(4,D,2); Xd=torch.complex(p[0],p[1]); Yd=torch.complex(p[2],p[3]); return Xd@Y0.conj().T+X0@Yd.conj().T
    H=torch.autograd.functional.hessian(F,p0,vectorize=True).numpy()
    G=torch.autograd.functional.hessian(lambda v: torch.sum(J(v).real**2+J(v).imag**2),torch.zeros_like(p0),vectorize=True).numpy()/2
    H=H/2  # so that F(C0+dC) ~ dC^T Hhalf dC ... both halved consistently
    eg,Vg=np.linalg.eigh(G); keep=eg>1e-9*eg.max(); print('  tangent dim',keep.sum())
    B=Vg[:,keep]/np.sqrt(eg[keep])     # G-orthonormal basis of the tangent (mod gauge)
    Ht=B.T@H@B; e=np.linalg.eigvalsh(Ht)
    k0=(abs(e)<1e-9).sum()
    print('  min eig %.2e; #zero %d (dim M_n=4n+2=%d); next eigs'%(e[0],k0,4*n+2),np.round(e[k0:k0+6],6).tolist(),' gap/mu=%.4f (%.0fs)'%(e[k0]/mu,time.time()-t0),flush=True)
    np.save('hp_eigs_n%d.npy'%n,e)
