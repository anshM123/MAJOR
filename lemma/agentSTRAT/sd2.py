"""Schur-domination test SD_b: for v in (C^3)^{(x)b}, M_v = W^{(x)b}(vv^dag (x) D^{-1})W^{(x)b}, D = <v|W^{(x)b}|v>.
L_v = W^{(x)b} - M_v kills v (x) anything.  Upper SD: M_v^Gamma <= R^{(x)b}  (=> L_v PPT => q(C)>=0 if v in ran C).
Lower SD: M_v^Gamma >= -R^{(x)b} (needed to tensor blocks).  We maximise the generalized eigenvalues over v."""
import numpy as np, itertools
from scipy.linalg import eigh
from scipy.optimize import minimize
def Wb(s,b):
    Om=np.eye(3).ravel(); W=np.eye(9)-s*np.outer(Om,Om)
    F=np.zeros((9,9))
    for i in range(3):
        for j in range(3): F[i*3+j,j*3+i]=1
    R=np.eye(9)-s*F
    Wn=np.ones((1,1));Rn=np.ones((1,1))
    for _ in range(b): Wn=np.kron(Wn,W); Rn=np.kron(Rn,R)
    return Wn,Rn
def reorder(b):
    # site-paired ordering (r1 c1 r2 c2 ...) <-> grouped (r1 r2 .. c1 c2 ..)
    perm=[2*i for i in range(b)]+[2*i+1 for i in range(b)]
    return perm
def to_grouped(Mp,b):
    T=Mp.reshape((3,)*(4*b)); p=reorder(b); p2=p+[x+2*b for x in p]
    return T.transpose(p2).reshape(9**b,9**b)
def to_paired(Mg,b):
    T=Mg.reshape((3,)*(4*b)); p=reorder(b); inv=np.argsort(p); p2=list(inv)+[x+2*b for x in inv]
    return T.transpose(p2).reshape(9**b,9**b)
def ptco(Mp,b):
    # partial transpose on all co-range factors in paired ordering
    T=Mp.reshape((3,)*(4*b)); ax=list(range(4*b))
    for i in range(b):
        c=2*i+1; ax[c],ax[c+2*b]=ax[c+2*b],ax[c]
    return T.transpose(ax).reshape(9**b,9**b)
def lam(v,s,b,WR=None):
    Wp,Rp=WR or Wb(s,b)
    Wg=to_grouped(Wp,b); d=3**b
    v=v/np.linalg.norm(v)
    Vop=np.kron(v.reshape(d,1),np.eye(d))      # (ran x co) <- co : v (x) u
    D=Vop.conj().T@Wg@Vop
    Mg=Wg@Vop@np.linalg.inv(D)@Vop.conj().T@Wg
    MG=ptco(to_paired(Mg,b),b)
    ev=eigh((MG+MG.conj().T)/2,Rp,eigvals_only=True)
    return ev.min(),ev.max(),np.linalg.eigvalsh(D).min()
if __name__=='__main__':
  rng=np.random.default_rng(3)
  for s in (0.4,0.5):
      for b in (1,2):
          WR=Wb(s,b); best=-1; bestlo=1
          def f(x,sign):
              v=x[:3**b]+1j*x[3**b:]
              lo,hi,_=lam(v,s,b,WR); return -hi if sign>0 else lo
          for t in range(12 if b==2 else 30):
              x0=rng.normal(size=2*3**b)
              r=minimize(f,x0,args=(1,),method='Nelder-Mead' if b==1 else 'BFGS',options={'maxiter':3000})
              best=max(best,-r.fun)
              r2=minimize(f,x0,args=(-1,),method='Nelder-Mead' if b==1 else 'BFGS',options={'maxiter':3000})
              bestlo=min(bestlo,r2.fun)
          # structured: maximally entangled v on 2 sites
          extra=""
          if b==2:
              phi=np.zeros(9);phi[0]=phi[4]=phi[8]=1
              lo,hi,dm=lam(phi.astype(complex),s,b,WR); extra="  maxent v: [%.4f, %.4f] minD=%.4f"%(lo,hi,dm)
              ps=np.zeros(9);ps[1]=1;ps[3]=-1
              lo,hi,dm=lam(ps.astype(complex),s,b,WR); extra+="  singlet01: [%.4f, %.4f]"%(lo,hi)
          print("s=%.2f b=%d: sup_v lambda_max(M^G rel R) = %.6f ; inf_v lambda_min = %.6f%s"%(s,b,best,bestlo,extra),flush=True)
