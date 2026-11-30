"""dense analysis n=3,4: where do extremal eigenvectors of T live (charge sector, S_n isotypic)."""
import numpy as np, itertools, time
from core import *
def perm_matrix_action(n):
    # returns list of (perm, index map) on grouped (r,c) flat indices
    S=strings(n); N=3**n
    acts=[]
    for p in itertools.permutations(range(n)):
        rp=np.ravel_multi_index(S[:,list(p)].T,(3,)*n)
        idx=(rp[:,None]*N+rp[None,:]).ravel()
        acts.append((p,idx))
    return acts
def cycle_type(p):
    seen=set();ct=[]
    for i in range(len(p)):
        if i in seen: continue
        l=0;j=i
        while j not in seen: seen.add(j); j=p[j]; l+=1
        ct.append(l)
    return tuple(sorted(ct,reverse=True))
# characters of S3, S4 by cycle type
chars={3:{'(3)':{(1,1,1):1,(2,1):1,(3,):1},'(2,1)':{(1,1,1):2,(2,1):0,(3,):-1},'(1,1,1)':{(1,1,1):1,(2,1):-1,(3,):1}},
 4:{'(4)':{(1,1,1,1):1,(2,1,1):1,(2,2):1,(3,1):1,(4,):1},
    '(3,1)':{(1,1,1,1):3,(2,1,1):1,(2,2):-1,(3,1):0,(4,):-1},
    '(2,2)':{(1,1,1,1):2,(2,1,1):0,(2,2):2,(3,1):-1,(4,):0},
    '(2,1,1)':{(1,1,1,1):3,(2,1,1):-1,(2,2):-1,(3,1):0,(4,):1},
    '(1,1,1,1)':{(1,1,1,1):1,(2,1,1):-1,(2,2):1,(3,1):1,(4,):-1}}}
import math
for n in (3,4):
    S=strings(n); N=3**n
    ch=np.array([[ (S[r]==a).sum()+(S[c]==a).sum() for a in range(3)] for r in range(N) for c in range(N)])
    acts=perm_matrix_action(n)
    for name,v in (("W",wstate(n)),("D2",dicke(n,2)),("GHZ",ghz(n))):
        T,A=dense_T(v,0.4)
        ev,U=np.linalg.eigh(T)
        Q=A.kernel_basis(); 
        # deflated top: eigenvalues of T on complement
        P=np.eye(N*N)-Q@Q.T
        evd=np.linalg.eigvalsh(P@T@P - 5*Q@Q.T)
        print(f"n={n} {name}: lam_min={ev[0]:.5f}  top on complement={evd[-1]:.5f}")
        for lab,vec,val in (("min",U[:,0],ev[0]),):
            w=np.abs(vec)**2; secs={}
            for k in np.nonzero(w>1e-6)[0]: secs[tuple(ch[k])]=secs.get(tuple(ch[k]),0)+w[k]
            iso={}
            for lam_,chi in chars[n].items():
                dim=chi[(1,)*n]
                pv=sum(chi[cycle_type(p)]*vec[idx] for p,idx in acts)*dim/math.factorial(n)
                iso[lam_]=round(float(np.vdot(pv,pv).real),4)
            print("   ",lab,"%.5f"%val,"charges",{k:round(x,3) for k,x in secs.items()},"isotypic",iso)
        # also: eigenvalue multiplicities of lowest few
        print("    lowest 6:",np.round(ev[:6],5))
        # top complement eigenvector
        evd2,Ud=np.linalg.eigh(P@T@P - 5*Q@Q.T); vec=Ud[:,-1]
        iso={}
        for lam_,chi in chars[n].items():
            dim=chi[(1,)*n]
            pv=sum(chi[cycle_type(p)]*vec[idx] for p,idx in acts)*dim/math.factorial(n)
            iso[lam_]=round(float(np.vdot(pv,pv).real),4)
        w=np.abs(vec)**2; secs={}
        for k in np.nonzero(w>1e-6)[0]: secs[tuple(ch[k])]=secs.get(tuple(ch[k]),0)+w[k]
        print("    top-compl %.5f"%evd2[-1],"charges",{k:round(x,3) for k,x in secs.items()},"isotypic",iso, "top6",np.round(evd2[-6:],5))
