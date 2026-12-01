"""Strongest (d,beta)-induction at n=3 on the killers.
For each site i and Haar pair (x,y): C_U = <x|_i C|y>_i (n=2).  Loss l_U = R2(C_U)/mu2 - E2^mode(d(C_U),beta(C_U)),
where E2^mode is the best witness found by SLSQP seeded at C_U itself (so l_U >= 0, and l_U is a LOWER estimate of
the true loss; LB below is therefore an UPPER estimate of the strongest possible induced bound).
Exact identity 12 gives   LB_i/(mu3|C|^2) = R3/mu3 - (40/3) E[ l_U |C_U|^2 ]/|C|^2 ."""
import sys; sys.path.insert(0,'.'); sys.path.insert(0,'/home/user/MAJOR/lemma/agentSTI')
import numpy as np, time
from multiprocessing import Pool
import sti
from lib2 import *
from env3 import solve, verify
from ov2 import overlap

def x_of_C(C):
    u,s,vh=np.linalg.svd(C); U=u[:,:2]*np.sqrt(s[:2]); V=vh[:2].conj().T*np.sqrt(s[:2])
    return np.concatenate([U.real.ravel(),U.imag.ravel(),V.real.ravel(),V.imag.ravel()])

def bval(q,mode):
    b1,b2=q['b1'],q['b2']
    return {'max':max(b1,b2),'mean':(b1+b2)/2,'min':min(b1,b2),'eq':None}[mode]

def env_at(C, mode, nst=3, seed=0):
    """best witness R/mu2 with the same (d^2, beta_mode) as C. C itself is feasible."""
    C=C/np.sqrt(np.vdot(C,C).real); q=quants(C)
    D=1-overlap(C,starts=20,iters=60,rng=np.random.default_rng(5))[0]
    b1,b2=q['b1'],q['b2']
    # orient so that site with the extremal b is site "1" in the solver convention (b1 = B)
    if (mode=='max' and b2>b1) or (mode=='min' and b2<b1):
        C=C.reshape(3,3,3,3).transpose(1,0,3,2).reshape(9,9); q=quants(C)
    B=bval(q,mode); best=q['R']/MU2
    x0=x_of_C(C); rng=np.random.default_rng(seed)
    for t in range(nst):
        xs=x0 if t==0 else x0+0.3*rng.standard_normal(72)*np.linalg.norm(x0)/np.sqrt(72)
        try: x=solve(D,B,mode,xs,seed=seed+t)
        except Exception: continue
        ok,rep=verify(x,D,B,mode)
        if ok: best=min(best,rep['Rmu'])
    return dict(D=D,B=B,R=q['R']/MU2,E=best,b1=q['b1'],b2=q['b2'],tau=q['tau'])

def job(a):
    Cu,mode,seed=a
    return env_at(Cu,mode,seed=seed)

def families():
    k3=sti.ket; F={}
    F['GHZ3+']=sti.from_vecs([k3('000'),k3('111')],[k3('000'),k3('111')],3)
    F['GHZ3-']=sti.from_vecs([k3('000'),k3('111')],[k3('000'),-k3('111')],3)
    a=np.array([1,0,0],complex); b=np.array([0.5,np.sqrt(3)/2,0],complex)
    a3=np.kron(np.kron(a,a),a); b3=np.kron(np.kron(b,b),b)
    F['GSCI']=sti.from_vecs([a3,b3],[a3,b3],3)
    u=25*k3('000')+k3('200')+k3('020')+5*k3('012'); v=25*k3('111')+5*k3('201')+5*k3('021')+k3('112')
    aa=5*k3('000')+k3('011'); bb=5*k3('111')+k3('001')
    F['killer']=sti.from_vecs([u,v],[aa,bb],3)
    for kk in (5,10):
        x=kk*k3('000')-k3('110'); y=kk*k3('100')-k3('002')-k3('211')
        F['C_k%d'%kk]=sti.from_vecs([x,y],[x,y],3)
    return F

if __name__=='__main__':
    names=sys.argv[1].split(','); modes=sys.argv[2].split(','); K=int(sys.argv[3])
    sites=[int(s) for s in sys.argv[4].split(',')] if len(sys.argv)>4 else [0,1,2]
    F=families(); rng=np.random.default_rng(2024); xs,ys=sti.haar_pairs(K,rng)
    for name in names:
        C=F[name]; C=C/np.sqrt(sti.nrm2(C)); R3=sti.Rn(C)/sti.mu(3)
        for mode in modes:
            t=time.time(); line=[]
            for i in sites:
                CU=sti.contract_batch(C,i,xs,ys).reshape(K,9,9)
                w=np.einsum('kij,kij->k',CU.conj(),CU).real
                with Pool(4) as p: res=p.map(job,[(CU[k],mode,k) for k in range(K)],chunksize=2)
                l=np.array([r['R']-r['E'] for r in res]); Rr=np.array([r['R'] for r in res])
                # control: exact identity check  8E[R2 w]mu2 - b/15 = R3 mu3
                T=sti.ptrace(C,i); bi=sti.q(T)
                ident=(8*np.mean(Rr*w)*MU2-bi/15)/MU3
                loss=(40/3)*np.mean(l*w); se=(40/3)*np.std(l*w)/np.sqrt(K)
                LB=R3-loss
                line.append('site%d: LB/mu3=%.4f (+-%.3f) loss=%.4f  [MC identity check %.4f vs R3/mu3 %.4f] beta_i=%.3f'%(i,LB,se,loss,ident,R3,bi/15/MU3))
                np.savez('kill_%s_%s_s%d.npz'%(name,mode,i),res=np.array([[r[k] for k in ('D','B','R','E','b1','b2','tau')] for r in res]),w=w)
            print('%s mode=%s R3/mu3=%.4f  (%.0fs)'%(name,mode,R3,time.time()-t)); print('   '+'\n   '.join(line),flush=True)
