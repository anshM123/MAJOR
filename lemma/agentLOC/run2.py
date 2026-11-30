import numpy as np, sys, time
from loclib import *
def sector_report(pt, tolz=1e-7):
    secs=sector_analysis(pt)
    Sall=span_coords(pt,pt.sym_dirs())   # in pt.K coords
    Ssym=pt.K@Sall                       # in param coords
    tot0=0
    for sec,(idx,K) in secs.items():
        k=K.shape[1]
        if k==0: print(sec,'ker 0'); continue
        Cd=pt.Cdot(K.T); Xd,Yd=pt.XY(K.T)
        Cf=Cd.reshape(k,-1); G=np.real(Cf.conj()@Cf.T)
        T1=[ptr(Cd,(i,),pt.n).reshape(k,-1) for i in range(pt.n)]
        HF=2*G-sum(np.real(t.conj()@t.T) for t in T1)
        WY=np.einsum('ij,bjr->bir',pt.W,Yd); M=np.real(np.einsum('air,bir->ab',Xd.conj(),WY)); H=HF+0.5*(M+M.T)
        # symmetry component in this sector: project sym directions onto sector params
        Ps=np.zeros_like(Ssym); Ps[idx]=Ssym[idx]
        Sk=K.T@Ps
        ev,_,_=gen_eig(H,G)
        rs=np.linalg.matrix_rank(Sk,1e-8) if Sk.size else 0
        nz=int(np.sum(np.abs(ev)<tolz)); tot0+=nz
        print(sec,'ker',k,'zero',nz,'sym-rank',rs,'min ev',np.round(ev[:min(6,k)],5), 'min nonzero', np.round(ev[nz] if nz<k else np.nan,5))
    print('total zero modes', tot0)
if __name__=='__main__':
    n=int(sys.argv[1]); seed=int(sys.argv[2]) if len(sys.argv)>2 else 0
    rng=np.random.default_rng(seed)
    Q=np.linalg.qr(rng.standard_normal((n,2)))[0]
    X0,Y0=onex(Q[:,0],Q[:,1])
    pt=Point(X0,Y0,n); pt.build_A(); pt.analyse()
    print('n',n,'rank A',pt.rank,'k',pt.k,'gnorm',pt.gnorm)
    sector_report(pt)
