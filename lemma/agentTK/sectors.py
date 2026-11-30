"""click-sector form: H_K(X) = sum_{J>=K} (-1)^{|J-K|} 3^{-|J|} ||Tr_J X||^2  (exactly-K click weight).
For rank-2 X = A B^dag, ||Tr_J X||^2 = Tr(rho^A_{J,aux} rho^B_{J,aux}^T-ish) via marginals."""
import numpy as np, itertools
def fJ(A,Bm,n):
    """||Tr_J (A B^dag)||^2 for all J (dict), A,B: D x r"""
    r=A.shape[1]; TA=A.reshape((3,)*n+(r,)); TB=Bm.reshape((3,)*n+(r,))
    out={}
    for k in range(n+1):
        for J in itertools.combinations(range(n),k):
            Jc=[i for i in range(n) if i not in J]
            # Tr_J X = sum_{j in J-indices} A[j, a, r] conj B[j, b, r]  -> G_A = <A_{.,a,r}, A_{.,a',r'}> over J-complement? use Gram on J^c
            a=np.moveaxis(TA,list(J),list(range(k))).reshape(3**k,-1,r)   # (J, Jc, r)
            b=np.moveaxis(TB,list(J),list(range(k))).reshape(3**k,-1,r)
            # ||sum_{j,r} a[j,:,r] b[j,:,r]^dag||^2 = sum_{j,r,j',r'} <a_{j'r'},a_{jr}> <b_{jr},b_{j'r'}>
            Ga=np.einsum('jar,kas->jrks',a,a.conj()); Gb=np.einsum('jar,kas->jrks',b,b.conj())
            out[J]=np.real(np.sum(Ga*Gb.conj()))
    return out
def Hsect(f,n):
    H={}
    for K in f:
        s=0.
        for J in f:
            if set(K)<=set(J): s+=(-1)**(len(J)-len(K))*3.0**(-len(J))*f[J]
        H[K]=s
    return H
def sector_report(s,x1,y1,x2,y2,n,SB=None):
    A=np.column_stack([s[0]*x1,s[1]*x2]); Bm=np.column_stack([y1,-y2])
    fE=fJ(A,Bm,n); HE=Hsect(fE,n)
    Hk=np.zeros(n+1)
    for K,v in HE.items(): Hk[len(K)]+=v
    fC=fJ(A,np.column_stack([y1,y2]),n)
    S1=sum(fC[(i,)] for i in range(n)); S=s[0]**2+s[1]**2
    sumI=sum((1-(-2.0)**k)*Hk[k] for k in range(1,n+1))
    N=sum((2.0**k-1)*Hk[k] for k in range(2,n+1,2))
    out=dict(S=S,S1=S1,Hk=Hk,sumI=sumI,N=N)
    if SB is not None: out['idD']=2*S-2*SB-sumI-S1
    return out
