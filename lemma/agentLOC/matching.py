"""Matching-case logical quantities (user_notes/MATCHING.md) and their second-order forms.
a_T = ||P_T C||^2/S,  b_T = [2 sum_ab s_a^2 ||P_T(x_a y_b^dag)||^2 - ||P_T C||^2]/(3S),
lambda_+ = (alpha+beta)/2, alpha = sum_T (-2)^|T| a_T, beta = sum_T (-2)^|T| b_T  (Test A, all w=-2)."""
import numpy as np, itertools, sys
from sectors import fJ, Hsect
def logical(C,n):
    U,s,Vh=np.linalg.svd(C); s=s[:2]; X=U[:,:2]; Y=Vh[:2].conj().T; S=np.sum(s**2)
    HC=Hsect(fJ(X*s,Y,n),n)
    Hd={}
    for a in range(2):
        for b in range(2):
            Hd[(a,b)]=Hsect(fJ(s[a]*X[:,a:a+1],Y[:,b:b+1],n),n)
    a_T={T:HC[T]/S for T in HC}
    b_T={T:(2*sum(Hd[(a,b)][T] for a in range(2) for b in range(2))-HC[T])/(3*S) for T in HC}
    al=sum((-2.0)**len(T)*a_T[T] for T in a_T); be=sum((-2.0)**len(T)*b_T[T] for T in b_T)
    return a_T,b_T,(al+be)/2,S
def summary(C,n):
    a,b,lam,S=logical(C,n)
    p=sum(a[T] for T in a if len(T)==1)
    bk=np.zeros(n+1)
    for T in b: bk[len(T)]+=b[T]
    return p,bk,lam,S,b
if __name__=='__main__':
    from points import prodvec_point, padded2_point, to_XY
    from loclib import Point, fval
    for name,C,n in [('pv3',prodvec_point(3),3),('pad2_3',padded2_point(3),3)]:
        p,bk,lam,S,b=summary(C,n)
        print(name,'p',p,'b_k',np.round(bk,6),'lam+',lam,'f/(3S)',fval(C,n)/(3*S),'2/3-p',2/3-p,
              'identity resid', (2/3-p)-((2/3)*lam+sum((1-(-2.0)**k)/3*bk[k] for k in range(1,n+1))))
