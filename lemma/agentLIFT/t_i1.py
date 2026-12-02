# AMAH_1 proof check: || S^1/2 G R^1/2 ||_1 <= sqrt(Tr R Pu)Tr... chain, random + adversarial (real/complex), d=3
import numpy as np
rng=np.random.default_rng(0)
def rpsd(d,r): X=rng.standard_normal((d,r))+1j*rng.standard_normal((d,r)); return X@X.conj().T
def msqrt(M): w,V=np.linalg.eigh(M); return (V*np.sqrt(np.clip(w,0,None)))@V.conj().T
worst=9; worstI1=9
for tr in range(20000):
    d=3
    u0=rng.standard_normal(d)+1j*rng.standard_normal(d); u0/=np.linalg.norm(u0)
    v0=rng.standard_normal(d)+1j*rng.standard_normal(d)
    if tr%4==0: v0=v0-np.vdot(u0,v0)*u0+0.3*u0*np.exp(1j*rng.uniform(0,6))
    v0/=np.linalg.norm(v0)
    R=rpsd(d,rng.integers(1,4)); S=rpsd(d,rng.integers(1,4))
    if tr%3==0: R=R+5*np.outer(u0,u0.conj())
    c=np.vdot(u0,v0); s=np.sqrt(max(1-abs(c)**2,0))
    G=np.outer(v0,u0.conj())-c*np.eye(d)
    lhs=np.linalg.svd(msqrt(S)@G@msqrt(R),compute_uv=False).sum()
    Pu=np.eye(d)-np.outer(u0,u0.conj()); Pv=np.eye(d)-np.outer(v0,v0.conj())
    W=np.sqrt(max(np.trace(R).real*np.trace(S).real-np.trace(R@S).real,0))
    rhs=np.sqrt(np.trace(R@Pu).real*np.trace(S@Pv).real)+s*W
    worst=min(worst,(rhs-lhs)/rhs)
    # I1 intermediate
    e2=(v0-c*u0)/s; beta=(u0-np.conj(c)*v0)/s
    P3=np.eye(d)-np.outer(u0,u0.conj())-np.outer(e2,e2.conj())
    I1=np.sqrt(np.vdot(e2,S@e2).real*np.vdot(beta,R@beta).real)+abs(c)*np.sqrt(np.trace(P3@S).real*np.trace(P3@R).real)
    worstI1=min(worstI1,(rhs-I1)/rhs)
    assert lhs<=I1+1e-9, (lhs,I1)
print('min rel slack AMAH_1',worst,' min rel slack of I1 bound',worstI1)
