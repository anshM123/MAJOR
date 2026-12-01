"""Agent STI2 library: n=2 rank-2 operators as 9x9 matrices C = U V^dag (rows: site1 (x) site2).
Exact n=2 identity:  R_2 = 1 - s(b1+b2) - s^2 tau,  tau = |Tr C|^2/|C|^2,  b_i = q_1(Tr_i C)/|C|^2."""
import numpy as np
S = 0.4; MU2 = 0.36/3; MU3 = 0.216/3
I3 = np.eye(3)

def T1(C):  # trace over site 1 -> operator on site 2
    return np.einsum('ajak->jk', C.reshape(3,3,3,3))
def T2(C):  # trace over site 2 -> operator on site 1
    return np.einsum('jaka->jk', C.reshape(3,3,3,3))

def quants(C):
    N = np.vdot(C,C).real; t = np.trace(C)
    A = T1(C); B = T2(C)
    b1 = (np.vdot(A,A).real - S*abs(t)**2)/N
    b2 = (np.vdot(B,B).real - S*abs(t)**2)/N
    tau = abs(t)**2/N
    R = 1 - S*(b1+b2) - S*S*tau
    return dict(N=N, b1=b1, b2=b2, tau=tau, R=R)

def q2(C):
    """direct q_2 for checking"""
    N = np.vdot(C,C).real; A=T1(C); B=T2(C); t=np.trace(C)
    return N - S*(np.vdot(A,A).real+np.vdot(B,B).real) + S*S*abs(t)**2

def grads(C):
    """Wirtinger gradients d/dCbar of N, b1, b2, tau."""
    q = quants(C); N=q['N']; t=np.trace(C)
    A=T1(C); B=T2(C); I9=np.eye(9)
    gtau = t*I9/N - q['tau']*C/N
    gb1 = (np.kron(I3,A) - S*t*I9)/N - q['b1']*C/N
    gb2 = (np.kron(B,I3) - S*t*I9)/N - q['b2']*C/N
    return q, dict(tau=gtau, b1=gb1, b2=gb2)

# ---------------- overlap with the equality set (n=2)
def _best_theta(X, fine=40):
    """X (M,3,3): maximise lam1+lam2 of Herm(e^{i th}X) over th. Returns val, P(M,3,3), th."""
    ths = np.linspace(0,2*np.pi,49)[:-1]
    E = np.exp(1j*ths)[None,:,None,None]; Xb = X[:,None]
    H = (E*Xb + np.conj(E)*np.conj(np.swapaxes(Xb,-1,-2)))/2
    w = np.linalg.eigvalsh(H); f = w[...,1]+w[...,2]
    th = ths[np.argmax(f,1)]; st = ths[1]-ths[0]; lo=th-st; hi=th+st
    def ev(m):
        e=np.exp(1j*m)[:,None,None]; Hm=(e*X+np.conj(e)*np.conj(np.swapaxes(X,-1,-2)))/2
        return Hm
    for _ in range(fine):
        m1=lo+(hi-lo)/3; m2=hi-(hi-lo)/3
        w1=np.linalg.eigvalsh(ev(m1)); w2=np.linalg.eigvalsh(ev(m2))
        bt = (w1[:,1]+w1[:,2]) < (w2[:,1]+w2[:,2])
        lo=np.where(bt,m1,lo); hi=np.where(bt,hi,m2)
    th=(lo+hi)/2; ww,V=np.linalg.eigh(ev(th))
    P=np.einsum('mpk,mqk->mpq',V[:,:,1:],V[:,:,1:].conj())
    return ww[:,1]+ww[:,2], P, th

def overlap2(C, starts=10, iters=60, rng=None, warm=None):
    """sup over E = (P (x) aa^dag)/sqrt2 (either site order) of |<E,C>|^2/|C|^2 ; returns (val, F) with F the
    unnormalised maximiser P(x)aa^dag as a 9x9 matrix (so val = |Tr(F C)|^2/(2N))."""
    if rng is None: rng=np.random.default_rng(1)
    N=np.vdot(C,C).real; T=C.reshape(3,3,3,3)
    best=(-1,None)
    for site in (0,1):
        Tm = T if site==0 else T.transpose(1,0,3,2)   # P-site first
        A=[np.eye(3,dtype=complex)[k] for k in range(3)]
        for _ in range(starts):
            v=rng.standard_normal(3)+1j*rng.standard_normal(3); A.append(v/np.linalg.norm(v))
        if warm is not None and warm[0]==site: A.append(warm[1])
        a=np.array(A)
        for it in range(iters):
            X=np.einsum('ms,psqt,mt->mpq',a.conj(),Tm,a)
            val,P,th=_best_theta(X, fine=14)
            M=np.einsum('mqp,psqt->mst',P,Tm)
            e=np.exp(1j*th)[:,None,None]
            H=(e*M+np.conj(e)*np.conj(np.swapaxes(M,-1,-2)))/2
            w,Uv=np.linalg.eigh(H); a=Uv[:,:,-1]
        X=np.einsum('ms,psqt,mt->mpq',a.conj(),Tm,a)
        val,P,th=_best_theta(X)
        k=int(np.argmax(val)); v=val[k]**2/2/N
        if v>best[0]:
            aa=np.outer(a[k],a[k].conj())
            F = np.kron(P[k],aa) if site==0 else np.kron(aa,P[k])
            best=(v,F,(site,a[k]))
    return best

def d2(C, **kw):
    v,F,w=overlap2(C,**kw); return 1-v, F, w

def grad_d2(C, F):
    N=np.vdot(C,C).real; z=np.trace(F@C)   # Tr(F C) = vec(F^dag)^dag vec(C) with F hermitian
    ov=abs(z)**2/(2*N)
    # d|Tr(FC)|^2/dCbar: Tr(FC)=sum_{ij} F_ji C_ij = <F^T conj?>  -> write z = sum conj(G_ij) C_ij with G = F^dag^T... 
    Gz = F.conj().T.conj()   # placeholder (fixed below)
    return ov, z

def C_of(x):
    U=(x[:18]+1j*x[18:36]).reshape(9,2); V=(x[36:54]+1j*x[54:72]).reshape(9,2)
    return U@V.conj().T, U, V

def real_grad(G, U, V):
    """Wirtinger G = df/dCbar -> real gradient wrt x (U real, U imag, V real, V imag)."""
    gU = 2*(G@V); gV = 2*(G.conj().T@U)
    return np.concatenate([gU.real.ravel(), gU.imag.ravel(), gV.real.ravel(), gV.imag.ravel()])
