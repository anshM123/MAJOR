"""qubit-level realizability test at one-excitation points.
V_q = rank<=2 qubit operators with all pair traces 0;  E_q = V_q cap {M = C sy^T antisymmetric}."""
import numpy as np, itertools, sys
n=int(sys.argv[1]); N=2**n
sy=np.array([[0,-1j],[1j,0]]); SY=sy
for _ in range(n-1): SY=np.kron(SY,sy)
def ptr2(C):
    T=C.reshape((2,)*2*n); out=[]
    for i,j in itertools.combinations(range(n),2):
        out.append(np.trace(np.trace(T,axis1=j,axis2=j+n),axis1=i,axis2=i+n-1).ravel())
    return np.concatenate(out)
def r(z): return np.concatenate([z.real,z.imag])
def cons(p):
    X=(p[:2*N]+1j*p[2*N:4*N]).reshape(N,2); Y=(p[4*N:6*N]+1j*p[6*N:]).reshape(N,2)
    return r(ptr2(X@Y.conj().T))
def Cof(p):
    X=(p[:2*N]+1j*p[2*N:4*N]).reshape(N,2); Y=(p[4*N:6*N]+1j*p[6*N:]).reshape(N,2); return X@Y.conj().T
def jac(F,p,h=1e-6):
    f0=F(p); J=np.zeros((len(f0),len(p)))
    for a in range(len(p)):
        dp=np.zeros(len(p)); dp[a]=h; J[:,a]=(F(p+dp)-F(p-dp))/(2*h)
    return J
def proj(F,p,it=60):
    for _ in range(it):
        rr=F(p)
        if np.linalg.norm(rr)<1e-14: break
        J=jac(F,p); p=p-np.linalg.lstsq(J,rr,rcond=1e-10)[0]
    return p,np.linalg.norm(F(p))
# onex point
rng=np.random.default_rng(0); Q=np.linalg.qr(rng.standard_normal((n,2)))[0]; u,w=Q[:,0],Q[:,1]
e=[np.zeros(N) for i in range(n)]; h=[np.zeros(N) for i in range(n)]
for i in range(n):
    e[i][int(''.join('1' if j==i else '0' for j in range(n)),2)]=1; h[i][int(''.join('0' if j==i else '1' for j in range(n)),2)]=1
z=sum(u[i]*e[i] for i in range(n)); b=sum(w[i]*h[i] for i in range(n)); a=sum(w[i]*e[i] for i in range(n)); v=-sum(u[i]*h[i] for i in range(n))
X0=np.column_stack([z,a]).astype(complex); Y0=np.column_stack([b,v]).astype(complex)
if len(sys.argv)>2 and sys.argv[2]=='pv':
    def qw(bits): x=np.zeros(N,complex); x[int(bits,2)]=1; return x
    X0=np.column_stack([qw('0'+'0'*(n-1)),qw('1'+'0'*(n-1))]); Y0=np.column_stack([qw('0'+'1'*(n-1)),qw('1'+'1'*(n-1))])
p0=np.concatenate([X0.real.ravel(),X0.imag.ravel(),Y0.real.ravel(),Y0.imag.ravel()])
C0=Cof(p0); M0=C0@SY.T
print('C0 slice',np.linalg.norm(cons(p0)),'antisym err',np.linalg.norm(M0+M0.T))
# linear maps on p: C-tangent
Jc=jac(lambda p: r(Cof(p).ravel()),p0)    # dC/dp
A=jac(cons,p0)
def symM(Cvec):   # Cvec real (2N^2) -> Sym(C sy^T) real
    C=(Cvec[:N*N]+1j*Cvec[N*N:]).reshape(N,N); M=C@SY.T; return r(((M+M.T)/2).ravel())
SymJ=np.array([symM(Jc[:,k]) for k in range(Jc.shape[1])]).T
# Zariski tangent of E_q in C-space: image under Jc of ker[A; SymJ]
K=np.linalg.svd(np.vstack([A,SymJ]))[2]; s=np.linalg.svd(np.vstack([A,SymJ]),compute_uv=False)
rk=int(np.sum(s>1e-7*s[0])); Kz=K[rk:].T
Tz=Jc@Kz; U,ss,_=np.linalg.svd(Tz,full_matrices=False); Tz=U[:,ss>1e-7*ss[0]]
print('Zariski tangent dim of E_q (C-space):',Tz.shape[1])
# V_q tangent dim
s2=np.linalg.svd(A,compute_uv=False); rkA=int(np.sum(s2>1e-7*s2[0])); KA=np.linalg.svd(A)[2][rkA:].T
TV=Jc@KA; U,ss,_=np.linalg.svd(TV,full_matrices=False); print('Zariski tangent dim of V_q:',int(np.sum(ss>1e-7*ss[0])))
# generic tangent spaces of E_q at nearby points (Newton in antisymmetric param x1,x2)
def Fx(q):
    x1=q[:N]+1j*q[N:2*N]; x2=q[2*N:3*N]+1j*q[3*N:]; C=(np.outer(x1,x2)-np.outer(x2,x1))@SY; return r(ptr2(C))
def Cx(q):
    x1=q[:N]+1j*q[N:2*N]; x2=q[2*N:3*N]+1j*q[3*N:]; return r(((np.outer(x1,x2)-np.outer(x2,x1))@SY).ravel())
# x-param of C0: M0 = x1 x2^T - x2 x1^T ; find via p0 relation C0 = (x1^x2) SY  -> M0 = C0 SY^T ... SY^T SY? SY real-symmetric? use lstsq Newton from random fit
Ms=M0  # antisymmetric
# decompose antisym rank2 M = x1 x2^T - x2 x1^T: take x1,x2 spanning column space
Uq,sq,Vq=np.linalg.svd(Ms); B=Uq[:,:2]; c=B.conj().T@Ms@B.conj()   # Ms = B c B^T, c 2x2 antisym
x1=B[:,0]*c[0,1]; x2=B[:,1]
# check C = (x1 x2^T - x2 x1^T) SY^{-T}... we need C0 = Mx SY with Mx antisym: Mx = C0 SY^{-1}
Mx=C0@np.linalg.inv(SY); Uq,sq,Vq=np.linalg.svd(Mx); B=Uq[:,:2]; c=B.conj().T@Mx@B.conj(); x1=B[:,0]*c[0,1]; x2=B[:,1]
q0=np.concatenate([x1.real,x1.imag,x2.real,x2.imag]); print('x-param check',np.linalg.norm(Cx(q0)-r(C0.ravel())),'slice',np.linalg.norm(Fx(q0)))
lims=[]
for trial in range(6):
    d=rng.standard_normal(len(q0)); d/=np.linalg.norm(d)
    T_list=[]
    for eps in [1e-2,1e-3,1e-4]:
        q,res=proj(Fx,q0+eps*d)
        Jq=jac(Fx,q); sv=np.linalg.svd(Jq,compute_uv=False); rq=int(np.sum(sv>1e-6*sv[0]))
        Kq=np.linalg.svd(Jq)[2][rq:].T; Tq=jac(Cx,q)@Kq; U,ss,_=np.linalg.svd(Tq,full_matrices=False); Tq=U[:,ss>1e-6*ss[0]]
        T_list.append(Tq)
    # principal angles between eps=1e-3 and 1e-4 tangent spaces, and containment in Tz
    a1=np.linalg.svd(T_list[1].T@T_list[2],compute_uv=False)
    cont=np.linalg.norm(T_list[2]-Tz@(Tz.T@T_list[2]))
    lims.append(T_list[2]); print(' trial',trial,'dim',T_list[2].shape[1],'conv(min cos)',a1.min(),'outside Zariski',cont)
Ls=np.hstack(lims); ss=np.linalg.svd(Ls,compute_uv=False); print('span of limiting tangent spaces dim', int(np.sum(ss>1e-4*ss[0])))
# pairwise distinctness of limits
for i in range(len(lims)):
    print('  ', [round(float(np.linalg.svd(lims[i].T@lims[j],compute_uv=False).min()),4) for j in range(len(lims))])
np.save('qreal_%d_%s.npy'%(n,sys.argv[2] if len(sys.argv)>2 else 'onex'),dict(Tz=Tz,lims=lims),allow_pickle=True)

# ---- second-order cones inside Zariski tangent Tz ----
Jx=jac(Fx,q0); Jcx=jac(Cx,q0)
sx=np.linalg.svd(Jx,compute_uv=False); Ux=np.linalg.svd(Jx)[0][:,:int(np.sum(sx>1e-7*sx[0]))]
UA=np.linalg.svd(A)[0][:,:rkA]
def toX(cv):  return np.linalg.lstsq(Jcx,cv,rcond=1e-10)[0]
def toP(cv):  return np.linalg.lstsq(Jc,cv,rcond=1e-10)[0]
def qE(cv):
    qd=toX(cv); y=Fx(qd); return y-Ux@(Ux.T@y)
def qV(cv):
    pd=toP(cv); X=(pd[:2*N]+1j*pd[2*N:4*N]).reshape(N,2); Y=(pd[4*N:6*N]+1j*pd[6*N:]).reshape(N,2)
    y=r(ptr2(X@Y.conj().T)); return y-UA@(UA.T@y)
# on limiting tangent spaces both should vanish
for L in lims[:3]:
    c=L@rng.standard_normal(L.shape[1]); c/=np.linalg.norm(c)
    print('on limit tangent: |qE|',np.linalg.norm(qE(c)),' |qV|',np.linalg.norm(qV(c)))
for t in range(3):
    c=Tz@rng.standard_normal(Tz.shape[1]); c/=np.linalg.norm(c)
    print('random Zariski dir: |qE|',np.linalg.norm(qE(c)),' |qV|',np.linalg.norm(qV(c)))
# dimension of zero set of qV restricted to Tz: Newton-project random points of Tz onto {qV=0}
def proj_cone(qf,y0,it=80):
    y=y0.copy()
    for _ in range(it):
        val=qf(Tz@y)
        if np.linalg.norm(val)<1e-12: break
        Jy=jac(lambda yy: qf(Tz@yy),y,1e-6); y=y-np.linalg.lstsq(Jy,val,rcond=1e-9)[0]; y/=np.linalg.norm(y)
    return y,np.linalg.norm(qf(Tz@y))
for name,qf in [('V',qV),('E',qE)]:
    for t in range(3):
        y,res=proj_cone(qf,rng.standard_normal(Tz.shape[1]))
        Jy=jac(lambda yy: qf(Tz@yy),y,1e-6); sv=np.linalg.svd(Jy,compute_uv=False); rk=int(np.sum(sv>1e-6*sv[0]))
        other=qE if name=='V' else qV
        print(f' cone {name}: res {res:.1e}  local dim {Tz.shape[1]-rk}  |other quadric| {np.linalg.norm(other(Tz@y)):.2e}')
