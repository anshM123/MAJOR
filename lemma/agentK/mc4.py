"""Full-support margin: min q_k(t,C)/|C|^2 over rank-2 C = U V^dag subject to nu3^{(l)} >= eps at every copy l,
for both ran C (U) and ran C^* (V).  nu3 = third eigenvalue of the copy-l reduced operator of the projector (trace 2)."""
import numpy as np, sys, mc_lib
from scipy.optimize import minimize
def nu3_and_grad(B, dims, l):
    m=B.shape[0]; k=len(dims); G=B.conj().T@B; Gi=np.linalg.inv(G); P=B@Gi@B.conj().T
    T=P.reshape(tuple(dims)*2); Tm=np.moveaxis(T,[l,k+l],[0,k]).reshape(dims[l],m//dims[l],dims[l],m//dims[l])
    red=np.einsum('aibi->ab',Tm); ev,W=np.linalg.eigh(red); w=W[:,-3]  # third largest
    wl=np.kron(np.kron(np.eye(int(np.prod(dims[:l]))),np.outer(w,w.conj())),np.eye(int(np.prod(dims[l+1:]))))
    X=(np.eye(m)-P)@wl@B@Gi
    return ev[-3], 2*X   # d nu = Re <2X, dB>
def run(k,t,eps,rng,starts=3,d=3):
    dims=[d]*k; m=d**k; f,unpack=mc_lib.make(dims,t)
    def cons(p):
        U,V=unpack(p); vals=[]; 
        for B in (U,V):
            for l in range(k): vals.append(nu3_and_grad(B,dims,l)[0]-eps)
        return np.array(vals)
    def cjac(p):
        U,V=unpack(p); J=[]
        for bi,B in enumerate((U,V)):
            for l in range(k):
                _,g=nu3_and_grad(B,dims,l); z=np.zeros(8*m)
                off=0 if bi==0 else 4*m
                z[off:off+2*m]=g.real.ravel(); z[off+2*m:off+4*m]=g.imag.ravel(); J.append(z)
        return np.array(J)
    best=(np.inf,None)
    for s in range(starts):
        p0=rng.standard_normal(8*m)
        r=minimize(f,p0,jac=True,method='SLSQP',constraints=[{'type':'ineq','fun':cons,'jac':cjac}],options={'maxiter':3000,'ftol':1e-14})
        if r.success or True:
            c=cons(r.x)
            if c.min()>-1e-6 and r.fun<best[0]: best=(r.fun,r.x)
    return best
if __name__=='__main__':
    k=int(sys.argv[1]); t=float(sys.argv[2]); st=int(sys.argv[3])
    rng=np.random.default_rng(k*100+int(100*t))
    for eps in [float(x) for x in sys.argv[4].split(",")]:
        b=run(k,t,eps,rng,starts=st)
        print(f'k={k} t={t} eps={eps}: constrained min = {b[0]:.6e}   ratio to eps = {b[0]/eps:.4f}   (1-2t)^k={(1-2*t)**k:.2e}',flush=True)
