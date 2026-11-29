"""Adversarial tests of SR-2 multiplicativity ||X(x)Y||_(2) = max(||X||_(2)||Y||_(1), ||X||_(1)||Y||_(2))."""
import numpy as np, sys
import r4_mult as R
rng=np.random.default_rng(int(sys.argv[1])); R.rng=rng
def proj_span(vecs):
    Q=np.linalg.qr(np.array(vecs).T)[0]; return Q@Q.conj().T
def ment(d,U=None):
    v=np.eye(d).reshape(-1)/np.sqrt(d)
    if U is not None: v=np.kron(np.eye(d),U)@v
    return v
def haar(d):
    Z=rng.standard_normal((d,d))+1j*rng.standard_normal((d,d)); return np.linalg.qr(Z)[0]
def rvec(n): v=rng.standard_normal(n)+1j*rng.standard_normal(n); return v/np.linalg.norm(v)
dA=int(sys.argv[2]); dB=int(sys.argv[3]); worst=0
gens=[lambda d: proj_span([ment(d,haar(d)),ment(d,haar(d))]),
      lambda d: proj_span([rvec(d*d) for _ in range(2)]),
      lambda d: proj_span([rvec(d*d) for _ in range(rng.integers(1,d*d))]),
      lambda d: np.eye(d*d)+3*rng.uniform(0,5)*np.outer(ment(d),ment(d)),
      lambda d: np.outer(ment(d),ment(d))*rng.uniform()+proj_span([rvec(d*d)]),
      lambda d: (lambda G: G@G.conj().T)(rng.standard_normal((d*d,d*d))*rng.uniform(0,1,(1,d*d))**4)]
for trial in range(int(sys.argv[4])):
    X=gens[rng.integers(len(gens))](dA); Y=gens[rng.integers(len(gens))](dB)
    X=X/np.trace(X).real; Y=Y/np.trace(Y).real
    x1,x2=R.srnorm(X,dA,dA,1),R.srnorm(X,dA,dA,2); y1,y2=R.srnorm(Y,dB,dB,1),R.srnorm(Y,dB,dB,2)
    Z=np.kron(X,Y).reshape(dA,dA,dB,dB,dA,dA,dB,dB).transpose(0,2,1,3,4,6,5,7).reshape((dA*dB)**2,(dA*dB)**2)
    z2=R.srnorm(Z,dA*dB,dA*dB,2,starts=40)
    bd=max(x2*y1,x1*y2); worst=max(worst,z2/bd)
    print(f"trial {trial}: ratio={z2/bd:.8f}  x1,x2,y1,y2={x1:.4f},{x2:.4f},{y1:.4f},{y2:.4f}",flush=True)
print("worst",worst)
