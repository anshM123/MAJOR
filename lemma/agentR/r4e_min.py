"""min-version: min_{SR<=2} <psi|X(x)Y|psi> vs min(x2*y1, x1*y2) with x_r = min over SR<=r (PSD X,Y)."""
import numpy as np, sys, r4_mult as R
rng=np.random.default_rng(int(sys.argv[1])); R.rng=rng; d=int(sys.argv[2])
def srmin(X,dA,dB,r,starts=20): return -R.srnorm(-X,dA,dB,r,starts=starts)
def ment(d,U):
    return np.kron(np.eye(d),U)@(np.eye(d).reshape(-1)/np.sqrt(d))
def haar(d):
    Z=rng.standard_normal((d,d))+1j*rng.standard_normal((d,d)); return np.linalg.qr(Z)[0]
worst=10
for trial in range(int(sys.argv[3])):
    Ms=[]
    for _ in range(2):
        # X = I - c * (projector onto span of a few entangled vectors), c in [0,1]: PSD
        nv=rng.integers(1,3); V=np.array([ment(d,haar(d)) if rng.uniform()<.6 else (lambda v:v/np.linalg.norm(v))(rng.standard_normal(d*d)+1j*rng.standard_normal(d*d)) for _ in range(nv)]).T
        Q=np.linalg.qr(V)[0]; P=Q@Q.conj().T; Ms.append(np.eye(d*d)-rng.uniform(0.3,1)*P)
    X,Y=Ms
    x1,x2=srmin(X,d,d,1),srmin(X,d,d,2); y1,y2=srmin(Y,d,d,1),srmin(Y,d,d,2)
    Z=np.kron(X,Y).reshape(d,d,d,d,d,d,d,d).transpose(0,2,1,3,4,6,5,7).reshape(d**4,d**4)
    z2=srmin(Z,d*d,d*d,2,starts=30); bd=min(x2*y1,x1*y2)
    worst=min(worst,z2-bd)
    print(f"trial {trial}: min={z2:.6f} bound={bd:.6f} diff={z2-bd:+.2e}  x={x1:.3f},{x2:.3f} y={y1:.3f},{y2:.3f}",flush=True)
print("worst diff",worst)
