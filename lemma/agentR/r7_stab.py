"""Is W_{1/2} (x) Y 2-block-positive for every 2-block-positive Y?  (Would give EP_k for all k by induction.)
Y = I - lam |phi><phi|, phi Schmidt rank 3 on 3x3, lam = 1/(mu1^2+mu2^2) so m2(Y)=0; also Y = W_s (x) ... ."""
import numpy as np, sys, r4_mult as R
rng=np.random.default_rng(int(sys.argv[1])); R.rng=rng
def srmin(X,dA,dB,r,starts=30): return -R.srnorm(-X,dA,dB,r,starts=starts)
d=3; om=np.eye(d).reshape(-1)/np.sqrt(d); W=np.eye(9)-1.5*np.outer(om,om)
print("m1(W),m2(W)",srmin(W,3,3,1),srmin(W,3,3,2))
worst=1
for trial in range(int(sys.argv[2])):
    mu=np.sort(rng.uniform(0.2,1,3))[::-1]; mu/=np.linalg.norm(mu)
    U=np.linalg.qr(rng.standard_normal((3,3))+1j*rng.standard_normal((3,3)))[0]; V=np.linalg.qr(rng.standard_normal((3,3))+1j*rng.standard_normal((3,3)))[0]
    phi=(U@np.diag(mu)@V.T).reshape(-1)
    lam=1/(mu[0]**2+mu[1]**2)
    Y=np.eye(9)-lam*np.outer(phi,phi.conj())
    y1,y2=srmin(Y,3,3,1),srmin(Y,3,3,2)
    Z=np.kron(W,Y).reshape(3,3,3,3,3,3,3,3).transpose(0,2,1,3,4,6,5,7).reshape(81,81)
    z2=srmin(Z,9,9,2,starts=40)
    worst=min(worst,z2)
    print(f"trial {trial}: mu={np.round(mu,3)} m1(Y)={y1:.4f} m2(Y)={y2:.2e}  m2(W x Y)={z2:+.6f}",flush=True)
print("worst",worst)
