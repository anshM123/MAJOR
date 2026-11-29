"""Is W_{1/2} (x) Y 2-bp for random 2-bp Y = H - m2(H) I (H random Hermitian on dxd)?"""
import numpy as np, sys, r4_mult as R
rng=np.random.default_rng(int(sys.argv[1])); R.rng=rng
def srmin(X,dA,dB,r,starts=30): return -R.srnorm(-X,dA,dB,r,starts=starts)
dy=int(sys.argv[3]); om=np.eye(3).reshape(-1)/np.sqrt(3); W=np.eye(9)-1.5*np.outer(om,om)
worst=1
for trial in range(int(sys.argv[2])):
    G=rng.standard_normal((dy*dy,dy*dy))+1j*rng.standard_normal((dy*dy,dy*dy)); H=(G+G.conj().T)/2
    if rng.uniform()<0.5:  # make it more 'entangled-negative': subtract a big multiple of a random entangled projector
        phi=rng.standard_normal(dy*dy)+1j*rng.standard_normal(dy*dy); phi/=np.linalg.norm(phi); H=H-8*np.outer(phi,phi.conj())
    m2=srmin(H,dy,dy,2,starts=40); Y=H-m2*np.eye(dy*dy)
    ev=np.linalg.eigvalsh(Y)[0]
    D=3*dy
    Z=np.kron(W,Y).reshape(3,3,dy,dy,3,3,dy,dy).transpose(0,2,1,3,4,6,5,7).reshape(D*D,D*D)
    z2=srmin(Z,D,D,2,starts=40)
    worst=min(worst,z2/np.linalg.norm(Y,2))
    print(f"trial {trial}: lam_min(Y)={ev:+.3f} m2(Y)=0  m2(W x Y)/||Y||={z2/np.linalg.norm(Y,2):+.3e}",flush=True)
print("worst",worst)
