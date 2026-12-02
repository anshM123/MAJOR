# Problem P: min over decompositions sum_j V_j V_j^+ = I_3 (V_j: 3x2), sum_j Lambda^2 V_j = e0^e1, of sum_j ||V_j^T G V_j||_F ; compare with ||G||_F
import sys; sys.path.insert(0,'.')
import numpy as np; from scipy.optimize import minimize
N=int(sys.argv[2]) if len(sys.argv)>2 else 4
def unit(p):
    Z=(p[:2*N*2*N]+1j*p[2*N*2*N:]).reshape(2*N,2*N); Q,_=np.linalg.qr(Z); return Q[:3,:]   # 3 x 2N, orthonormal rows
def wedge(V):  # Lambda^2 of 3x2: components (01),(02),(12)
    a,b=V[:,0],V[:,1]; return np.array([a[0]*b[1]-a[1]*b[0],a[0]*b[2]-a[2]*b[0],a[1]*b[2]-a[2]*b[1]])
def obj(p,G,mu):
    K=unit(p); Vs=[K[:,2*j:2*j+2] for j in range(N)]
    w=sum(wedge(V) for V in Vs); pen=np.linalg.norm(w-np.array([1,0,0]))**2
    return sum(np.linalg.norm(V.T@G@V) for V in Vs)+mu*pen, pen
rng=np.random.default_rng(int(sys.argv[1]))
for it in range(6):
    A=rng.standard_normal((3,3))+1j*rng.standard_normal((3,3)); G=A+A.T
    if it==0: G=np.eye(3,dtype=complex)
    best=(9e9,None)
    for s in range(6):
        p0=rng.standard_normal(2*(2*N)**2)
        for mu in [1,10,100,1000]:
            r=minimize(lambda p:obj(p,G,mu)[0],p0,method='L-BFGS-B',options={'maxiter':3000}); p0=r.x
        val,pen=obj(r.x,G,0)
        if val+1e3*pen<best[0]+1e3*(best[1] if best[1] is not None else 1e9): best=(val,pen)
    print('ratio min sum||G_j|| / ||G|| = %.4f   (pen %.1e)  sv(G)/|G|='%(best[0]/np.linalg.norm(G),best[1]),np.round(np.linalg.svd(G,compute_uv=False)/np.linalg.norm(G),3),flush=True)
