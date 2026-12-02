# QI test: sum_j || A_sym^(j) ||_1^2 >= 1 + 2|eps|^2, A^(j) = M0^T sy M1 (4x4, M = 2x4 reshaping of u across j|kl), A_sym=(A+A^T)/2
# also checks F_j(q) >= ||A_sym^(j)||_1^2 for random q, and RS <=> sum_j F(theta rho+, rho-) >= 1+2|eps|^2
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rslib import *
Y3=np.kron(np.kron(Y,Y),Y)
def Mj(u,j): return np.moveaxis(u.reshape(2,2,2),j,0).reshape(2,4)
def Asym(u0,u1,j):
    A=Mj(u0,j).T@Y@Mj(u1,j); return (A+A.T)/2
def qi_val(u0,u1):
    eps=u0@Y3@u1
    s=sum(np.linalg.svd(Asym(u0,u1,j),compute_uv=False).sum()**2 for j in range(3))
    return s-1-2*abs(eps)**2
def fid(a,b):  # qubit Bloch vectors
    return 0.5*(1+a@b+np.sqrt(max(0,1-a@a))*np.sqrt(max(0,1-b@b)))
if __name__=='__main__':
    rng=np.random.default_rng(0); worst=9; worst2=9
    for t in range(2000):
        Z=rng.standard_normal((8,2))+1j*rng.standard_normal((8,2)); Q,_=np.linalg.qr(Z); u0,u1=Q[:,0],Q[:,1]
        worst=min(worst,qi_val(u0,u1))
        psi=psi_of(u0,u1)
        for j in range(3):
            R=Rmat(psi,j); a=R[1:,0]; T=R[1:,1:]; q=rng.standard_normal(3); q/=np.linalg.norm(q)
            F=fid(-(a+T@q),a-T@q); worst2=min(worst2, F-np.linalg.svd(Asym(u0,u1,j),compute_uv=False).sum()**2)
    print('QI random min', worst, '  F_j(q)-||Asym||_1^2 min', worst2)
