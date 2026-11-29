import numpy as np
from core import *
rng = np.random.default_rng(0)
# explicit partial trace check k=2
k=2
C = rng.standard_normal((9,9))+1j*rng.standard_normal((9,9))
T = C.reshape(3,3,3,3)  # r1 r2 c1 c2
t1 = sum(T[a,:,a,:] for a in range(3)); t2 = sum(T[:,a,:,a] for a in range(3)); t12 = np.trace(C)
qe = np.linalg.norm(C)**2 - 0.5*np.linalg.norm(t1)**2 - 0.5*np.linalg.norm(t2)**2 + 0.25*abs(t12)**2
print('q explicit vs code', qe, q_val(C,2))
# gradient check of q
for k in (2,3):
    n=3**k
    C = rng.standard_normal((n,n))+1j*rng.standard_normal((n,n))
    q,G = q_and_grad(C,k)
    E = rng.standard_normal((n,n))+1j*rng.standard_normal((n,n)); h=1e-6
    fd = (q_val(C+h*E,k)-q_val(C-h*E,k))/(2*h)
    print('grad check k',k, fd, 2*np.real(np.vdot(G,E)))
# nu3 grad check
k=3; F,A = rand_FA(k,rng)
res = nu3_and_grads(F,k)
E = rng.standard_normal(F.shape)+1j*rng.standard_normal(F.shape); h=1e-6
rp = nu3_and_grads(F+h*E,k); rm = nu3_and_grads(F-h*E,k)
for i in range(k): print('nu3 grad', (rp[i][0]-rm[i][0])/(2*h), 2*np.real(np.vdot(res[i][1],E)))
# reduced op trace
P = proj(F); print('trace rho', [np.trace(reduced(P,k,i)).real for i in range(k)])
# r >= 0 random k=2,3 (general rank-2 as well as full-rank random)
for k in (2,3):
    m = min(r_val(np.dot(*[x for x in (lambda F,A:(F,A.conj().T))(*rand_FA(k,rng))]),k) for _ in range(200))
    print('min r random rank2 k',k,m)
