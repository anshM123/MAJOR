"""Prop-2 family sigma on L x F (dim F = 2): sum_c h(e_c) = C(sigma_F)^2 = P3(F^perp).  Check: sup_n P3 > C^2 iff
V(sigma_F) > C^2, and the 2nd-order coefficient formula P3(n_theta) = C^2 + theta^2 [V2^F(f) (1-q) - (1-q) C^2] + ..."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tri import *
sys.path.insert(0, os.path.abspath('../agentSTAR'))
from vplane import Vq
rng = np.random.default_rng(17)
for t in range(8):
    if t < 4:
        r = 2 + t % 3; A = rng.standard_normal((2, 2, r)) + 1j*rng.standard_normal((2, 2, r))
    else:
        a, b, c = rng.random(3) + 0.1; A = np.zeros((2, 2, 2), complex); A[1, 0, 0] = a; A[0, 1, 0] = b; A[0, 0, 1] = c
    F = np.linalg.qr(rng.standard_normal((3, 2)) + 1j*rng.standard_normal((3, 2)))[0]
    P = normP(np.einsum('lbc,ab->lac', A, F)); sF = compF(sigma(P), F)
    s, _ = supP3(P, rng, starts=20); C2 = C4(sF)**2; vq = Vq(sF)
    print(f'{"generic" if t < 4 else "W-class"}: sumC2 {lhs(P):.7f} C(sigma_F)^2 {C2:.7f} supP3 {s:.7f} Vq(sigma_F) {vq:.7f}   supP3-C^2 {s-C2:+.2e}  V-C^2 {vq-C2:+.2e}')
