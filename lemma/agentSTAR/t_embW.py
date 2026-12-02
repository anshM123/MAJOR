"""(*_A) and (*_plane) on OV-tight states embedded in a generic 2-dim subspace F of B."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from slib import *
from vplaneA import VA
from vplane import Vplane, Vq
rng = np.random.default_rng(11)
for t in range(6):
    # W-class pure state on L x B' x C (qubits): a|100>+b|010>+c|001>, then rho_LB' tight for OV
    a, b, c = rng.random(3) + 0.1; nrm = np.sqrt(a*a+b*b+c*c); a, b, c = a/nrm, b/nrm, c/nrm
    psi = np.zeros((2, 2, 2), complex); psi[1, 0, 0] = a; psi[0, 1, 0] = b; psi[0, 0, 1] = c
    # random local unitaries on L and B' to make it generic
    U = np.linalg.qr(rng.standard_normal((2, 2)) + 1j*rng.standard_normal((2, 2)))[0]
    F = np.linalg.qr(rng.standard_normal((3, 2)) + 1j*rng.standard_normal((3, 2)))[0]  # isometry B' -> B
    P = np.einsum('ml,lbc,ab->mac', U, psi, F)
    s = sigma(P); Cs = [conc(P, p) for p in PL]; L = sum(x*x for x in Cs)
    sF = compF(s, F); print(f'C(sigma_F)^2 {C4(sF)**2:.6f}  sumC2 {L:.6f}  Vq(sigma_F) {Vq(sF):.6f}  V_A {VA(s, Cs, rng):.6f}  V_plane {Vplane(s, rng):.6f}', flush=True)
