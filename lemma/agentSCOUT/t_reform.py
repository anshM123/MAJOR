"""Task 1: verify q(C) = <X(x)Y|(I-sF)^n (x) F_L|X(x)Y>, ||C||^2 = <X(x)Y|I (x) F_L|X(x)Y>,
and the sector expansion q/r^n = sum_T (7/3)^|T| (w_S(T)-w_A(T)), in random gauges."""
import numpy as np
import sys; sys.path.insert(0, "/home/user/MAJOR/lemma/agentSCOUT")
from scout import *
rng = np.random.default_rng(0)
for n in (1, 2, 3):
    D = 3**n
    for trial in range(3):
        U = rng.standard_normal((D,2))+1j*rng.standard_normal((D,2)); V = rng.standard_normal((D,2))+1j*rng.standard_normal((D,2))
        C = U@V.conj().T
        qd = q_direct(C, n); nd = np.vdot(C,C).real
        G = rng.standard_normal((2,2))+1j*rng.standard_normal((2,2))   # random gauge
        X = U@G; Y = V@np.linalg.inv(G).conj().T
        assert np.allclose(X@Y.conj().T, C)
        q1 = q_XY(X, Y, n); q2 = q_XY(X, Y, n, conjY=True)
        n1 = norm_XY(X, Y); 
        wS, wA = sector_weights(X, Y, n)
        qs = sum((7/3)**len(T)*(wS[T]-wA[T]) for T in wS)*0.6**n
        ns = sum(wS[T]-wA[T] for T in wS)
        tot = sum(wS.values())+sum(wA.values())
        print(f"n={n} q_direct={qd:.10f} q_XY={q1.real:.10f}{q1.imag:+.1e}i (conjY: {q2.real:.4f})  "
              f"||C||^2={nd:.8f} XY:{n1.real:.8f}  sector q={qs:.10f} sector norm={ns:.8f}  "
              f"total w={tot:.6f} vs |X|^2|Y|^2={np.linalg.norm(X)**2*np.linalg.norm(Y)**2:.6f}")
