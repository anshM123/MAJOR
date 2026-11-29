"""DPS test: is Z on C^2 (x) C^dB separable?  k-symmetric extension on the qubit side + PPT.
Returns optimal t of: Z + t I/(2dB)-shift ... we solve max t s.t. (1-t) Z + t I/N has a PPT k-ext.
(t<=0 => entangled certificate at level k)."""
import numpy as np, cvxpy as cp, itertools
from math import comb

def sym_basis(k):
    # isometry from Sym^k(C^2) (dim k+1) into (C^2)^{⊗k}
    V = np.zeros((2**k, k+1))
    for idx in range(2**k):
        bits = [(idx >> (k-1-j)) & 1 for j in range(k)]
        w = sum(bits)
        V[idx, w] = 1.0
    V = V / np.linalg.norm(V, axis=0)
    return V

def ptrace_last_qubits(M, k, dB, keep=1):
    pass

def dps(Z, dB, k=3, solver='CLARABEL'):
    Z = Z / np.trace(Z).real
    N = 2*dB
    V = sym_basis(k)          # 2^k x (k+1)
    P = np.kron(V, np.eye(dB))  # (2^k dB) x ((k+1) dB)
    m = (k+1)*dB
    om = cp.Variable((m, m), hermitian=True)
    t = cp.Variable()
    full = P @ om @ P.T     # on R1..Rk ⊗ B
    # reduce to R1 ⊗ B: trace out R2..Rk
    dims = [2]*k + [dB]
    def ptr(X, keep):
        # partial trace over subsystems not in keep, using cvxpy partial_trace iteratively
        cur = X; curdims = list(dims)
        for s in reversed(range(len(dims))):
            if s not in keep:
                cur = cp.partial_trace(cur, curdims, axis=s)
                curdims.pop(s)
        return cur, curdims
    red, rd = ptr(full, keep=[0, k])
    target = (1 - t) * Z + t * np.eye(N) / N
    cons = [om >> 0, red == target]
    # PPT across R1..Rj | rest for j=1..k  (transpose first j qubits)
    for j in range(1, k+1):
        cons.append(cp.partial_transpose(full, dims, axis=0) >> 0 if j == 1 else
                    _pt_many(full, dims, list(range(j))) >> 0)
    prob = cp.Problem(cp.Maximize(-t), cons)
    prob.solve(solver=solver)
    return -t.value if t.value is not None else None, prob.status

def _pt_many(X, dims, axes):
    for a in axes:
        X = cp.partial_transpose(X, dims, axis=a)
    return X
