"""Margin SDP for a single anchor, via cvxpy + Clarabel (feasible for k <= 2).
t*(a) = max t  s.t.  X >= 0,  U(X) := P^*(W - Q_a - C^tau)P >= t I,  Lo(X) := W + Q_a + C^tau >= t I,
with C = Vt X Vt^*, Vt = conj(a)^perp (x) I, P = a^perp (x) I.  t* >= 0  <=>  strong completion exists
(Xiong Def 2.2 / Thm 2.3; the kernel condition B(a (x) H) = 0 is built into the parametrisation).
mode='ordinary' drops the lower constraint (ordinary CP+coCP completion, Xiong Def 2.2(a)).
"""
import numpy as np, cvxpy as cp
from ycore import *

def herm(M): return (M + M.H)/2

def margin_sdp(S, a, mode='strong', verbose=False, extra_lower=True):
    o = anchor_objects(S, a); N = S.N
    Vt = np.kron(o['Vbp'], np.eye(N)); P = np.kron(o['Vp'], np.eye(N))
    m = Vt.shape[1]
    X = cp.Variable((m, m), hermitian=True); t = cp.Variable()
    C = Vt @ X @ Vt.conj().T
    Ct = cp.partial_transpose(C, [N, N], 0)
    cons = [X >> 0]
    U = herm(P.conj().T @ (S.W - o['Q']) @ P - P.conj().T @ Ct @ P)
    cons.append(U - t*np.eye(P.shape[1]) >> 0)
    if mode == 'strong':
        Lo = herm(S.W + o['Q'] + Ct)
        cons.append(Lo - t*np.eye(N*N) >> 0)
    cons.append(t <= 1.0)
    pr = cp.Problem(cp.Maximize(t), cons)
    pr.solve(solver='CLARABEL', verbose=verbose)
    Xv = X.value
    return t.value, Xv, o, pr.status

def certify(S, o, Xv):
    """recompute the margins from X in numpy (independent of the solver)."""
    N = S.N
    Xv = (Xv + Xv.conj().T)/2
    w, V = np.linalg.eigh(Xv); Xp = (V*np.clip(w, 0, None)) @ V.conj().T   # project to PSD
    Vt = np.kron(o['Vbp'], np.eye(N)); P = np.kron(o['Vp'], np.eye(N))
    C = Vt @ Xp @ Vt.conj().T; Ct = pt(C, N)
    up = np.linalg.eigvalsh(P.conj().T @ (S.W - o['Q'] - Ct) @ P)[0]
    lo = np.linalg.eigvalsh(S.W + o['Q'] + Ct)[0]
    # interpolation check: K = Psi + G kills nothing it shouldn't: B (a (x) y) = 0
    B = S.W - o['Q'] - Ct
    ker = np.abs(B @ np.kron(o['a'].reshape(N, 1), np.eye(N))).max()
    return up, lo, ker, np.linalg.matrix_rank(Xp, tol=1e-7)

def go_dual(S, a):
    """f_o(a) = min Tr(P B): B >= 0, (W-B)^tau >= 0  (Xiong (3.2)); g_o = c - f_o."""
    o = anchor_objects(S, a); N = S.N
    B = cp.Variable((N*N, N*N), hermitian=True)
    Pm = np.kron(np.outer(o['a'], o['a'].conj()), np.eye(N))
    cons = [B >> 0, herm(cp.partial_transpose(S.W - B, [N, N], 0)) >> 0]
    pr = cp.Problem(cp.Minimize(cp.real(cp.trace(Pm @ B))), cons)
    pr.solve(solver='CLARABEL')
    return pr.value

def gs_dual(S, a):
    o = anchor_objects(S, a); N = S.N
    B = cp.Variable((N*N, N*N), hermitian=True)
    Pm = np.kron(np.outer(o['a'], o['a'].conj()), np.eye(N))
    cons = [B >> 0, 2*S.W - B >> 0, herm(cp.partial_transpose(S.W - B, [N, N], 0)) >> 0]
    pr = cp.Problem(cp.Minimize(cp.real(cp.trace(Pm @ B))), cons)
    pr.solve(solver='CLARABEL')
    return pr.value
