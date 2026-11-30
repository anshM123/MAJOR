# pull back the two-site Werner map through covariant isometric encodings V: C^3 -> C^3 (x) C^3
import numpy as np, h4lib as h
def pullback(V, s=0.5):
    M = np.zeros((9, 9), complex)   # superoperator on 3x3 matrices
    for a in range(3):
        for b in range(3):
            E = np.zeros((3, 3)); E[a, b] = 1
            Y = h.Phi(V @ E @ V.conj().T, s, 2)
            M[:, 3*a+b] = (V.conj().T @ Y @ V).reshape(9)
    return M
def fit(M):
    # M(X) = a X + c Tr(X) I ?
    I = np.eye(9); Om = np.outer(np.eye(3).reshape(9), np.eye(3).reshape(9))
    A = np.stack([I.reshape(-1), Om.reshape(-1)], 1)
    coef, res, *_ = np.linalg.lstsq(A, M.reshape(-1), rcond=None)
    return coef, np.linalg.norm(A@coef - M.reshape(-1))
# antisymmetric embedding
V = np.zeros((9, 3))
for k, (i, j) in enumerate([(1, 2), (2, 0), (0, 1)]):
    V[3*i+j, k] = 1/np.sqrt(2); V[3*j+i, k] = -1/np.sqrt(2)
for s in [0.5, 0.45, 0.55]:
    c, r = fit(pullback(V, s)); a, cc = c.real
    print("antisym s=%.2f: a=%.4f c=%.4f  effective s~=%.4f  fit residual %.1e" % (s, a, cc, -cc/a, r))
# GHZ / repetition embedding |a> -> |aa> (not covariant): report the superoperator
V2 = np.zeros((9, 3))
for a in range(3): V2[4*a, a] = 1
M = pullback(V2); print("repetition embedding superop diag on |a><b| (a!=b):", np.round(M[1,1].real,4), " on |a><a| -> ", np.round(M[:,0].real.reshape(3,3).diagonal(),4))
# random isometries: best effective negativity of the encoded one-site map on rank-2 inputs
rng = np.random.default_rng(1)
best = 1
for t in range(3000):
    Z = rng.standard_normal((9, 3)) + 1j*rng.standard_normal((9, 3))
    Vr, _ = np.linalg.qr(Z)
    M = pullback(Vr)
    # min over rank-2 one-site X of <X, M X>/||X||^2  (sample)
    for u in range(5):
        X = (rng.standard_normal((3,2))+1j*rng.standard_normal((3,2))) @ (rng.standard_normal((2,3))+1j*rng.standard_normal((2,3)))
        v = np.real(np.vdot(X.reshape(9), M @ X.reshape(9)))/np.real(np.vdot(X, X))
        best = min(best, v)
print("random isometric 2-site encodings, sampled min one-site ratio:", best)
