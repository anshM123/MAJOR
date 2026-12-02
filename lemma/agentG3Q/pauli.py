"""Pauli-basis form: K_beta = U^T sigma_beta V, T_{bb'} = 2det(K_b,K_b') (polarised), a_b = T_bb.
P_S (conj) = 2^{|S|-3} sum_{beta_S = y} k k^dag ; g(P_S) = 2^{|S|-3}(||T_S||_1 - 2||T_S||)."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, itertools
from lib import *
PA = [np.eye(2), np.array([[0,1],[1,0]]), np.array([[0,-1j],[1j,0]]), np.diag([1.,-1])]  # 0,x,y,z
BETAS = list(itertools.product(range(4), repeat=3))
SIG = {b: kron(PA[b[0]], PA[b[1]], PA[b[2]]) for b in BETAS}
def Kmats(U, V):
    return {b: U @ SIG[b] @ V.T for b in BETAS}   # [k,l] = u_k^T sigma v_l
def pdet(A, B):
    return 0.5*(A[0,0]*B[1,1] + B[0,0]*A[1,1] - A[0,1]*B[1,0] - B[0,1]*A[1,0])
def Tmat(U, V):
    K = Kmats(U, V)
    return np.array([[2*pdet(K[b], K[c]) for c in BETAS] for b in BETAS])
IDX = {S: [i for i, b in enumerate(BETAS) if all(b[j] == 2 for j in S)] for S in SUBS}
def sector_vals(T):
    out = {}
    for S in SUBS:
        sv = np.linalg.svd(T[np.ix_(IDX[S], IDX[S])], compute_uv=False)
        out[S] = 2**(len(S)-3)*(sv.sum() - 2*sv[0])
    return out
if __name__ == '__main__':
    rng = np.random.default_rng(5)
    U, V = rand_frame(rng); T = Tmat(U, V); sv = sector_vals(T); ga = gall(U, V)
    print('check vs g:', max(abs(sv[S]-ga[S]) for S in SUBS))
    print('T singular values', np.round(np.linalg.svd(T, compute_uv=False)[:6], 6))
