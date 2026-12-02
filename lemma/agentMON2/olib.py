"""agentMON2 library: operator-level (block-positivity) relaxations of MON on the purification.
State psi on n sites (dim d) + logical qubit L (last tensor factor, dim 2).
For X subset of [n] u {L}: phi_X = reduced state. Two-copy LU-invariant operator G = sum_X g_X F_X,
B_g(phi, chi) = sum_X g_X Tr(phi_X chi_X) = Tr[M_g(phi) chi],  M_g(phi) = sum_X g_X phi_X (x) 1.
Scalar on pure Psi: B_g(Psi,Psi) = sum_{R subset [n]} (g_R + g_{R^c u L}) f(R),  f(R) = Tr C_R^2."""
import itertools, math, numpy as np
from fractions import Fraction as Fr
T_ = Fr(2, 3); LAM = 1 + 2*T_
def popc(x): return bin(x).count('1')
def c1(k, t=T_): return (-1)**k*((1+2*t)**k-1) + (2*t if k % 2 else 0)
def wMON(k, n, d): return c1(k)*((d-1)*n+2*k)
def wT1(k, n, d): return c1(k)

def eta(n, d, w=wMON):
    """Sum_T w(|T|) Pi_T = sum_R eta(|R|) F_R  (exact Fractions)."""
    out = []
    for r in range(n+1):
        s = Fr(0)
        for i in range(r+1):
            for j in range(n-r+1):
                s += math.comb(r, i)*math.comb(n-r, j)*(-1)**i*w(i+j, n, d) if w.__code__.co_argcount == 3 else 0
        out.append(s/2**n)
    return out

def gfun(n, eta_, s):
    """g(m, e): m = |X cap [n]|, e = [L in X].  g(m,0) = eta(m) - s(m), g(m,1) = s(n-m)."""
    g = np.zeros((n+1, 2))
    for m in range(n+1):
        g[m, 0] = float(eta_[m]) - s[m]; g[m, 1] = s[n-m]
    return g

def subsets(N):
    return [tuple(j for j in range(N) if X >> j & 1) for X in range(2**N)]

def rdm(psi, keep, N):
    """psi: array shape dims (N factors), pure; returns reduced density matrix on 'keep' (ordered)."""
    rest = [j for j in range(N) if j not in keep]
    A = np.transpose(psi, list(keep)+rest).reshape(int(np.prod([psi.shape[j] for j in keep])) if keep else 1, -1)
    return A @ A.conj().T

def rdm_mixed(rho, dims, keep):
    N = len(dims); r = rho.reshape(dims+dims)
    rest = [j for j in range(N) if j not in keep]
    # trace out rest
    idx_in = list(range(N)); idx_out = list(range(N, 2*N))
    for j in rest: idx_out[j] = idx_in[j]
    letters = 'abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ'
    sin = ''.join(letters[i] for i in idx_in) + ''.join(letters[i] for i in idx_out)
    sout = ''.join(letters[idx_in[j]] for j in keep) + ''.join(letters[idx_out[j]] for j in keep)
    out = np.einsum(sin+'->'+sout, r)
    D = int(np.prod([dims[j] for j in keep])) if keep else 1
    return out.reshape(D, D)

def embed(op, keep, dims):
    """op on 'keep' factors -> full operator op (x) 1 on all factors."""
    N = len(dims); rest = [j for j in range(N) if j not in keep]
    Dk = int(np.prod([dims[j] for j in keep])) if keep else 1; Dr = int(np.prod([dims[j] for j in rest])) if rest else 1
    full = np.kron(op, np.eye(Dr)).reshape([dims[j] for j in keep]+[dims[j] for j in rest]+[dims[j] for j in keep]+[dims[j] for j in rest])
    perm = list(keep)+rest; inv = np.argsort(perm)
    full = np.transpose(full, list(inv)+[N+i for i in inv])
    D = int(np.prod(dims)); return full.reshape(D, D)

class Op:
    def __init__(self, n, d, dL=2):
        self.n, self.d, self.dL = n, d, dL
        self.N = n+1; self.dims = [d]*n+[dL]; self.D = d**n*dL
        self.subs = subsets(self.N)
        self.mk = [(sum(1 for j in X if j < n), int(n in X)) for X in self.subs]
        self._emb = {}
    def M(self, phi, g):
        """phi: density matrix (D x D) or pure vector. returns sum_X g_X phi_X (x) 1."""
        if phi.ndim == 1:
            psi = phi.reshape(self.dims); get = lambda X: rdm(psi, list(X), self.N)
        else:
            get = lambda X: rdm_mixed(phi, self.dims, list(X))
        out = np.zeros((self.D, self.D), complex)
        for X, (m, e) in zip(self.subs, self.mk):
            c = g[m, e]
            if c == 0: continue
            if len(X) == 0: out += c*np.eye(self.D); continue
            if len(X) == self.N:
                out += c*(get(X)); continue
            out += c*embed(get(X), list(X), self.dims)
        return (out+out.conj().T)/2
    def B(self, phi, chi, g):
        return np.real(np.vdot(chi, self.M(phi, g) @ chi))
    def fvec(self, phi, chi):
        """vector of Tr(phi_X chi_X) aggregated by (m,e): returns array (n+1,2)."""
        P = phi.reshape(self.dims); Q = chi.reshape(self.dims); out = np.zeros((self.n+1, 2))
        for X, (m, e) in zip(self.subs, self.mk):
            a = rdm(P, list(X), self.N); b = rdm(Q, list(X), self.N)
            out[m, e] += np.real(np.sum(a*b.T))
        return out
    def seesaw(self, g, rng, iters=60, start=None, tol=1e-12):
        D = self.D
        if start is None:
            phi = rng.standard_normal(D)+1j*rng.standard_normal(D); phi /= np.linalg.norm(phi)
        else: phi = start
        val = None
        for it in range(iters):
            w, V = np.linalg.eigh(self.M(phi, g)); chi = V[:, 0]
            w2, V2 = np.linalg.eigh(self.M(chi, g)); phi = V2[:, 0]
            if val is not None and abs(val - w2[0]) < tol: val = w2[0]; break
            val = w2[0]
        return val, phi, chi
