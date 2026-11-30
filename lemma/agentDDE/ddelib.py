"""agentDDE library: click-law functionals E[g(K)] for rank-2 C on (C^3)^{(x)n}.
P(J subset clicks) = 3^{-|J|} ||Tr_J C||^2/||C||^2.  E[g(K)] = sum_J a_{|J|} ||Tr_J C||^2/||C||^2,
a_k = Delta^k g(0) / 3^k.  For g(k)=(-sigma)^k, a_k=(-s)^k with sigma=3s-1."""
import numpy as np, itertools
from math import comb
d = 3

def subsets(n):
    for k in range(n+1):
        for J in itertools.combinations(range(n), k):
            yield J

def ptr(T, J, n):
    """T: tensor shape [3]*2n; returns Tr_J T as tensor over remaining sites (2(n-|J|) axes)."""
    for i in sorted(J, reverse=True):
        m = T.ndim//2
        T = np.trace(T, axis1=i, axis2=m+i)
    return T

def embed(R, J, n):
    """R tensor over sites not in J (2(n-|J|) axes) -> R (x) I_J as [3]*2n tensor."""
    keep = [i for i in range(n) if i not in J]
    m = len(keep)
    # build via einsum with identities
    out = R
    # insert identity axes
    letters = 'abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ'
    rowL = letters[:n]; colL = letters[n:2*n]
    rin = ''.join(rowL[i] for i in keep) + ''.join(colL[i] for i in keep)
    ops = [R]; subs = [rin]
    for i in J:
        ops.append(np.eye(d)); subs.append(rowL[i]+colL[i])
    return np.einsum(','.join(subs)+'->'+rowL+colL, *ops)

def coeffs_from_g(g, n):
    """g: array g(0..n). returns a_k = Delta^k g(0)/3^k"""
    a = np.zeros(n+1)
    for k in range(n+1):
        a[k] = sum((-1)**(k-j)*comb(k, j)*g[j] for j in range(k+1))/3**k
    return a

def tJ(C, n):
    T = C.reshape([d]*2*n); n2 = np.real(np.vdot(C, C))
    return {J: np.real(np.vdot(ptr(T, J, n), ptr(T, J, n)))/n2 for J in subsets(n)}

def click_law(C, n):
    t = tJ(C, n); S = np.zeros(n+1)
    for J, v in t.items(): S[len(J)] += v/3**len(J)        # S_k = E C(K,k)
    P = np.array([sum((-1)**(j-k)*comb(j, k)*S[j] for j in range(k, n+1)) for k in range(n+1)])
    return P, t

def Eg(C, n, a):
    t = tJ(C, n)
    return sum(a[len(J)]*v for J, v in t.items())

def Phi_a(C, n, a):
    """sum_J a_|J| (Tr_J C) (x) I_J ; then E[g] = <C,Phi_a C>/||C||^2"""
    T = C.reshape([d]*2*n); out = np.zeros_like(T)
    for J in subsets(n):
        if a[len(J)] == 0: continue
        out = out + a[len(J)]*embed(ptr(T, J, n), J, n)
    return out.reshape(C.shape)

def make_obj(n, a, rank=2, real=False):
    D = d**n
    def unpack(x):
        if real:
            U = x[:rank*D].reshape(D, rank); V = x[rank*D:].reshape(D, rank)
        else:
            z = x[:2*rank*D].reshape(D, rank, 2); U = z[..., 0]+1j*z[..., 1]
            z = x[2*rank*D:].reshape(D, rank, 2); V = z[..., 0]+1j*z[..., 1]
        return U, V
    def f(x):
        U, V = unpack(x); C = U @ V.conj().T
        P = Phi_a(C, n, a); n2 = np.real(np.vdot(C, C)); r = np.real(np.vdot(C, P))/n2
        G = 2*(P - r*C)/n2
        gU = G @ V; gV = G.conj().T @ U
        if real:
            g = np.concatenate([gU.real.reshape(-1), gV.real.reshape(-1)])
        else:
            g = np.concatenate([np.stack([gU.real, gU.imag], -1).reshape(-1), np.stack([gV.real, gV.imag], -1).reshape(-1)])
        return r, g
    nx = (2 if real else 4)*rank*D
    return f, unpack, nx
