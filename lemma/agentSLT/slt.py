"""agentSLT library: spectator lemma SL_t quantities (conventions of agentTWB, see lemma/agentTWB/PROOF.md).

For unit phi, chi on m sites (local dim d), subsets R encoded as bitmasks (bit j <-> site j):
  a_R = Tr rho_R^2, b_R = Tr rho'_R^2, x_R = Tr rho_R rho'_R       (rho = |phi><phi|, rho' = |chi><chi|)
  s_E  = 2^-m sum_R (-1)^{|R & E|} a_R   (pattern distribution of phi(x)phi), s'_E likewise, q_E from x_R
  1+e  = sum_R (1+t)^{m-|R|} (-t)^{|R|} x_R  = sum_T q_T (1+2t)^{|T|}
  B    = sum_E t^{|E|} sqrt(s_E s'_E)
  SL_t : (1-t) e / t >= 1 - B ;   gap := 1 - B - (1-t) e / t  (must be <= 0)
Works in numpy (eval) and torch (autograd) via the `xp` switch.
"""
import numpy as np, itertools
try:
    import torch
    torch.set_default_dtype(torch.float64); torch.set_num_threads(1)
except Exception:
    torch = None

def popcount(m):
    return np.array([bin(R).count('1') for R in range(1 << m)])

def perm_for(R, m):
    inR = [j for j in range(m) if R >> j & 1]; out = [j for j in range(m) if not R >> j & 1]
    return inR + out, len(inR)

def purities(X, Y, m, d):
    """X, Y: arrays shape (d,)*m (numpy or torch). returns a, b, x  (length 2^m, index = bitmask R)."""
    is_t = torch is not None and isinstance(X, torch.Tensor)
    a, b, x = [], [], []
    for R in range(1 << m):
        p, r = perm_for(R, m)
        if is_t:
            MX = X.permute(*p).reshape(d ** r, -1); MY = Y.permute(*p).reshape(d ** r, -1)
            G = MX.conj().T @ MY          # (rest x rest) : Tr rho_R rho'_R = || MX^dag MY ||_F^2 ... careful
            # rho_R = MX MX^dag ; Tr(MX MX^dag MY MY^dag) = || MX^dag MY ||_F^2
            x.append((G.abs() ** 2).sum())
            GX = MX.conj().T @ MX; GY = MY.conj().T @ MY
            a.append((GX.abs() ** 2).sum()); b.append((GY.abs() ** 2).sum())
        else:
            MX = np.transpose(X, p).reshape(d ** r, -1); MY = np.transpose(Y, p).reshape(d ** r, -1)
            G = MX.conj().T @ MY
            x.append(np.sum(np.abs(G) ** 2))
            a.append(np.sum(np.abs(MX.conj().T @ MX) ** 2)); b.append(np.sum(np.abs(MY.conj().T @ MY) ** 2))
    if is_t:
        return torch.stack(a), torch.stack(b), torch.stack(x)
    return np.array(a), np.array(b), np.array(x)

def walsh(v, m):
    """s_E = 2^-m sum_R (-1)^{|R&E|} v_R  (works for numpy / torch 1-d)."""
    is_t = torch is not None and isinstance(v, torch.Tensor)
    w = v.reshape((2,) * m)
    H = np.array([[1., 1.], [1., -1.]]) / 2
    if is_t:
        Ht = torch.tensor(H)
        for j in range(m):
            w = torch.tensordot(Ht, w, dims=([1], [j])).movedim(0, j)
        return w.reshape(-1)
    for j in range(m):
        w = np.moveaxis(np.tensordot(H, w, axes=([1], [j])), 0, j)
    return w.reshape(-1)
# note: reshape((2,)*m) of a bitmask-indexed vector puts bit (m-1-axis) ... walsh is symmetric in the axes, fine.

def quantities(X, Y, m, d, t):
    a, b, x = purities(X, Y, m, d)
    pc = popcount(m)
    is_t = torch is not None and isinstance(a, torch.Tensor)
    wts = np.array([(1 + t) ** (m - k) * (-t) ** k for k in pc])
    tE = np.array([t ** k for k in pc])
    s = walsh(a, m); s2 = walsh(b, m); q = walsh(x, m)
    if is_t:
        e = (torch.tensor(wts) * x).sum() - 1
        B = (torch.tensor(tE) * torch.sqrt(torch.clamp(s, min=0) * torch.clamp(s2, min=0) + 1e-300)).sum()
    else:
        e = np.dot(wts, x) - 1
        B = np.dot(tE, np.sqrt(np.clip(s, 0, None) * np.clip(s2, 0, None)))
    return dict(a=a, b=b, x=x, s=s, s2=s2, q=q, e=e, B=B, gap=1 - B - (1 - t) / t * e)

def ket(bits, d=2):
    v = np.zeros(d ** len(bits), dtype=complex); v[int(bits, d)] = 1; return v

def wst(m):
    return sum(ket('0' * j + '1' + '0' * (m - 1 - j)) for j in range(m)) / np.sqrt(m)

def zeros(m, d=2):
    return ket('0' * m, d)

def ghz(m, sign=1):
    return (ket('0' * m) + sign * ket('1' * m)) / np.sqrt(2)

def evalpair(phi, chi, m, d, t):
    return quantities(np.asarray(phi).reshape((d,) * m), np.asarray(chi).reshape((d,) * m), m, d, t)

if __name__ == '__main__':
    t = 1 / np.sqrt(2)
    for m in [2, 3, 5, 8]:
        Q = evalpair(zeros(m), wst(m), m, 2, t)
        print(m, 'W vs 0 gap', Q['gap'], 'pred', t - np.sqrt((m + 1) / (2 * m)), 'e', Q['e'], 'sum q', Q['q'].sum(), 's2_0', Q['s2'][0])
