"""Loader copied from agentPROBE/t3.py (read-only use of stored points)."""
import sys, glob, math, torch, itertools
sys.path.insert(0, '/home/user/MAJOR/lemma/agentGS')
from plib import lowrank, range_basis, flat_rank
L = '/home/user/MAJOR/lemma/'
def emb(C, n, d):
    if d == 3: return C
    T = C.reshape([d] * (2 * n)); Z = torch.zeros([3] * (2 * n), dtype=C.dtype); Z[tuple([slice(0, d)] * (2 * n))] = T; return Z.reshape(3 ** n, 3 ** n)
def nd(N):
    for d in (3, 2):
        n = round(math.log(N) / math.log(d))
        if d ** n == N: return n, d
    return None, None
def all_pts():
    pts = []
    def add(src, C):
        C = C.to(torch.complex128); n, d = nd(C.shape[0])
        if n is None or d not in (2, 3) or n < 2: return
        pts.append((src, n, emb(C, n, d)))
    for f in sorted(glob.glob(L + 'agentS22/*.pt')):
        x = torch.load(f, weights_only=False); xs = x if isinstance(x, list) else [x]
        for p in xs:
            if torch.is_tensor(p) and p.dim() == 3 and p.shape[0] == 4: add('S22:' + f.split('/')[-1], lowrank(p, p.shape[1]))
    for f in sorted(glob.glob(L + 'agentTFP/*.pt')):
        x = torch.load(f, weights_only=False)
        for o in x:
            p = o['p'] if isinstance(o, dict) else o
            if torch.is_tensor(p) and p.shape[0] == 4:
                z = torch.complex(p[0, :, 0], p[0, :, 1]); b = torch.complex(p[1, :, 0], p[1, :, 1]); a = torch.complex(p[2, :, 0], p[2, :, 1]); v = torch.complex(p[3, :, 0], p[3, :, 1])
                add('TFP:' + f.split('/')[-1], torch.outer(z, b.conj()) + torch.outer(a, v.conj()))
    for f in sorted(glob.glob(L + 'agentDCP/pts/*.pt')):
        x = torch.load(f, weights_only=False)
        if torch.is_tensor(x) and x.dim() == 2: add('DCP:' + f.split('/')[-1], x)
        elif isinstance(x, tuple):
            X, Y = x; add('DCP:' + f.split('/')[-1], X @ Y.conj().T if X.dim() == 2 else torch.outer(X, Y.conj()))
    return pts
def middle_and_mins():
    """returns list of (label, n, C): t1 minimisers n=3..6 and the 'middle' (all range pair ranks 9, n>=4)."""
    out = []
    for n in (3, 4, 5, 6):
        z = torch.load(L + f'agentPROBE/t1_n{n}_s0.4.pt', weights_only=False)
        out.append((f'MIN:t1_n{n}', n, z['q'].to(torch.complex128)))
    for src, n, C in all_pts():
        if n < 4: continue
        U, V, S = range_basis(C, r=None)
        if len(U) != 2: continue
        if min(flat_rank(list(U), n, B) for B in itertools.combinations(range(n), 2)) == 9:
            out.append(('MID:' + src, n, C))
    return out
