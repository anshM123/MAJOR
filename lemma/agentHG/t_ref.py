"""(b): best reference from proved classes for each test point; slack of Theorem H.
usage: python t_ref.py <shard> <nshards> <steps>"""
import sys, math, time, torch
sys.path.insert(0, '/home/user/MAJOR/lemma/agentHG')
from hglib import *
from load_pts import middle_and_mins
torch.set_num_threads(1)
shard, nsh, STEPS = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
SKIP = int(sys.argv[4]) if len(sys.argv) > 4 else 0
ADJ = len(sys.argv) > 5 and sys.argv[5] == 'adj'   # use C^H: q(C) = q(C^H), co-range plane as 'range'
ONLY = sys.argv[6].split(',') if len(sys.argv) > 6 else None
s = 0.4


def apply_local(Ms, B, n):
    """(M_1 (x) ... (x) M_n) B, M_i: (3, d_i), B: (prod d_i, m)."""
    T = B.reshape([M.shape[1] for M in Ms] + [B.shape[1]])
    for i, M in enumerate(Ms):
        T = torch.movedim(torch.tensordot(M, T, dims=([1], [i])), 0, i)
    return T.reshape(-1, B.shape[1])


def best_product(v, n, iters=200, g=None):
    """alternating power iteration for max |<x1..xn|v>|."""
    T = v.reshape([3] * n)
    xs = [rnd((3,), g) for _ in range(n)]; xs = [x / torch.linalg.vector_norm(x) for x in xs]
    for _ in range(iters):
        for i in range(n):
            Y = T
            for j in reversed(range(n)):
                if j != i: Y = torch.tensordot(Y, xs[j].conj(), dims=([j], [0]))
            xs[i] = Y / torch.linalg.vector_norm(Y)
    return xs


def best_product_in_plane(B, n, g, starts=6):
    best = None
    for st in range(starts):
        c = rnd((2,), g); v = B @ (c / torch.linalg.vector_norm(c))
        for it in range(30):
            xs = best_product(v, n, iters=5 if it else 30, g=g)
            x = kron_list(xs); pv = B @ (B.conj().T @ x); ov = torch.linalg.vector_norm(pv).item()
            v = pv / ov
        if best is None or ov > best[0]: best = (ov, xs)
    return best


class Ref:
    """reference parametrisations; params -> orthonormal frame B0 (3^n x 2)."""
    def __init__(self, kind, B, n, g):
        self.kind, self.n = kind, n; P = []
        if kind == 'prod2':
            xs1 = best_product(B[:, 0], n, g=g); xs2 = best_product(B[:, 1], n, g=g)
            P = [torch.stack(xs1), torch.stack(xs2)]
        elif kind == 'pray':
            ov, xs = best_product_in_plane(B, n, g)
            x = kron_list(xs); v = B @ (B.conj().T @ x); v = v / torch.linalg.vector_norm(v)
            y = B[:, 0] - v * torch.vdot(v, B[:, 0]); y2 = B[:, 1] - v * torch.vdot(v, B[:, 1])
            y = y if torch.linalg.vector_norm(y) > torch.linalg.vector_norm(y2) else y2
            P = [torch.stack(xs), y / torch.linalg.vector_norm(y)]
            self.ov = ov
        elif kind == 'sym':
            S = sym_basis(n); self.S = S
            Hs = [0.01 * rnd((3, 3), g) for _ in range(n)]
            Hs = [h.requires_grad_() for h in Hs]
            opt = torch.optim.Adam(Hs, lr=0.05)
            for it in range(150):   # maximise overlap of P with (x)U_i Sym^n
                Us = [unitary(h) for h in Hs]
                Bt = apply_local([U.conj().T for U in Us], B, n)
                loss = -torch.linalg.matrix_norm(S.conj().T @ Bt) ** 2
                opt.zero_grad(); loss.backward(); opt.step()
            Hs = [h.detach() for h in Hs]
            Bt = apply_local([unitary(h).conj().T for h in Hs], B, n)
            P = Hs + [S.conj().T @ Bt]
            self.symov = -loss.item() / 2
        elif kind == 'qubit':
            T = B.T.reshape([2] + [3] * n); Vs = []
            for i in range(n):
                M = torch.movedim(T, 1 + i, 0).reshape(3, -1); ev, U = torch.linalg.eigh(M @ M.conj().T)
                Vs.append(U[:, 1:])
            c = apply_local([V.conj().T for V in Vs], B, n)
            P = Vs + [c]
        self.params = [p.clone().detach().to(CD).requires_grad_() for p in P]
        self.tlogit = torch.tensor(6.0, requires_grad=True)   # mixing weight with max-mixed (t ~ 1)

    def frame(self):
        n, P = self.n, self.params
        if self.kind == 'prod2':
            B0 = torch.stack([kron_list(list(P[0])), kron_list(list(P[1]))], 1)
        elif self.kind == 'pray':
            B0 = torch.stack([kron_list(list(P[0])), P[1]], 1)
        elif self.kind == 'sym':
            B0 = apply_local([unitary(h) for h in P[:n]], self.S @ P[n], n)
        elif self.kind == 'qubit':
            B0 = apply_local([isometry32(Z) for Z in P[:n]], P[n], n)
        return lowdin(B0)


def slack_terms(G, B0, n, t):
    G0 = Gmat(B0, n, s); Gr = t * G0 + (1 - t) * (1 - s / 3) ** n * torch.eye(G.shape[0], dtype=CD)
    cref = torch.linalg.eigvalsh(Gr)[0]
    dist = opnorm(G - Gr)
    return cref, dist


def d1_mixed(B, B0, n, t):
    p = B.T.reshape(-1); p0 = B0.T.reshape(-1); N = p.numel()
    # Gram-Schmidt basis of span{p, p0} (autograd-safe)
    e1 = p / torch.linalg.vector_norm(p); r = p0 - e1 * torch.vdot(e1, p0); e2 = r / torch.linalg.vector_norm(r).clamp_min(1e-300)
    Q = torch.stack([e1, e2], 1)
    a = Q.conj().T @ p; b = Q.conj().T @ p0
    M = torch.outer(a, a.conj()) - t * torch.outer(b, b.conj()) - (1 - t) / 3 ** n * torch.eye(2, dtype=CD)
    return torch.linalg.eigvalsh(M).abs().sum() + (N - 2) * (1 - t) / 3 ** n


def Jsum_mixed(B, B0, n, t):
    tot = torch.zeros((), dtype=torch.float64)
    P = B.T.reshape([2] + [3] * n); P0 = B0.T.reshape([2] + [3] * n)
    for k in range(1, n + 1):
        for J in itertools.combinations(range(n), k):
            rest = [u for u in range(n) if u not in J]
            perm = [0] + [1 + j for j in J] + [1 + u for u in rest]
            M = P.permute(perm).reshape(2 * 3 ** k, -1); M0 = P0.permute(perm).reshape(2 * 3 ** k, -1)
            R = M @ M.conj().T - t * M0 @ M0.conj().T - (1 - t) * torch.eye(2 * 3 ** k, dtype=CD) / 3 ** k
            tot = tot + s ** k * opnorm(R)
    return tot


pts = middle_and_mins()
pts = [p for i, p in enumerate(pts) if i % nsh == shard and p[1] <= 5][SKIP:]
if ADJ: pts = [(('ADJ' + l), n, C.conj().T) for l, n, C in pts if ONLY is None or any(o in l for o in ONLY)]
out = []
import glob, re
DONE = set()
for f in glob.glob('t_ref_[ab]?.log'):
    cnt = {}
    for line in open(f):
        mm = re.match(r'^(\S+)\s+n=(\d) m=([\d.]+)', line)
        if mm: k = (mm.group(1), mm.group(3)); cnt[k] = cnt.get(k, 0) + 1
    DONE |= {k for k, v in cnt.items() if v >= 8}
for lab, n, C in pts:
    steps = STEPS if n <= 4 else STEPS // 3
    B = frame_of(C); G = Gmat(B, n, s); m = torch.linalg.eigvalsh(G)[0].item()
    if (lab[:50], f'{m:.4f}') in DONE: continue
    for kind in ['prod2', 'pray', 'sym', 'qubit']:
        for obj in ['J']:
            t0 = time.time(); g = torch.Generator().manual_seed(7)
            R = Ref(kind, B, n, g)
            opt = torch.optim.Adam(R.params + [R.tlogit], lr=0.02)
            best = (-1e9,)
            for it in range(steps):
                t = torch.sigmoid(R.tlogit)
                B0 = R.frame()
                G0 = Gmat(B0, n, s)
                cref = torch.linalg.eigvalsh(t * G0 + (1 - t) * (1 - s / 3) ** n * torch.eye(G.shape[0], dtype=CD))[0]
                d = Jsum_mixed(B, B0, n, t) if obj == 'J' else d1_mixed(B, B0, n, t)
                sl = cref - d
                if sl.item() > best[0]:
                    best = (sl.item(), cref.item(), d.item(), t.item(), B0.detach().clone())
                opt.zero_grad(); (-sl).backward(); opt.step()
            sl, cref, d, t, B0 = best
            cW, dW = slack_terms(G, B0, n, t)
            d1v = d1_mixed(B, B0, n, torch.tensor(t)).item()
            rec = dict(lab=lab, n=n, m=m, kind=kind, obj=obj, slack=sl, cref=cref, dist=d, t=t,
                       slackW=(cW - dW).item(), distW=dW.item(), extra=getattr(R, 'ov', getattr(R, 'symov', None)))
            out.append(rec)
            torch.save(out, f't_ref_{shard}{"_adj" if ADJ else ""}.pt')
            print(f"{lab[:50]:50s} n={n} m={m:.4f} {kind:5s} obj=d_{obj} c_ref={cref:.4f} d={d:.4f} slack={sl:+.4f} t={t:.3f} "
                  f"d1@opt={d1v:.4f} slack1={cref-d1v:+.4f} | exact ||dG||={dW.item():.4f} slackW={(cW-dW).item():+.4f} ({time.time()-t0:.0f}s)", flush=True)
torch.save(out, f't_ref_{shard}{"_adj" if ADJ else ""}.pt')
