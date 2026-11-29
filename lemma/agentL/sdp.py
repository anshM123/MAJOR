"""Faisal-type certificate SDP for Werner rho(d,alpha) ~ I + alpha F.
Systems (A_in, B_in, A_out, B_out).  L(X)=a Tr X I + b X^T, M(X)=c Tr X I + e X,
J_L = aI+bF on (A_in,A_out), J_M = cI + e uu^T on (B_in,B_out).
Q is restricted (wlog, by twirling: J is invariant under Ubar x U x Ubar x Ubar)
to the commutant span{B_pi = U_pi^{Gamma_2}}, real symmetric (q_pi = q_{pi^-1}).
PSD constraints are imposed on one representative charge block per S_d-orbit
(this is exact: the diagonal-unitary charge blocks are the weight spaces and
label permutations map blocks of one orbit onto each other)."""
import numpy as np, itertools, cvxpy as cp
from collections import defaultdict

PERMS = sorted(itertools.permutations(range(4)))
INV = [PERMS.index(tuple(np.argsort(p))) for p in PERMS]

def Bent(pi, r, c):
    rp = (r[0], c[1], r[2], r[3]); cq = (c[0], r[1], c[2], c[3])
    return float(all(rp[i] == cq[pi[i]] for i in range(4)))

def Jent(r, c, a, b, cc, e):
    jl = a*(r[0] == c[0])*(r[2] == c[2]) + b*(r[0] == c[2])*(r[2] == c[0])
    jm = cc*(r[1] == c[1])*(r[3] == c[3]) + e*(r[1] == r[3])*(c[1] == c[3])
    return jl*jm

def rep_blocks(d, flip):
    groups = defaultdict(list)
    for lbl in itertools.product(range(d), repeat=4):
        ch = [0]*d
        for s, x in enumerate(lbl): ch[x] += 1 if s in flip else -1
        groups[tuple(ch)].append(lbl)
    reps = {}
    for ch, v in groups.items():
        key = tuple(sorted(ch))
        if key not in reps: reps[key] = v
    return list(reps.values())

class Problem:
    def __init__(self, d):
        self.d = d
        # blocks for J±Q (charge with B_in = +) and for Q^{Gamma_in} (A_in = +)
        self.bl1 = rep_blocks(d, {1})
        self.bl2 = rep_blocks(d, {0})
        self.B1 = [np.array([[[Bent(p, r, c) for c in blk] for r in blk] for p in PERMS]) for blk in self.bl1]
        # Q^{Gamma_in} entry <r|Q^G|c> = <(c0,c1,r2,r3)|Q|(r0,r1,c2,c3)>
        self.B2 = [np.array([[[Bent(p, (c[0], c[1], r[2], r[3]), (r[0], r[1], c[2], c[3])) for c in blk] for r in blk]
                             for p in PERMS]) for blk in self.bl2]
        # equality (J-Q)(u x I)=0: entries <r| X |u x o> = sum_i <r|X|(i,i,o1,o2)>
        # u x |o> has charge -e_o1 - e_o2; only rows of that charge can be nonzero.
        # by S_d symmetry o in {(0,0),(0,1),(1,0)} suffices.
        outs = [(0, 0), (0, 1), (1, 0)]
        def ch(r):
            v = [0]*d
            for s, x in enumerate(r): v[x] += 1 if s == 1 else -1
            return v
        pairs = []
        for o in outs:
            tgt = [0]*d; tgt[o[0]] -= 1; tgt[o[1]] -= 1
            pairs += [(r, o) for r in itertools.product(range(d), repeat=4) if ch(r) == tgt]
        self.pairs = pairs
        self.Eq = np.array([[sum(Bent(p, r, (i, i) + o) for i in range(d)) for (r, o) in pairs] for p in PERMS]).T

    def Jblocks(self, a, b, c, e):
        return [np.array([[Jent(r, s, a, b, c, e) for s in blk] for r in blk]) for blk in self.bl1]

    def Jeq(self, a, b, c, e):
        d = self.d
        return np.array([sum(Jent(r, (i, i) + o, a, b, c, e) for i in range(d)) for (r, o) in self.pairs])

    def affine(self, a, b, c, e):
        """q = S y (symmetric), Eq S y = Jeq  ->  y = y0 + N z. Returns (q0, Nq, resid)."""
        import scipy.linalg as sl
        S = np.zeros((24, 0)); cols = []
        for k in range(24):
            if INV[k] >= k:
                v = np.zeros(24); v[k] = 1; v[INV[k]] = 1; cols.append(v)
        S = np.array(cols).T
        A = self.Eq @ S; rhs = self.Jeq(a, b, c, e)
        y0 = np.linalg.lstsq(A, rhs, rcond=None)[0]
        resid = np.abs(A @ y0 - rhs).max()
        N = sl.null_space(A)
        return S @ y0, S @ N, resid

    def solve(self, a, b, c, e, verbose=False, solver='CLARABEL', cap=1.0):
        q0, Nq, resid = self.affine(a, b, c, e)
        if resid > 1e-8:
            return -np.inf, None, 'eq-infeasible %.2e' % resid
        z = cp.Variable(Nq.shape[1]); t = cp.Variable()
        q = q0 + Nq @ z
        cons = []
        for Jb, Bb in zip(self.Jblocks(a, b, c, e), self.B1):
            n = Jb.shape[0]
            Bq0 = np.tensordot(q0, Bb, 1); BN = np.tensordot(Nq.T, Bb, 1)
            Qb = Bq0 + sum(z[k]*BN[k] for k in range(Nq.shape[1])) if Nq.shape[1] else Bq0
            S1 = Jb + Qb; S2 = Jb - Qb
            cons += [(S1+S1.T)/2 >> t*np.eye(n), (S2+S2.T)/2 >> 0]
        for Bb in self.B2:
            n = Bb.shape[1]
            Bq0 = np.tensordot(q0, Bb, 1); BN = np.tensordot(Nq.T, Bb, 1)
            Qb = Bq0 + sum(z[k]*BN[k] for k in range(Nq.shape[1])) if Nq.shape[1] else Bq0
            cons += [(Qb+Qb.T)/2 >> t*np.eye(n)]
        cons.append(t <= cap)
        pr = cp.Problem(cp.Maximize(t), cons)
        try:
            pr.solve(solver=solver, verbose=verbose)
        except Exception as ex:
            return None, None, str(ex)
        qv = None if z.value is None else q0 + Nq @ z.value
        return (None if t.value is None else float(t.value)), qv, pr.status

def params(d, alpha, b):
    """a=c=1, solve alpha = b e/(d+e+b) for e."""
    e = alpha*(d+b)/(b-alpha)
    return 1.0, b, 1.0, e

if __name__ == '__main__':
    import sys
    d = int(sys.argv[1])
    P = Problem(d)
    print("blocks J±Q:", [len(b) for b in P.bl1], " blocks Q^G:", [len(b) for b in P.bl2])
    if d == 8:
        t, q, st = P.solve(5, -3, 18, 37)
        print("Faisal params d=8:", st, t)
