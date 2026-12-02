"""Audit of agentMON2 Theorem OS and Corollary OS1 (independent code)."""
import numpy as np, itertools, sys
from scipy.optimize import minimize
rng = np.random.default_rng(7)
sx = np.array([[0,1],[1,0]],complex); sy = np.array([[0,-1j],[1j,0]]); sz = np.diag([1.,-1]).astype(complex)
PAULI = [sx, sy, sz]

def ptrace_keep(rho, dims, keep):
    """reduced density matrix on factors 'keep' (sorted)"""
    n = len(dims); R = rho.reshape(dims+dims)
    tr = [i for i in range(n) if i not in keep]
    # trace out by einsum
    letters = 'abcdefghijklmnopqrstuvwxyz'; up = list(letters[:n]); lo = list(letters[n:2*n])
    for i in tr: lo[i] = up[i]
    out = ''.join(up[i] for i in keep) + ''.join(lo[i] for i in keep)
    R = np.einsum(''.join(up)+''.join(lo)+'->'+out, R)
    dk = int(np.prod([dims[i] for i in keep])) if keep else 1
    return R.reshape(dk, dk)

def embed(op, dims, S):
    """op on factors S (sorted) -> full operator, identity elsewhere"""
    n = len(dims); rest = [i for i in range(n) if i not in S]
    drest = int(np.prod([dims[i] for i in rest])) if rest else 1
    full = np.kron(op, np.eye(drest))
    order = list(S) + rest
    shp = [dims[i] for i in order]
    F = full.reshape(shp+shp)
    perm = [order.index(i) for i in range(n)]
    F = F.transpose(perm + [p+n for p in perm])
    D = int(np.prod(dims)); return F.reshape(D, D)

def Mmap(rho, dims):
    """M(phi) = sum_k (2 phi_kL - phi_k - phi_L), L = last factor"""
    n = len(dims); L = n-1; D = int(np.prod(dims)); M = np.zeros((D, D), complex)
    rL = embed(ptrace_keep(rho, dims, [L]), dims, [L])
    for k in range(n-1):
        M += 2*embed(ptrace_keep(rho, dims, [k, L]), dims, [k, L]) - embed(ptrace_keep(rho, dims, [k]), dims, [k]) - rL
    return M

def randpsi(D):
    v = rng.normal(size=D)+1j*rng.normal(size=D); return v/np.linalg.norm(v)

def lmax(H): return np.linalg.eigvalsh((H+H.conj().T)/2)[-1]

def ascent(dims, starts=20, iters=300, init=None):
    D = int(np.prod(dims)); best = -9
    for s in range(starts):
        phi = randpsi(D) if (init is None or s > 0) else init
        val = -9
        for it in range(iters):
            w, V = np.linalg.eigh(Mmap(np.outer(phi, phi.conj()), dims)); psi = V[:, -1]
            w2, V2 = np.linalg.eigh(Mmap(np.outer(psi, psi.conj()), dims)); phi = V2[:, -1]
            if abs(w2[-1]-val) < 1e-13: val = w2[-1]; break
            val = w2[-1]
        best = max(best, val)
    return best

print("== [OS-adv] max over pure phi of lambda_max M(phi) (alternating ascent; M is self-adjoint as a map) ==")
for dims, st in [((2,2,2,2),40), ((3,3,3,2),25), ((2,3,4,2),20), ((4,2,3,2),20), ((2,3,2,3,2),10), ((2,2,2,2,2),15)]:
    print(dims, "m=%d"%(len(dims)-1), "max lambda_max = %.3e" % ascent(list(dims), st))
# GHZ_3 x L sharpness, and Bell(site,L) x product
ghz = np.zeros(16, complex); ghz[0] = ghz[15] = 1/np.sqrt(2)
print("GHZ_3 (x L) lambda_max:", "%.2e" % lmax(Mmap(np.outer(ghz, ghz.conj()), [2,2,2,2])))
bell = np.zeros(4); bell[0]=bell[3]=1/np.sqrt(2)  # site1-L Bell
v = np.einsum('aL,b,c->abcL', bell.reshape(2,2), [1,0], [1,0]).ravel()
print("Bell(1,L) x |00> lambda_max:", "%.2e" % lmax(Mmap(np.outer(v, v.conj()), [2,2,2,2])))
print("-- search sanity (theorem's hypotheses violated, positive values expected) --")
print("m=2 (2,2,L2): max =", "%.4f" % ascent([2,2,2], 20), " (claimed 1/2)")
print("m=3 qutrit L (2,2,2,3): max =", "%.4f" % ascent([2,2,2,3], 20), " (agentMON: +0.444)")
# mixed states: lambda_max convex in phi so max at pure, but check random mixed
mx = -9
for _ in range(200):
    dims = [3,3,3,2]; D = 54; Xr = rng.normal(size=(D,3))+1j*rng.normal(size=(D,3)); rho = Xr@Xr.conj().T; rho /= np.trace(rho)
    mx = max(mx, lmax(Mmap(rho, dims)))
print("random rank-3 mixed (3,3,3,L): max lambda_max = %.3e" % mx)

print("\n== [OS-steps] Bloch form, Latin rectangle, Clifford square, reflection bound ==")
errB = errsq = 0; maxOj = 0; maxrefl = 0
for trial in range(60):
    dims = [[3,3,3,2],[2,3,4,2],[2,2,3,2,2]][trial % 3]; m = len(dims)-1; L = m
    D = int(np.prod(dims)); psi = randpsi(D); rho = np.outer(psi, psi.conj())
    r = [np.trace(ptrace_keep(rho, dims, [L]) @ P).real for P in PAULI]
    O = {}
    for k in range(m):
        rkL = ptrace_keep(rho, dims, [k, L]); dk = dims[k]
        for b in range(3):
            X = np.einsum('aibj,ji->ab', rkL.reshape(dk,2,dk,2), PAULI[b])  # Tr_L[phi_kL sigma_b]
            O[(b,k)] = X - r[b]/2*np.eye(dk)
    Om = sum(embed(np.kron(O[(b,k)], PAULI[b]), dims, [k, L]) for b in range(3) for k in range(m))
    errB = max(errB, np.abs(Mmap(rho, dims) - (Om - m/2*np.eye(D))).max())
    for j in range(m):
        Oj = np.zeros((D,D), complex); sq = np.zeros((D,D), complex); nsum = 0; Avals = []
        for b in range(3):
            k = (b+j) % m
            Oj += embed(np.kron(O[(b,k)], PAULI[b]), dims, [k, L])
            sq += embed(O[(b,k)] @ O[(b,k)], dims, [k])
            w, V = np.linalg.eigh(O[(b,k)]); i = np.argmax(abs(w)); x = V[:, i]; nsum += w[i]**2
            Rx = 2*np.outer(x, x.conj()) - np.eye(dims[k])
            Avals.append(np.trace(rho @ embed(np.kron(Rx, PAULI[b]), dims, [k, L])).real)
            maxrefl = max(maxrefl, abs(w[i] - 0.5*Avals[-1]))
        errsq = max(errsq, np.abs(Oj@Oj - sq).max())
        nOj = np.abs(np.linalg.eigvalsh(Oj)).max()
        maxOj = max(maxOj, nOj, abs(nOj**2 - nsum))
        assert sum(a*a for a in Avals) <= 1+1e-12
print("Bloch-form residual %.1e; Omega_j^2 = 1 x sum O_b^2 residual %.1e; |<x|O|x> - <A>/2| %.1e; max ||Omega_j|| %.4f (<= 1/2)" % (errB, errsq, maxrefl, maxOj))

print("\n== [OS1] Corollary OS1: direct q_3 vs pattern sums vs M-form (independent of agentSHD) ==")
def pt_sum(C, d, n):
    """p_T = Tr[Pi_T (C x C)] via swaps: Pi_T = prod over sites (1 -/+ F)/2"""
    CC = np.kron(C, C).reshape((d,)*n*2*2)  # indices: copy1 out(n), copy2 out(n), copy1 in(n), copy2 in(n)
    # Tr[F_R (C x C)] = Tr[C_R C_R] where C_R = Tr_{R^c} C
    trFR = {}
    for k in range(n+1):
        for R in itertools.combinations(range(n), k):
            CR = ptrace_keep(C, [d]*n, list(R)) if R else np.array([[np.trace(C)]])
            trFR[R] = np.trace(CR @ CR).real
    p = {}
    for k in range(n+1):
        for T in itertools.combinations(range(n), k):
            s = 0
            for kk in range(n+1):
                for R in itertools.combinations(range(n), kk):
                    s += (-1)**len(set(R) & set(T)) * trFR[R]
            p[T] = s/2**n
    return p
def qn(C, d, n, s=2/5):
    tot = 0
    for k in range(n+1):
        for J in itertools.combinations(range(n), k):
            keep = [i for i in range(n) if i not in J]
            CJ = ptrace_keep(C, [d]*n, keep) if keep else np.array([[np.trace(C)]])
            tot += (-s)**len(J) * np.linalg.norm(CJ)**2
    return tot
t = 2/3; lam = 7/3
def c1(k): return (-1)**k*(lam**k-1) + 2*t*(k % 2)
worst = {}
for d in [2, 3, 4]:
    e1 = e2 = e3 = e4 = 0
    for trial in range(40):
        D = d**3; c = [randpsi(D), randpsi(D)]; sg = rng.random(2); sg /= sg.sum()
        if trial % 4 == 0: sg = np.array([1.0, 0.0])          # rank 1
        Q, _ = np.linalg.qr(np.array(c).T); C = Q @ np.diag(sg) @ Q.conj().T
        p = pt_sum(C, d, 3); P = [sum(v for T, v in p.items() if len(T) == k) for k in range(4)]
        Phi = sum(c1(len(T))*v for T, v in p.items())
        ev = np.sort(np.linalg.eigvalsh(C))[::-1]; s1, s2 = ev[0], ev[1]
        lhs = (5/3)**3*(qn(C, d, 3) - (3/5)**3*(s1**2+s2**2-(4/3)*s1*s2))
        e1 = max(e1, abs(lhs - Phi)); e2 = max(e2, abs(Phi - (40/9)*((P[2]-3*P[3]) + (2/3)*P[3])))
        # purification Psi on sites x L
        Psi = (Q @ np.diag(np.sqrt(sg))).reshape(-1)  # index (sites, L)
        Psi = Psi.reshape(D, 2).reshape(-1); rho = np.outer(Psi, Psi.conj())
        Mv = np.trace(rho @ Mmap(rho, [d,d,d,2])).real
        e3 = max(e3, abs((P[2]-3*P[3]) + Mv/4))
        MON = sum(c1(len(T))*((d-1)*3+2*len(T))*v for T, v in p.items())
        e4 = max(e4, abs(MON - (40/9)*((3*d+1)*(P[2]-3*P[3]) + (2*d-4)*P[3])))
    print("d=%d: |(5/3)^3[q3 - (3/5)^3(s1^2+s2^2-4/3 s1s2)] - sum c1 p_T| %.1e ; |Phi - (40/9)[(P2-3P3)+(2/3)P3]| %.1e ; |(P2-3P3) + Tr[Psi M]/4| %.1e ; MON identity %.1e" % (d, e1, e2, e3, e4))

print("\n== [OS1-adv] adversarial minimisation over PSD rank-2 C (direct q_3) ==")
def obj(x, d, which):
    D = d**3; a = x[:2*D]; b = x[2*D:4*D]
    u = a[:D]+1j*a[D:]; v = b[:D]+1j*b[D:]
    C = np.outer(u, u.conj()) + np.outer(v, v.conj()); tr = np.trace(C).real; C = C/tr
    if which == 'star':
        p = pt_sum(C, d, 3); P = [sum(vv for T, vv in p.items() if len(T) == k) for k in range(4)]
        return P[2]-3*P[3]
    ev = np.sort(np.linalg.eigvalsh(C))[::-1]
    return (5/3)**3*(qn(C, d, 3) - (3/5)**3*(ev[0]**2+ev[1]**2-(4/3)*ev[0]*ev[1]))
for d, starts in [(2, 10), (3, 4), (4, 2)]:
    for which in ['star', 'T1']:
        best = 9
        for s in range(starts):
            x0 = rng.normal(size=4*d**3)
            if s == 0:  # near GHZ plane: u ~ |000>, v ~ |111>
                x0 = 0.05*x0; x0[0] += 1; x0[2*d**3 + (d**3-1)] += 1
            r = minimize(obj, x0, args=(d, which), method='L-BFGS-B', options=dict(maxiter=150 if d == 4 else 300))
            best = min(best, r.fun)
        print("d=%d %s: min = %.3e" % (d, which, best))
