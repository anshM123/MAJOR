"""agentO1B chk_R: exact identities of PROOF.md section 3 and the refutations of section 4.
[PT]  Z = <A~0|H|A~1>, e_kk = <A~k|H|A~k> - 1, A~k = phi_k (x) conj(chi_k), H = G^{T2}   (any d, complex)
[PL]  Plucker expansion Z = sum_C t^|C| Y_C evaluated on (conj phi0, phi1, chi0, conj chi1)  (qubits, complex: bilinear identity)
[TL]  complex obstruction: the UV-W bond moduli are governed by law(conj phi0, phi1), which differs from piU for complex states
[REF-Y] split |Y_0| <= B' + c sqrt(ee), |sum_{C!=0} t^|C| Y_C| <= (1/t - c) sqrt(ee): refuted for every c by phi0=phi1=Psi+, chi0=chi1=Phi+
[NU]  product U-pair transfer form Z = <Y|(x)nu_j|X> (PROOF section 2)
[REF-t1] (O1) at t = 1 fails already for half-spectator quadruples (phi0=phi1=|00>, chi0=chi1=Phi+): gap = 1 - sqrt(pi_0)
"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, o1lib as L, rq, hl
rng = np.random.default_rng(5)

def G2copy(m, d, t):
    return L.brute(*[L.zeros(m, d)] * 4, m, d, t)['G']

def ptrans2(O, m, d):
    D = d ** m
    X = O.reshape(D, D, D, D)          # (row1,row2,col1,col2)
    return X.transpose(0, 3, 2, 1).reshape(D * D, D * D)

mx = {'PT_Z': 0, 'PT_e': 0, 'PL': 0}
for (m, d) in [(1, 2), (2, 2), (3, 2), (1, 3), (2, 3)]:
    G = G2copy(m, d, 2 / 3); H = ptrans2(G, m, d)
    for _ in range(5):
        v = [L.randstate(m, d, rng).reshape(-1) for _ in range(4)]
        q = L.quantities(*[x.reshape((d,) * m) for x in v], m, d, 2 / 3)
        A0 = np.kron(v[0], v[2].conj()); A1 = np.kron(v[1], v[3].conj())
        mx['PT_Z'] = max(mx['PT_Z'], abs(np.vdot(A0, H @ A1) - q['Z']))
        mx['PT_e'] = max(mx['PT_e'], abs(np.vdot(A0, H @ A0).real - 1 - q['e00']))
        if d == 2:
            Y = rq.Y_all([v[0].conj().reshape((2,) * m), v[1].reshape((2,) * m), v[2].reshape((2,) * m), v[3].conj().reshape((2,) * m)], m, 2 / 3)
            pc = L.popcount(m)
            mx['PL'] = max(mx['PL'], abs(sum((2 / 3) ** pc[C] * Y[C] for C in range(1 << m)) - q['Z']))
print('[PT] max|Z - <A0|H|A1>| = %.1e ; max|e00 - (<A0|H|A0>-1)| = %.1e   (25 instances, m<=3, d=2,3)' % (mx['PT_Z'], mx['PT_e']))
print('[PL] max|Z - sum_C t^|C| Y_C| = %.1e  (complex qubit instances)' % mx['PL'])
# [TL]
m = 2; d = 2
p0 = L.randstate(m, d, rng); p1 = L.randstate(m, d, rng)
lawU = hl.law(p0, p1, m, d); lawT = hl.law(p0.conj(), p1, m, d)
print('[TL] complex example: piU =', np.round(lawU, 4), ' law(conj phi0, phi1) =', np.round(lawT, 4))
pr = np.real(p0) / np.linalg.norm(np.real(p0)); qr = np.real(p1) / np.linalg.norm(np.real(p1))
print('     real example: max diff = %.1e' % np.max(np.abs(hl.law(pr, qr, m, d) - hl.law(pr.conj(), qr, m, d))))
# [REF-Y]
t = 2 / 3
Psi = np.array([0, 1, 1, 0.]) / np.sqrt(2); Phi = np.array([1, 0, 0, 1.]) / np.sqrt(2)
vs = [x.reshape(2, 2).astype(complex) for x in (Psi, Psi, Phi, Phi)]
q = L.quantities(*vs, 2, 2, t)
Y = rq.Y_all([vs[0].conj(), vs[1], vs[2], vs[3].conj()], 2, t); pc = L.popcount(2)
Yr = sum(t ** pc[C] * Y[C] for C in range(1, 4))
Bp = hl.Bp(np.real(q['piU']), np.real(q['piV']), 2, t); ee = np.sqrt(q['e00'].real * q['e11'].real)
print('[REF-Y] phi=Psi+, chi=Phi+, t=2/3: Z=%.6f Y_0=%.6f Y_rest=%.6f B\'=%.6f sqrt(ee)=%.6f' % (q['Z'].real, Y[0].real, Yr.real, Bp, ee))
print('        exact: Z = 5/3, Y_0 = 5/9, Y_rest = 10/9, e00 = e11 = 2/3; |Y_rest| - sqrt(ee)/t = 1/9 > 0, so even c = 0 fails')
# [REF-t1]
z = np.array([1, 0, 0, 0.]); vs = [x.reshape(2, 2).astype(complex) for x in (z, z, Phi, Phi)]
for t in [1.0, 0.99, 2 / 3]:
    q = L.quantities(*vs, 2, 2, t)
    print('[REF-t1] half-spectator (|00>,|00>,Phi+,Phi+) t=%.4f: (O1) gap %+.6f' % (t, q['gap'].real))
# [NU] product U-pair transfer form (PROOF section 2): Z = <Y| (x) nu_j |X>, X = D_a^{1/2} chi0 (a-basis), Y = D_b^{1/2} chi1 (b-basis)
mxn = 0
for m in [1, 2, 3]:
    for _ in range(5):
        t = 2 / 3
        th = rng.uniform(0, np.pi / 2, m); c = np.cos(th); s = np.sin(th)
        Ua = []; a = []; b = []
        for j in range(m):
            Q, _ = np.linalg.qr(rng.standard_normal((2, 2)) + 1j * rng.standard_normal((2, 2)))
            e0, e1 = Q[:, 0], Q[:, 1]
            a.append(e0); b.append(c[j] * e0 + s[j] * e1)
            Ua.append((e0, e1, c[j] * e0 + s[j] * e1, -s[j] * e0 + c[j] * e1))
        p0 = hl.kron_list(a); p1 = hl.kron_list(b)
        c0 = L.randstate(m, 2, rng).reshape(-1); c1 = L.randstate(m, 2, rng).reshape(-1)
        q = L.quantities(*[x.reshape((2,) * m) for x in (p0, p1, c0, c1)], m, 2, t)
        Ba = hl.kron_list([np.array([1, 0]) for _ in range(0)]) if False else None
        Amat = np.array([[1.0 + 0j]]); Bmat = np.array([[1.0 + 0j]]); N = np.array([[1.0 + 0j]]); Da = np.array([1.0]); Db = np.array([1.0])
        for j in range(m):
            e0, e1, f0, f1 = Ua[j]
            Amat = np.kron(Amat, np.stack([e0, e1], 1)); Bmat = np.kron(Bmat, np.stack([f0, f1], 1))
            nu = np.array([[c[j] ** 2 - t * s[j] ** 2, np.sqrt(1 + t) * c[j] * s[j]], [-np.sqrt(1 + t) * c[j] * s[j], c[j] ** 2]])
            N = np.kron(N, nu); Da = np.kron(Da, [1, 1 + t]); Db = np.kron(Db, [1, 1 + t])
        X = np.sqrt(Da) * (Amat.conj().T @ c0); Y = np.sqrt(Db) * (Bmat.conj().T @ c1)
        mxn = max(mxn, abs(np.vdot(Y, N @ X) - q['Z']), abs(np.vdot(X, X).real - 1 - q['e00'].real), abs(np.vdot(Y, Y).real - 1 - q['e11'].real))
print('[NU] product U-pair: max|Z - <Y|N|X>|, |1+e00-|X|^2|, |1+e11-|Y|^2| = %.1e  (15 instances, m<=3, d=2)' % mxn)
