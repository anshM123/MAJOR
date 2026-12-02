"""T3: symbolic (sympy) proofs of identities that the authors checked/fitted numerically.
Conjugates are treated as independent symbols (valid for sesquilinear polynomial identities)."""
import sympy as sp
from itertools import product

eps = sp.Matrix([[0, 1], [-1, 0]])
def e2(i, j):
    return eps[i, j]

def tensor(name, dA, dB, dL=2):
    return {(a, b, k): sp.Symbol(f'{name}_{a}{b}{k}') for a in range(dA) for b in range(dB) for k in range(dL)}

def T_of(psi, dA, dB):   # needs dA=2
    return sp.Matrix(dB, dB, lambda b, bp: sp.expand(sum(e2(a, ap)*e2(k, kp)*psi[a, b, k]*psi[ap, bp, kp]
                                           for a in range(2) for ap in range(2) for k in range(2) for kp in range(2))))
def S_of(psi, dA, dB):   # needs dB=2
    return sp.Matrix(dA, dA, lambda a, ap: sp.expand(sum(e2(b, bp)*e2(k, kp)*psi[a, b, k]*psi[ap, bp, kp]
                                           for b in range(2) for bp in range(2) for k in range(2) for kp in range(2))))
def detpair(S1, S2):
    return sp.expand(S1.trace()*S2.trace()-(S1*S2).trace())

ok = True
# ---------- (S1) det beta identity at d=2: det(X^T E Y) = 1/4(<T,T>_det + <S,S>_det) ----------
psi = tensor('x', 2, 2); phi = tensor('y', 2, 2)
N = sp.Matrix(2, 2, lambda k, l: sum(psi[a, b, k]*e2(a, ap)*e2(b, bp)*phi[ap, bp, l]
                                     for a in range(2) for ap in range(2) for b in range(2) for bp in range(2)))
lhs = sp.expand(N.det())
TX, TY = T_of(psi, 2, 2), T_of(phi, 2, 2)
SX, SY = S_of(psi, 2, 2), S_of(phi, 2, 2)
rhs = sp.Rational(1, 4)*(detpair(TX, TY)+detpair(SX, SY))
r = sp.expand(lhs-rhs)
print('(S1) det(X^T E Y) - 1/4(<T,T>+<S,S>) =', r); ok &= (r == 0)
# also check that other constant pairs fail (constants are forced)
a_, b_ = sp.symbols('a b')
sol = sp.solve(sp.Poly(sp.expand(lhs-a_*detpair(TX, TY)-b_*detpair(SX, SY)), *list(psi.values()), *list(phi.values())).coeffs(), [a_, b_])
print('     unique constants:', sol)

# ---------- (S2) ||T_X||_F^2 = 4 (D^A_X)^2 at dA=2, dB=3 (and S at dB=2, dA=3) ----------
def check_TD(dA, dB, which):
    psi = tensor('p', dA, dB); cps = {k: sp.Symbol('c'+str(v)) for k, v in psi.items()}
    M = T_of(psi, dA, dB) if which == 'A' else S_of(psi, dA, dB)
    Mc = T_of(cps, dA, dB) if which == 'A' else S_of(cps, dA, dB)
    normsq = sp.expand(sum(M[i, j]*Mc[i, j] for i in range(M.rows) for j in range(M.cols)))
    # (D^A)^2 = 1/2 <u0 u1|(1-F_A)(1+F_B)|u0 u1>, u_k[a,b] = psi[a,b,k]
    def G(K):
        s = 0
        for a1, b1, a2, b2 in product(range(dA), range(dB), range(dA), range(dB)):
            # ket u0[a1,b1] u1[a2,b2] permuted by F_K, bra conj
            A1, B1, A2, B2 = a1, b1, a2, b2
            if 'A' in K: A1, A2 = a2, a1
            if 'B' in K: B1, B2 = b2, b1
            s += cps[a1, b1, 0]*cps[a2, b2, 1]*psi[A1, B1, 0]*psi[A2, B2, 1]
        return s
    if which == 'A':
        D2 = sp.Rational(1, 2)*(G('')-G('A')+G('B')-G('AB'))
    else:
        D2 = sp.Rational(1, 2)*(G('')+G('A')-G('B')-G('AB'))
    r = sp.expand(normsq-4*D2)
    print(f'(S2) ||{"T" if which=="A" else "S"}||^2 - 4 (D^{which})^2 at (dA,dB)=({dA},{dB}):', r)
    return r == 0
ok &= check_TD(2, 3, 'A'); ok &= check_TD(2, 2, 'A'); ok &= check_TD(3, 2, 'B')

# ---------- (S3) Lemma 4.1 in normal form ----------
c, s = sp.symbols('c s')
P = sp.symbols('p0 p1'); Q = sp.symbols('q0 q1'); R = sp.symbols('r0 r1'); U = sp.symbols('u0 u1')
Pc = sp.symbols('P0 P1'); Qc = sp.symbols('Q0 Q1'); Rc = sp.symbols('R0 R1'); Uc = sp.symbols('U0 U1')
# X_c: psi[a,b,k]: |0>|e0>|0> + |1>|m1>|1>, m1=(c,s)
Xc = {(a, b, k): 0 for a in range(2) for b in range(2) for k in range(2)}
Xc[0, 0, 0] = 1; Xc[1, 0, 1] = c; Xc[1, 1, 1] = s
# Y: B-slice t is [[p_t,q_t],[r_t,u_t]] indexed (a,k)
Y = {}; Yc = {}
for t in range(2):
    Y[0, t, 0], Y[0, t, 1], Y[1, t, 0], Y[1, t, 1] = P[t], Q[t], R[t], U[t]
    Yc[0, t, 0], Yc[0, t, 1], Yc[1, t, 0], Yc[1, t, 1] = Pc[t], Qc[t], Rc[t], Uc[t]
# C = X Y^dagger as a 4x4 matrix on A(x)B, C[(a,b),(a',b')] = sum_k X[a,b,k] conj(Y[a',b',k])
C = sp.Matrix(4, 4, lambda i, j: sum(Xc[i//2, i % 2, k]*Yc[j//2, j % 2, k] for k in range(2)))
Cbar = sp.Matrix(4, 4, lambda i, j: sum(Xc[i//2, i % 2, k]*Y[j//2, j % 2, k] for k in range(2)))  # conj(C) with c,s real
def ptrA(M):
    return sp.Matrix(2, 2, lambda b, bp: sum(M[a*2+b, a*2+bp] for a in range(2)))
def fro2(M, Mb):
    return sp.expand(sum(M[i, j]*Mb[i, j] for i in range(M.rows) for j in range(M.cols)))
ellA = fro2(C, Cbar)-fro2(ptrA(C), ptrA(Cbar))
claim = sum(Q[i]*Qc[i]+R[i]*Rc[i] for i in range(2))-c*(sum(Pc[i]*U[i] for i in range(2))+sum(P[i]*Uc[i] for i in range(2)))
r = sp.expand((ellA-claim).subs(s**2, 1-c**2))
print('(S3i) ell_A(X_c Y^+) - claimed formula =', r); ok &= (r == 0)
TXc = T_of(Xc, 2, 2)/2
r = sp.simplify(TXc-sp.Matrix([[c, s/2], [s/2, 0]]))
print('(S3ii) T_Xc/2 - [[c,s/2],[s/2,0]] =', r.T); ok &= (r == sp.zeros(2, 2))
Pv, Qv, Rv, Uv = [sp.Matrix(v) for v in (P, Q, R, U)]
sym = lambda Mx: (Mx+Mx.T)/2
r = sp.expand(T_of(Y, 2, 2)/2-sym(Pv*Uv.T-Qv*Rv.T))
print('(S3iii) T_Y/2 - sym(PU^T-QR^T) =', r.T); ok &= (r == sp.zeros(2, 2))
SXc, SYy = S_of(Xc, 2, 2), S_of(Y, 2, 2)
wedge = lambda A, B: A[0]*B[1]-A[1]*B[0]
r1 = sp.expand(sp.Rational(1, 2)*detpair(SXc, SYy))
target = sp.expand(s*(wedge(P, U)-wedge(Q, R)))
print('(S3iv) 1/2<S_Xc,S_Y>_det =', sp.factor(r1), ' ; equals ±s(P^U - Q^R)?', sp.expand(r1-target) == 0 or sp.expand(r1+target) == 0)
ok &= sp.expand(r1-target) == 0 or sp.expand(r1+target) == 0
# (v) Tr(C Ctilde) with Ctilde = E C^T E
E = sp.Matrix(sp.kronecker_product(eps, eps)) if hasattr(sp, 'kronecker_product') else None
from sympy.physics.quantum import TensorProduct
E = TensorProduct(eps, eps)
# Tr(C Ctilde) is holomorphic in C... it's Tr(C E C^T E); involves conj(Y) twice
trCC = sp.expand((C*E*C.T*E).trace())
target = s*(wedge(Pc, Uc)+wedge(Qc, Rc))
print('(S3v) Tr(C C~) =', sp.factor(trCC), '; |.|/2 = s|P^U+Q^R| (conj)?',
      sp.expand(trCC/2-target) == 0 or sp.expand(trCC/2+target) == 0)
ok &= sp.expand(trCC/2-target) == 0 or sp.expand(trCC/2+target) == 0

# ---------- (S4) covariance rules, Lemma 2.1 (polynomial identities) ----------
psi = tensor('x', 2, 2)
Mm = sp.Matrix(2, 2, sp.symbols('m0:4')); Wm = sp.Matrix(2, 2, sp.symbols('w0:4')); Gm = sp.Matrix(2, 2, sp.symbols('g0:4'))
new = {}
for a, b, k in product(range(2), repeat=3):
    new[a, b, k] = sp.expand(sum(Mm[a, a2]*Wm[b, b2]*psi[a2, b2, k2]*Gm[k2, k] for a2 in range(2) for b2 in range(2) for k2 in range(2)))
r = sp.expand(T_of(new, 2, 2)-Mm.det()*Gm.det()*Wm*T_of(psi, 2, 2)*Wm.T)
print('(S4) T transformation residual zero:', r == sp.zeros(2, 2)); ok &= r == sp.zeros(2, 2)
r = sp.expand(S_of(new, 2, 2)-Wm.det()*Gm.det()*Mm*S_of(psi, 2, 2)*Mm.T)
print('(S4) S transformation residual zero:', r == sp.zeros(2, 2)); ok &= r == sp.zeros(2, 2)
S1 = sp.Matrix(2, 2, sp.symbols('s0:4')); S2 = sp.Matrix(2, 2, sp.symbols('t0:4'))
r = sp.expand(detpair(Mm*S1*Mm.T, Mm*S2*Mm.T)-Mm.det()**2*detpair(S1, S2))
print('(S4) <MSM^T,MS\'M^T>_det = det(M)^2 <S,S\'>_det (S arbitrary, not only symmetric):', r == 0); ok &= r == 0

# ---------- (S5) Lemma 5.1(b) ----------
Pc_ = sp.Matrix(Pc); Uc_ = sp.Matrix(Uc)
Gs = sym(Pv*Uv.T); Gsc = sym(Pc_*Uc_.T)
nG = fro2(Gs, Gsc)
ip = sum(Pc[i]*U[i] for i in range(2)); ipc = sum(P[i]*Uc[i] for i in range(2))
r = sp.expand(nG-sp.Rational(1, 2)*(sum(P[i]*Pc[i] for i in range(2))*sum(U[i]*Uc[i] for i in range(2))+ip*ipc))
print('(S5) ||sym PU^T||^2 identity residual:', r); ok &= r == 0
r = sp.expand(Gs.det()+sp.Rational(1, 4)*wedge(P, U)**2)
print('(S5) det sym PU^T = -(P^U)^2/4 residual:', r); ok &= r == 0
lag = sp.expand(sum(P[i]*Pc[i] for i in range(2))*sum(U[i]*Uc[i] for i in range(2))-ip*ipc-wedge(P, U)*wedge(Pc, Uc))
print('(S5) Lagrange identity residual:', lag); ok &= lag == 0
print('\nALL SYMBOLIC CHECKS PASS' if ok else '\n*** SOME SYMBOLIC CHECK FAILED ***')
