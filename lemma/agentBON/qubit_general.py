# verify the qubit general-X chain:  ||X||^2 - S1 + S2 = Q_Psi(X) + Q_r(X),
#   Q_r(X) = sum_C r(|C|) <vecX, R_C vecX> >= 0,   r(c) = 2c^2-4c+1-(-1)^c
#   Q_Psi(X) = sum_{kl} s_k s_l conj(c_kl) c_lk,  c_ab = 2^{n/2} <Psi, x_a (x) y_b>,  Psi = (x)_i psi^-_i
# and |c_ab| <= 1, hence S1 - S2 <= ||X||_1^2.
import numpy as np, itertools
rng = np.random.default_rng(3); d = 2
def ptr2(X, J, n):
    T = X.reshape([d]*(2*n)); L = 'abcdefghijklmnopqrstuvwxyz'; ins = list(L[:2*n])
    for j in J: ins[j+n] = ins[j]
    out = ''.join(ins[i] for i in range(n) if i not in J) + ''.join(ins[n+i] for i in range(n) if i not in J)
    return np.linalg.norm(np.einsum(''.join(ins)+'->'+out, T))**2
for n in (3,4,5):
    D = d**n
    for trial in range(3):
        r_ = rng.integers(1, D+1)
        X = (rng.standard_normal((D,r_))+1j*rng.standard_normal((D,r_))) @ (rng.standard_normal((r_,D))+1j*rng.standard_normal((r_,D)))
        X /= np.linalg.norm(X)
        S1 = sum(ptr2(X,(i,),n) for i in range(n)); S2 = sum(ptr2(X,J,n) for J in itertools.combinations(range(n),2))
        U, s, Vh = np.linalg.svd(X); x = U; y = Vh.conj().T
        psi = np.array([0,1,-1,0])/np.sqrt(2)
        Psi = psi
        for i in range(n-1): Psi = np.kron(Psi, psi)
        # Psi lives on (site1 copy1, site1 copy2, site2 copy1, ...) ; reorder to (copy1 sites, copy2 sites)
        Psi = Psi.reshape([2]*(2*n)).transpose([2*i for i in range(n)]+[2*i+1 for i in range(n)]).reshape(D, D)  # Psi[a,b]
        c = 2**(n/2) * (x.T @ Psi.conj() @ y.conj()).conj()   # c[a,b] = 2^{n/2} <Psi, x_a (x) y_b> = 2^{n/2} sum conj(Psi[i,j]) x_a[i] y_b[j]
        c = 2**(n/2) * np.einsum('ij,ia,jb->ab', Psi.conj(), x, y)
        QPsi = np.einsum('k,l,kl,lk->', s, s, c.conj(), c).real
        lhs = 1 - S1 + S2
        print(n, f"rank {r_:3d}  ||X||^2-S1+S2={lhs:+.6f}  Q_Psi={QPsi:+.6f}  Q_r=lhs-Q_Psi={lhs-QPsi:+.6f}  max|c|={np.abs(c).max():.4f}  S1-S2-||X||_1^2={S1-S2-s.sum()**2:+.4f}")
# independent check of the two pieces for the last X
alt = sum((-1)**len(J)*ptr2(X,J,n) for k in range(n+1) for J in itertools.combinations(range(n),k))
v = X.reshape([d]*(2*n)).transpose([a for i in range(n) for a in (i,i+n)]).reshape([4]*n)  # vec X with (x_i, ybar_i) pairs
phi = np.eye(2).ravel()/np.sqrt(2); Pp = np.outer(phi,phi); Pm = np.eye(4)-Pp
Qr = 0
for C in itertools.product([0,1], repeat=n):
    w = v
    for i,cc in enumerate(C): w = np.moveaxis(np.tensordot(Pp if cc else Pm, w, axes=([1],[i])), 0, i)
    c_ = sum(C); Qr += (2*c_*c_-4*c_+1-(-1)**c_)*np.vdot(v,w).real
print("check: sum_J (-1)^|J| ||Tr_J X||^2 =", round(alt,10), " vs Q_Psi", round(QPsi,10), ";  Q_r direct", round(Qr,10), " vs residual", round(lhs-QPsi,10))
