"""min over ALL qutrit co-ranges of q_{n,s}(C)/||C||_F^2 for range(C) = span{x1, x2} (x's in qubit letters, orthonormal).
Compressed form: Gfrak_ab = (x_a^dag (x) 1) W^{(x)n} (x_b (x) 1) = Lam^{(x)n}(conj(x_a) x_b^T) on co^n.
Co-sites carrying letter 2 decouple: on a set Z of such sites the block is Lam^{(x)(n-|Z|)}(Tr_Z(conj(x_a) x_b^T)) [proved in UA.md].
For symmetric x only |Z| matters."""
import numpy as np, sys
from schur_q import apply_site_maps, superops
from core import dicke
def ptrace_last(Z, n, z):
    m = n - z
    T = Z.reshape(2 ** m, 2 ** z, 2 ** m, 2 ** z)
    return np.einsum('aibi->ab', T)
n = int(sys.argv[1]); k1 = int(sys.argv[2]); k2 = int(sys.argv[3]); s = float(sys.argv[4]); M = int(sys.argv[5])
Lam, Xi, Rs = superops(s, 2)
D1 = dicke(n, k1, d=2); D1 /= np.linalg.norm(D1); D2 = dicke(n, k2, d=2); D2 /= np.linalg.norm(D2)
# the plane is span{D1,D2}; the frame does not matter for the minimum over co-ranges
X = [D1, D2]
best = np.inf; where = None
for z in range(0, n + 1):
    m = n - z
    blocks = [[None, None], [None, None]]
    for a in range(2):
        for b in range(2):
            Zab = np.outer(X[a].conj(), X[b])
            Zr = ptrace_last(Zab, n, z) if z > 0 else Zab
            blocks[a][b] = apply_site_maps(Zr, Lam, m) if m > 0 else Zr
    Gf = np.block(blocks); Gf = 0.5 * (Gf + Gf.conj().T)
    lm = np.linalg.eigvalsh(Gf).min()
    if lm < best: best, where = lm, z
    print(f"  z={z:2d} (co-sites with letter 2): lambda_min = {lm:.6e}", flush=True)
print(f"n={n} plane span(D{k1},D{k2}) s={s}: min_C q/||C||^2 = {best:.6e} (at z={where});  2^(1-n) = {2.0**(1-n):.3e}")
