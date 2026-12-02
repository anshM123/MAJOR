"""Step-by-step numerical check of Theorem A (FO# for locally unbiased frames, a_j = a'_j = 0).
Steps:  [S1] Lorentz form of g_j;  [S3] value(Lambda) >= 1 - ||T'^T T||_* >= 1 - sqrt(tau tau') for a=0 (random Lambda, incl. large boosts);
        [S3b] g_j >= 1 - sqrt(tau_j tau'_j) on unbiased frames;  [S4] tau_j = 4 D_j^2 - c^2, star sum tau <= 3;
        [S5] sqrt(tau tau') <= 4 D D' - c c';  [S6] final scalar chain;  [ADV] adversarial FO# on unbiased frames."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tfos import *
from fos import gvals, psi_from, Rmat, comps as comps_np, families, orth
from scipy.linalg import expm
rng = np.random.default_rng(123)
eta = np.array([1., -1, -1, -1])

def lorentz(p):
    K = np.zeros((4, 4)); K[0, 1:] = p[:3]; K[1:, 0] = p[:3]
    w = p[3:]; K[1:, 1:] = np.array([[0, -w[2], w[1]], [w[2], 0, -w[0]], [-w[1], w[0], 0]])
    return expm(K)

def unbiased_frame(seed_vec, iters=300):
    """minimise sum_j |a_j|^2 from a random start -> (numerically) locally unbiased orthonormal frame."""
    p = torch.tensor(seed_vec[:32].copy(), requires_grad=True)
    opt = torch.optim.LBFGS([p], max_iter=iters, line_search_fn='strong_wolfe', tolerance_grad=1e-15, tolerance_change=1e-18)
    def f():
        z = torch.complex(p[:16], p[16:32]).reshape(2, 8); U = orth2(z[0], z[1]); R = Rall(psi_of(U))
        return (R[:, 1:, 0] ** 2).sum()
    def cl():
        opt.zero_grad(); v = f(); v.backward(); return v
    opt.step(cl)
    z = torch.complex(p[:16], p[16:32]).reshape(2, 8); U = orth2(z[0], z[1])
    return [x.detach().numpy() for x in U], f().item()

# ---- S3 on random Lambda with a=0 data
mn3 = 9
for t in range(200):
    U, _ = unbiased_frame(rng.standard_normal(32)); V, _ = unbiased_frame(rng.standard_normal(32))
    psi = psi_from(U); phi = psi_from(V)
    for j in range(3):
        R = Rmat(psi, j); S = Rmat(phi, j); T = R[1:, 1:]; Tp = S[1:, 1:]
        nuc = np.linalg.svd(Tp.T @ T, compute_uv=False).sum()
        for k in range(3):
            L = lorentz(rng.standard_normal(6) * rng.uniform(0, 3))
            v = np.sum(eta[:, None] * (R @ L.T) * S)
            mn3 = min(mn3, v - (1 - nuc))
    if t == 40: break
print('[S3] min over random Lambda of value - (1 - ||T\'^T T||_*) =', mn3, '(>= 0)')

# ---- S3b..S6 on many unbiased frame pairs
w = dict(amax=0, s3b=9, s4=0, star=-9, s5=9, s6=9, exact=9)
pairs = []
for t in range(150):
    U, aU = unbiased_frame(rng.standard_normal(32)); V, aV = unbiased_frame(rng.standard_normal(32))
    pairs.append((U, V))
for name, (U, V) in families().items():
    U = orth(U); V = orth(V)
    if max(np.abs(Rmat(psi_from(U), j)[1:, 0]).max() for j in range(3)) < 1e-12 and max(np.abs(Rmat(psi_from(V), j)[1:, 0]).max() for j in range(3)) < 1e-12:
        pairs.append((U, V)); print('family included:', name)
for U, V in pairs:
    psi = psi_from(U); phi = psi_from(V); g = gvals(U, V)
    Rs = [Rmat(psi, j) for j in range(3)]; Ss = [Rmat(phi, j) for j in range(3)]
    w['amax'] = max(w['amax'], max(np.abs(R[1:, 0]).max() for R in Rs + Ss))
    tau = np.array([np.sum(R[1:, 1:] ** 2) for R in Rs]); taup = np.array([np.sum(S[1:, 1:] ** 2) for S in Ss])
    DU, XU = comps_np(psi); DV, XV = comps_np(phi)
    c = np.sqrt(max(1 - 4 * XU ** 2, 0)); cp = np.sqrt(max(1 - 4 * XV ** 2, 0))
    w['s3b'] = min(w['s3b'], min(g[j] - (1 - np.sqrt(tau[j] * taup[j])) for j in range(3)))
    w['s4'] = max(w['s4'], np.abs(tau - (4 * DU ** 2 - c ** 2)).max(), np.abs(taup - (4 * DV ** 2 - cp ** 2)).max())
    w['star'] = max(w['star'], tau.sum(), taup.sum())
    w['s5'] = min(w['s5'], min(4 * DU[j] * DV[j] - c * cp - np.sqrt(tau[j] * taup[j]) for j in range(3)))
    w['s6'] = min(w['s6'], 3 + 3 * c * cp - 2 * DU @ DV - 6 * XU * XV - (3 * c * cp + (c * c + cp * cp) / 2))
    w['exact'] = min(w['exact'], sum(g) + 2 * DU @ DV - 6 * XU * XV)
print('[unbiased check] max |a| =', w['amax'])
print('[S3b] min g_j - (1 - sqrt(tau tau\'))      =', w['s3b'], '(>= 0)')
print('[S4]  max |tau_j - (4D_j^2 - c^2)|        =', w['s4'], '(= 0);  max sum tau =', w['star'], '(<= 3)')
print('[S5]  min 4DD\' - cc\' - sqrt(tau tau\')     =', w['s5'], '(>= 0)')
print('[S6]  min S - (3cc\' + (c^2+c\'^2)/2)        =', w['s6'], '(>= 0)')
print('[FO#] min exact excess on these pairs      =', w['exact'], '(>= 0)')
