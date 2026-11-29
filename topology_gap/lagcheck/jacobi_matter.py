"""Check of the matter coefficient (Section 2, 'Matter term'):
   J'' = -K J = (1 - m) J, J(0)=1, J'(0)=0, m = 1+K = 8 pi G rho in [0,1];
   int_0^R J = sinh R - int_0^R [cosh(R-s)-1] m J ds  >=  sinh R - (sqrt2-1) int_0^R m J   (R <= r0)."""
import math
import numpy as np
from scipy.integrate import solve_ivp

r0 = math.asinh(1.0)
rng = np.random.default_rng(3)
worst_id, worst_ratio, viol = 0.0, 0.0, 0
for trial in range(3000):
    K = 6
    c, w, a = rng.uniform(0, r0, K), rng.uniform(0.005, 0.5, K), rng.uniform(0, 3, K)
    m = lambda s: 1 - math.exp(-sum(a[i] * math.exp(-((s - c[i]) / w[i]) ** 2) for i in range(K)))
    R = rng.uniform(0.05, r0)
    def f(s, z):
        J, Jp, I, M, W = z
        mm = m(s)
        return [Jp, (1 - mm) * J, J, mm * J, 0.0]
    sol = solve_ivp(f, [0, R], [1, 0, 0, 0, 0], rtol=1e-11, atol=1e-13, dense_output=True)
    J = lambda s: sol.sol(s)[0]
    ss = np.linspace(0, R, 4001)
    integrand = np.array([(math.cosh(R - s) - 1) * m(s) * J(s) for s in ss])
    corr = np.trapezoid(integrand, ss)
    I, M = sol.y[2, -1], sol.y[3, -1]
    worst_id = max(worst_id, abs(I - (math.sinh(R) - corr)))
    if M > 1e-9:
        worst_ratio = max(worst_ratio, (math.sinh(R) - I) / M)
    viol += I < math.sinh(R) - (math.sqrt(2) - 1) * M - 1e-9
print("identity max error:", worst_id)
print("max (sinh R - int J)/int mJ over 3000 random profiles: %.5f   (sqrt2-1 = %.5f), violations: %d"
      % (worst_ratio, math.sqrt(2) - 1, viol))
# sharpness: matter concentrated at s = 0 (next to the boundary geodesic), R = r0
for eps in [0.1, 0.01, 0.001]:
    m = lambda s: 1.0 if s < eps else 0.0
    sol = solve_ivp(lambda s, z: [z[1], (1 - m(s)) * z[0], z[0], m(s) * z[0]], [0, r0], [1, 0, 0, 0],
                    rtol=1e-12, atol=1e-14, max_step=eps / 20)
    I, M = sol.y[2, -1], sol.y[3, -1]
    print("   flat layer of width %.3f at the boundary: ratio = %.5f" % (eps, (math.sinh(r0) - I) / M))
print("=> coefficient sqrt2-1 is correct and sharp for this step; total matter coefficient 1 + (sqrt2-1) = sqrt2.")
