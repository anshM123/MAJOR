"""3-replica relaxation at n + thin-copy localizers E[q_n(P_w C P_w) ||(I (x) <u|_n) z||^2] >= 0 (3x3 PSD in u)."""
import numpy as np, sys, time
from loc3 import Relax, solve, herm_to_real
from genloc import Factor, q_localizer_row
n = int(sys.argv[1]); target = sys.argv[2] if len(sys.argv) > 2 else 'Qm'
I3 = np.eye(3)
def Pw(th):
    w = np.array([np.cos(th), 1j*np.sin(th), 0]); return I3 - np.outer(w, w.conj())
t0 = time.time()
R = Relax(n, verbose=True)
psd = []
for th in np.linspace(0, np.pi/4, 5):
    for sign in (-1, 1):
        mats = [I3]*(n-1) + [Pw(th)]
        K = Factor(mats, None); Kb = Factor(mats, None, conj=True)
        terms = [(1.0, K, K), (float(sign), Kb, Kb)]
        F = np.zeros((3, 3, R.norb), complex)
        for k in range(3):
            for l in range(3):
                h1 = Factor([I3]*(n-1) + [np.outer(I3[0], I3[k])], None)
                h2 = Factor([I3]*(n-1) + [np.outer(I3[0], I3[l])], None, conj=True)
                F[k, l] = q_localizer_row(R, terms, (h1, h2))
        print('theta %.3f sign %d herm err %.1e' % (th, sign, np.abs(F - F.conj().transpose(1, 0, 2)).max()), flush=True)
        psd.append(herm_to_real(0.5 * (F + F.conj().transpose(1, 0, 2))))
print('localizers built %.0fs' % (time.time() - t0), flush=True)
s0 = solve(R)
print('plain: %.6e' % s0.obj_val, flush=True)
s = solve(R, extra_psd=psd)
print('n=%d 3-replica + thin-copy localizers: %s %.6e %.6e (%.0fs)' % (n, s.status, s.obj_val, s.obj_val_dual, time.time() - t0), flush=True)
