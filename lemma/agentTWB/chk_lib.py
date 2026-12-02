"""Check twb.py against agentT23/lib.py brute force (two-copy matrices) at n=3 (d=2,3) and n=4 (d=2)."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch, importlib.util
import twb
spec = importlib.util.spec_from_file_location('t23lib', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'agentT23', 'lib.py'))
L = importlib.util.module_from_spec(spec); spec.loader.exec_module(L)
rng = np.random.default_rng(1)
for n, d in [(3, 2), (3, 3), (4, 2)]:
    D = d ** n; errP = errD = 0
    for trial in range(3):
        z = rng.standard_normal((4, D)) + 1j * rng.standard_normal((4, D))
        U, V = twb.frame_np(*z, n, d)
        Un = [U[k].reshape(-1).numpy() for k in range(2)]; Vn = [V[k].reshape(-1).numpy() for k in range(2)]
        Pb = L.Pmats_np(Un, Vn, n, d)
        f, tU, tV = twb.fvals(U, V, n); P = twb.Pmats(f, n)
        errP = max(errP, max(np.abs(P[S].numpy() - Pb[S]).max() for S in twb.nonempty(n)))
        Db = L.Dcomp_np(Un[0], Un[1], n, d); Dm = twb.Dsq(tU, n)
        errD = max(errD, max(abs(Dm[K].item() - Db[K]) for K in Db))
        sD = sum(Dm[K].item() for K in Dm)
    print(f'n={n} d={d}: max|P - brute| = {errP:.1e}, max|D^K^2 - brute| = {errD:.1e}, sum_K (D^K)^2 = {sD:.12f}')
# fast transforms vs direct Moebius / Walsh
for n in [3, 4, 5]:
    z = rng.standard_normal((4, 2 ** n)) + 1j * rng.standard_normal((4, 2 ** n)); U, V = twb.frame_np(*z, n, 2)
    f, tU, tV = twb.fvals(U, V, n); P = twb.Pmats(f, n); DU = twb.Dsq(tU, n); DV = twb.Dsq(tV, n)
    Pf, DUf, DVf = twb.fast(U, V, n)
    print(f'n={n}: fast vs direct P err {max(abs(Pf[S]-P[S]).max().item() for S in P):.1e}, D err {max(abs(DUf[K]-DU[K]).item()+abs(DVf[K]-DV[K]).item() for K in DU):.1e}')
