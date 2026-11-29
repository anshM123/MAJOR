"""Job A / Job B driver: build the site-reduced four-replica relaxation and solve it with Clarabel.

  python jobA.py --k 4 --variant tomar1|tomar2|complete|full [--t 0.5] [--threads 24] [--out results/A_k4_tomar1]
  Job B strengthenings (jobB.py): --ep3 c1,c2,...   (EP_3 slice localizing classes at |<x|y>| = c)
                                  --ep4loc 0.4979   (Tomar's EP_4(t') times degree-1/2 Gram multipliers)
Outputs <out>.json (value, status, sizes, timings, peak memory) and <out>_sol.npz (primal x, dual z, cone list)
used by exact_round.py.  The built problem is cached in <out>_prob.npz, so a re-submission after a timeout skips
the build (the solve itself cannot be checkpointed with Clarabel: request enough time).
"""
import argparse, json, os, sys, time, resource
import numpy as np
import scipy.sparse as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, 'lib'))
import symred  # noqa: E402


def peak_gb():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024 ** 2


def build_problem(a):
    t0 = time.time()
    ns = (a.d,) * a.k + (2,)
    P = symred.Problem(ns, 4, a.t)
    fams, cl = symred.tomar_classes(a.variant)
    S = symred.SDP(P, fams, verbose=True, seed=a.seed)
    S.set_objective()
    S.add_equalities()
    for F, rows in cl:
        S.add_class(F, rows)
    extra_lin = []
    if getattr(a, 'ep3', None) or getattr(a, 'ep4loc', None) or getattr(a, 'ep3lin', False):
        import jobB
        extra_lin = jobB.add_strengthenings(S, a)
    S.build_time = time.time() - t0
    return S, extra_lin


def save_problem(S, extra_lin, fn):
    A_eq, b_eq = S.assemble()
    d = dict(c=S.c, tau=S.tau, nvar=S.nvar, A_eq=A_eq, b_eq=b_eq,
             psd_m=np.array([p['m'] for p in S.psd]),
             lin=np.array([r for r, _ in extra_lin]) if extra_lin else np.zeros((0, S.nvar)),
             lin_b=np.array([v for _, v in extra_lin]) if extra_lin else np.zeros(0))
    Ap = sp.vstack([p['A'] for p in S.psd]).tocsr() if S.psd else sp.csr_matrix((0, S.nvar))
    np.savez(fn, c=d['c'], tau=d['tau'], nvar=d['nvar'], psd_m=d['psd_m'], lin=d['lin'], lin_b=d['lin_b'],
             Aeq_data=A_eq.data, Aeq_ind=A_eq.indices, Aeq_ptr=A_eq.indptr, Aeq_shape=A_eq.shape, b_eq=b_eq,
             Ap_data=Ap.data, Ap_ind=Ap.indices, Ap_ptr=Ap.indptr, Ap_shape=Ap.shape)


class Loaded:
    """Minimal stand-in for symred.SDP from a cached problem file."""
    def __init__(self, fn):
        z = np.load(fn)
        self.c = z['c']; self.tau = z['tau']; self.nvar = int(z['nvar'])
        A_eq = sp.csr_matrix((z['Aeq_data'], z['Aeq_ind'], z['Aeq_ptr']), shape=tuple(z['Aeq_shape']))
        self.eq_rows = [A_eq]; self._beq = z['b_eq']
        Ap = sp.csr_matrix((z['Ap_data'], z['Ap_ind'], z['Ap_ptr']), shape=tuple(z['Ap_shape']))
        self.psd = []
        o = 0
        for m in z['psd_m']:
            tt = int(m * (m + 1) // 2)
            self.psd.append(dict(m=int(m), A=Ap[o:o + tt]))
            o += tt
        self.extra = [(r, v) for r, v in zip(z['lin'], z['lin_b'])]
        self.verbose = True
        self.build_time = 0.0

    def assemble(self):
        return self.eq_rows[0], self._beq

    reduce_equalities = symred.SDP.reduce_equalities
    stats = symred.SDP.stats
    solve_clarabel = symred.SDP.solve_clarabel


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument('--k', type=int, default=2)
    ap.add_argument('--d', type=int, default=3)
    ap.add_argument('--variant', default='tomar1')
    ap.add_argument('--t', type=float, default=0.5)
    ap.add_argument('--threads', type=int, default=int(os.environ.get('SLURM_CPUS_PER_TASK', '2')))
    ap.add_argument('--method', default=None, help='clarabel direct_solve_method (qdldl, faer, ...)')
    ap.add_argument('--tol', type=float, default=1e-9)
    ap.add_argument('--max_iter', type=int, default=300)
    ap.add_argument('--seed', type=int, default=0)
    ap.add_argument('--out', default=None)
    ap.add_argument('--build_only', action='store_true')
    ap.add_argument('--ep3', default=None, help='comma list of c values for the EP3 slice localizing classes')
    ap.add_argument('--ep3lin', action='store_true', help='only the linear (degree-0) EP3 slice inequalities')
    ap.add_argument('--ep4loc', default=None, help="t' of the proved EP4(t') (e.g. 0.4979) for localizing")
    ap.add_argument('--locdeg', type=int, default=2, help='multiplier degree for the localizing classes (1 or 2)')
    a = ap.parse_args(argv)
    if a.out is None:
        tag = a.variant + (f'_ep3{a.ep3}' if a.ep3 else '') + (f'_ep4{a.ep4loc}' if a.ep4loc else '')
        a.out = os.path.join(HERE, 'results', f'k{a.k}_{tag}_t{a.t}')
    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    probfn = a.out + '_prob.npz'
    info = dict(args=vars(a))
    t0 = time.time()
    if os.path.exists(probfn):
        print('loading cached problem', probfn, flush=True)
        S = Loaded(probfn); extra = S.extra
    else:
        S, extra = build_problem(a)
        save_problem(S, extra, probfn)
    info.update(build_time=time.time() - t0, sizes=S.stats(), n_lin=len(extra), peak_gb_after_build=peak_gb())
    print('sizes', info['sizes'], 'build %.1fs' % info['build_time'], 'peak %.2f GB' % peak_gb(), flush=True)
    json.dump(info, open(a.out + '.json', 'w'), indent=1, default=str)
    if a.build_only:
        return info
    sol = S.solve_clarabel(threads=a.threads, tol=a.tol, max_iter=a.max_iter, method=a.method,
                           extra_lin=extra or None)
    info.update(status=str(sol.status), primal=sol.obj_val, dual=sol.obj_val_dual, iterations=sol.iterations,
                solve_time=S.solve_time, peak_gb=peak_gb())
    print(f'RESULT k={a.k} variant={a.variant} t={a.t}: status {sol.status} primal {sol.obj_val:+.9e} '
          f'dual {sol.obj_val_dual:+.9e} iters {sol.iterations} solve {S.solve_time:.0f}s peak {peak_gb():.2f} GB',
          flush=True)
    np.savez(a.out + '_sol.npz', x=np.array(sol.x), z=np.array(sol.z), s=np.array(sol.s))
    json.dump(info, open(a.out + '.json', 'w'), indent=1, default=str)
    return info


if __name__ == '__main__':
    main()
