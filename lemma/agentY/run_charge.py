import numpy as np, time, sys, itertools
from ycore import *; from anchors import *; from chargefo import *
k = int(sys.argv[1]); names = sys.argv[2].split(','); mode = sys.argv[3] if len(sys.argv) > 3 else 't3'
logf = open('log_charge_k%d_%s.txt' % (k, sys.argv[2].replace(',', '_')), 'a')
def log(s): print(s, flush=True); logf.write(s + '\n'); logf.flush()
t0 = time.time(); S = Setup(k); log('setup %.0fs' % (time.time()-t0))
def dicke(k, m):
    v = 0
    for pos in itertools.combinations(range(k), m):
        v = v + word(''.join('1' if r in pos else '0' for r in range(k)))
    return v
for name in names:
    if name == 'w': a = wstate(k)
    elif name == 'ghz': a = ghz(k)
    elif name == 'pw': a = 5*wstate(k)*np.sqrt(k) + word('2'*k)
    elif name == 'wt': a = wstate(k)*np.sqrt(k) + 0.3*word('2'*k)
    elif name.startswith('wt_'): a = wstate(k)*np.sqrt(k) + float(name[3:])*word('2'*k)
    elif name == 'dicke2': a = dicke(k, 2)
    elif name == 'dicke2t': a = dicke(k, 2) + 1.0*word('2'*k)
    elif name == 'w012': a = wstate(k)*np.sqrt(k) + sum(word(''.join('2' if r == j else '0' for r in range(k))) for j in range(k))*0.7
    elif name.startswith('eps'): a = word('1'+'0'*(k-1)) + 10*word('0'+'1'+'0'*(k-2)) + 10*word('0'*(k-1)+'1') + word('2'*k)
    a = np.real(a); a = a/np.linalg.norm(a)
    t1 = time.time()
    cf = ChargeFO(S, a, lowpen=1e4 if mode == 'lp' else None)
    log('%s k=%d %s  (setup %.0fs)' % (name, k, cf.info(), time.time()-t1))
    log('%s raw margins %s' % (name, np.round(cf.margins(cf.B0), 5)))
    t, Y = cf.solve(betas=(100, 300, 1000, 3000), maxiter=300, log=log)
    log('%s FINAL %s >= %.6f margins %s nfev %d  %.0fs' % (name, mode, t, np.round(cf.margins(Y), 6), cf.nfev, time.time()-t1))
