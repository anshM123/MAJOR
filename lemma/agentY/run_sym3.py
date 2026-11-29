import numpy as np, time, sys
from ycore import *; from anchors import *; from symsdp import *
S = Setup(3)
names = sys.argv[1].split(',')
for name in names:
    a = {'w': wstate(3), 'ghz': ghz(3), 'pw': xiong_pw(), 'eps0': xiong_eps(0), 'ghz1010': ghz(3, (10, 10, 1)),
         'w2': (word('100')+word('010')+word('001')+0.3*word('222')),
         'prod': word('000'),
         'dicke12': (word('011')+word('101')+word('110')+word('122')+word('212')+word('221')),
         'aharonov': None}[name]
    if name == 'aharonov':
        from itertools import permutations
        a = np.zeros(27, complex)
        for p in permutations(range(3)):
            sg = np.linalg.det(np.eye(3)[list(p)]); a += sg*word(''.join(map(str, p)))
    a = np.real(a); a = a/np.linalg.norm(a)
    t0 = time.time()
    sf = SymFO(S, a)
    print(name, sf.info(), flush=True)
    print(name, 'raw', np.round(sf.margins(sf.B0), 5), flush=True)
    t, Y = sf.solve(verbose=True, betas=(100, 300, 1000, 3000), maxiter=300)
    print(name, 'FINAL t3>=%.6f margins %s nfev %d  %.0fs' % (t, np.round(sf.margins(Y), 6), sf.nfev, time.time()-t0), flush=True)
    np.save('Ysym_%s.npy' % name, np.array(Y, dtype=object), allow_pickle=True)
