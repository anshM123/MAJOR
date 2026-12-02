import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from m2lib import *
def G3(q, t):
    s00 = np.sqrt(max(q['e00']*q['e11'], 0)); s01 = np.sqrt(max(q['e01']*q['e10'], 0))
    return (t*q['sqpi0'] + (1-t)/4*(s00 + q['a'].real + s01 + q['c'].real) + t*abs(q['c']) - t*q['B'] - s00).real
if __name__ == '__main__':
    rng = np.random.default_rng(1)
    for t in [2/3, 1/np.sqrt(2)]:
        cnt = 0; bad = 0; mx = -9
        for it in range(3000):
            mode = it % 3
            if mode == 0: v = [randstate(4, rng) for _ in range(4)]
            elif mode == 1:   # near diagonal
                b = [randstate(4, rng), randstate(4, rng)]; eps = 10**rng.uniform(-3, 0)
                v = [b[0], unit(b[0]+eps*randstate(4, rng)), b[1], unit(b[1]+eps*randstate(4, rng))]
            else:
                a = randstate(2, rng); c = randstate(2, rng)
                v = [kron(a, randstate(2, rng)), randstate(4, rng), kron(c, randstate(2, rng)), randstate(4, rng)]
            q = extra(*v, 2, 2, t)
            g3 = G3(q, t); cnt += 1
            if q['gap'] > 1e-12: bad += 1
            if g3 > 0: mx = max(mx, g3)
            if g3 > 1e-12: pass
        # fraction where route 3 fails
        print(t, 'O1 violations', bad)
    # count failures by region
    t = 2/3; fails = {True: 0, False: 0}; tot = {True: 0, False: 0}
    for it in range(3000):
        v = [randstate(4, rng) for _ in range(4)]
        q = extra(*v, 2, 2, t); R = bool(q['e01']*q['e10'] > q['e00']*q['e11'])
        tot[R] += 1; fails[R] += G3(q, t) > 1e-12
    print('route3 failures by region (R+ = e01e10>e00e11):', fails, tot)
