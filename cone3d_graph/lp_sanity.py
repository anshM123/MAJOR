import sys; sys.path.insert(0, __file__.rsplit('/',1)[0])
from ads3_lp import *
rng=np.random.default_rng(1)
for tr in range(4):
    P=random_config(rng,5,[0.3,0.6,0.9,0.97][tr%4]); C=Config(P,5); LA=LPArr(C)
    lam={p:0.5 for p in C.pairs}
    print('virtual lam=1/2 score', C.score(lam))
    o=order_from(LA.initial(),LA)
    print(' LP shadow', LA.solve(o,'shadow')[0], ' LP free', LA.solve(o,'free')[0])
