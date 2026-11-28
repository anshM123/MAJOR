"""Facet values of the actual HRT vectors at configurations where the naive label graph fails
(AdS3 geodesics and AdS4 strips, 5 parties, all 372 facets). Shows the failures are graph artefacts."""
import sys, json, itertools
import numpy as np
sys.path.insert(0, __file__.rsplit('/',1)[0])
from ads3_label_graph import random_config, run, unions
from strips_lp import StripConfig
d=json.load(open('/home/user/MAJOR/strips/data/facets_n5_all372.json'))
order=d['subset_order']; F=np.array(d['facets'])
def vec(S):
    m={''.join('ABCDE'[i] for i in sorted(U)):v for U,v in S.items()}
    return np.array([m[k] for k in order])
rng=np.random.default_rng(11)
for tr in range(4):
    P=random_config(rng,5,[0.3,0.6,0.9,0.97][tr])
    S,res,worst,sh,gam=run(P,5,'C0')
    v=vec(S); print('AdS3 trial',tr,'naive C0 worst',round(worst,4),' min facet value of HRT vector',round((F@v).min(),5))
for tr in range(3):
    P=random_config(rng,5,[0.3,0.6,0.9][tr])
    C=StripConfig(P,5)
    v=vec(C.S); print('strips trial',tr,'naive C0 worst',round(C.naive('C0'),4),' min facet value of HRT vector',round((F@v).min(),5))

print('--- CWM check of saturated facets (Q(chi_C)=0 for every HRT component C) ---')
def cwm(S,gam):
    v=vec(S); vals=F@v
    comps=sorted(set().union(*gam.values()))
    names={''.join('ABCDE'[i] for i in sorted(U)):U for U in gam}
    chi=np.array([[1.0 if c in gam[names[k]] else 0.0 for k in order] for c in comps])
    sat=np.where(np.abs(vals)<1e-7)[0]
    nonsat=vals[np.abs(vals)>=1e-7]
    viol=np.abs(F[sat]@chi.T).max() if len(sat) else 0
    return len(sat), viol, nonsat.min()
rng=np.random.default_rng(11)
for tr in range(4):
    P=random_config(rng,5,[0.3,0.6,0.9,0.97][tr])
    S,res,worst,sh,gam=run(P,5,'C0')
    print('AdS3 trial',tr,'saturated facets %d, max |Q(chi_C)| over them %.1e, min nonzero facet value %.4f'%cwm(S,gam))
for tr in range(3):
    P=random_config(rng,5,[0.3,0.6,0.9][tr]); C=StripConfig(P,5)
    print('strips trial',tr,'saturated facets %d, max |Q(chi_C)| over them %.1e, min nonzero facet value %.4f'%cwm(C.S,C.gam))
