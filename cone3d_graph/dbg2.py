import sys; sys.path.insert(0,'.')
from ads3_label_graph import *
rng=np.random.default_rng(0)
n=5
P=random_config(rng,n,0.0)
P=random_config(rng,n,0.3)
for conv in ['C0','C1']:
    print(conv)
    run(P,n,conv,verbose=True)
