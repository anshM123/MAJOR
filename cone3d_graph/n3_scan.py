import sys; sys.path.insert(0, __file__.rsplit('/',1)[0])
from ads3_label_graph import *
rng=np.random.default_rng(5)
n=3
for tr in range(12):
    slope=[0.2,0.5,0.8,0.95][tr%4]
    P=random_config(rng,n,slope)
    out=[]
    for conv in ['C0','C1']:
        S,res,worst,sh,gam=run(P,n,conv)
        out.append(round(worst,4))
    print(tr,slope,out, [ (round(t,3),round(x,3)) for t,x in P])
