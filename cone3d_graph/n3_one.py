import sys; sys.path.insert(0, __file__.rsplit('/',1)[0])
from ads3_label_graph import *
P=[(0.0,0.0),(0.044,0.317),(-0.031,1.737),(0.041,2.14)]
if len(sys.argv)>1: P=eval(sys.argv[1])
n=3
for conv in ['C0','C1']:
    S,res,worst,sh,gam=run(P,n,conv,verbose=True)
    print(conv,'worst',worst)
print('shadows',{g:[(''.join('ABC'[i] for i in W),round(x,3)) for W,x in l] for g,l in sh.items()})
Ps=[(0.0,x) for t,x in P]
S0,res0,w0,_,_=run(Ps,n,'C0')
print('static version worst',w0)
nm=lambda U:''.join('ABC'[i] for i in sorted(U))
print({nm(U):round(S[U],4) for U in S}); print({nm(U):round(S0[U],4) for U in S0})
