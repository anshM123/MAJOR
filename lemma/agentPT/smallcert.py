import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentPT")
import numpy as np
from exactlib import exact_pt
n=4; D=16; p=np.load(sys.argv[1]); z=p[:4*D]+1j*p[4*D:]
hw=np.array([bin(i).count('1') for i in range(D)])
X=z[:2*D].reshape(D,2)*np.stack([hw==2,hw==1],1); Y=z[2*D:].reshape(D,2)*np.stack([hw==3,hw==2],1)
X=X.real; Y=Y.real
def toint(v): return (np.round(v).astype(np.int64).astype(object), np.zeros(len(v),dtype=np.int64).astype(object))
for M in [3,4,5,6,7,8,10,12,15,20,25,30,40,50,100]:
    al=[M/np.abs(X[:,c]).max() for c in range(2)]
    xs=[toint(al[c]*X[:,c]) for c in range(2)]
    # y_c ~ kappa/al_c * y_c, kappa chosen so max |y| ~ M
    kap=min(M/np.abs(Y[:,c]).max()*al[c] for c in range(2))
    ys=[toint(kap/al[c]*Y[:,c]) for c in range(2)]
    r=exact_pt(xs[0],xs[1],ys[0],ys[1],n,2,verbose=False)
    print(M,'ok' if r['ok'] else '--','slack=%.4f q=%.4f'%(r['slack'],r['q']),flush=True)
    if r['ok']:
        print(' x0',list(xs[0][0])); print(' x1',list(xs[1][0])); print(' y0',list(ys[0][0])); print(' y1',list(ys[1][0])); break
