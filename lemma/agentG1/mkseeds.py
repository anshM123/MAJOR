# convert the exact families (examples.py) into SVD frames saved as seeds pts/seed_<name>.pt; print gamma on each
import torch
from examples import EXAMPLES, svdvec
from g1lib import report
for name,f,n in EXAMPLES:
    X,Y=f(); x,y,s=svdvec(X,Y); rho=(s[1]/s[0]).item()
    r=report(x,y,rho,n); nm=name.replace(' ','_').replace('/','').replace('(','').replace(')','').replace(',','')
    torch.save(dict(x=x,y=y,n=n),'pts/seed_%s.pt'%nm)
    print('%-22s n=%d rho=%.4f |g|=%.4f g=%.4f%+.4fi b=(%.3f,%.3f) slice/rho^2=%.1e -> pts/seed_%s.pt'%(name,n,rho,r['absg'],r['gamma'].real,r['gamma'].imag,r['beta1'],r['beta2'],r['slice'],nm))
