# sanity: user's §1 point and thick perturbation in the TF class
import numpy as np, torch
from tfp import quantities, report
def word(ws):
    v=np.zeros(3**len(ws)); v[int(''.join(map(str,ws)),3)]=1; return v
n=4
e=[word([1 if j==i else 0 for j in range(n)]) for i in range(n)]
h=[word([0 if j==i else 1 for j in range(n)]) for i in range(n)]
T=lambda x: torch.tensor(x,dtype=torch.complex128)
z=(e[0]+e[1])/np.sqrt(2); a=(e[2]+e[3])/np.sqrt(2); b=(h[2]+h[3])/np.sqrt(2); v=-(h[0]+h[1])/np.sqrt(2)
q=quantities(T(z),T(b),T(a),T(v),n); r={k:float(x) for k,x in q.items()}; report(r,'sec1'); print(r)
lam=mu=0.5
g=word([2,2,2,2]); f=(word([2,1,1,1])+word([1,2,1,1])+word([1,1,2,1])+word([1,1,1,2]))/2
q=quantities(T(z+lam*g),T(b+mu*f),T(a),T(v),n); r={k:float(x) for k,x in q.items()}; report(r,'thick'); print(r)
