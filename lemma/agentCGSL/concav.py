import numpy as np
exec(open('lemma_check.py').read().split("for k in range")[0])
viol_sub=0; viol_sup=0; N=400
for k in range(N):
    A=rng.standard_normal((4,4))+1j*rng.standard_normal((4,4)); B=rng.standard_normal((4,4))+1j*rng.standard_normal((4,4))
    if k%3==0: A=A[:,:1]@A[:1,:]
    P=A@A.conj().T; Q=B@B.conj().T
    s=g(P+Q); a=g(P)+g(Q)
    if s>a+1e-9: viol_sub+=1      # g(P+Q) > g(P)+g(Q)  -> superadditive instance
    if s<a-1e-9: viol_sup+=1
print('instances with g(P+Q) > g(P)+g(Q):',viol_sub,'/',N,'  with g(P+Q) < g(P)+g(Q):',viol_sup)
