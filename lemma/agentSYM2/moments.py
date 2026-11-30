import sys, re, ast, sympy as S
from math import comb
for line in open(sys.argv[1]):
    lam=line.split(' Cas')[0]; cas=re.search(r'Cas_nu= (\S+)',line).group(1)
    t=[S.Rational(x) for x in ast.literal_eval(line.split('t= ')[1])]
    m=max(j for j,x in enumerate(t) if x!=0)
    mu=[t[m-i]/comb(m,m-i) for i in range(m+1)]
    ratios=[mu[i+1]/mu[i] for i in range(m)]
    print(lam,cas,'m=',m,'mu=',mu,'ratios=',ratios)
