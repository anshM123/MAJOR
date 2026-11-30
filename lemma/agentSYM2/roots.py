import sys, re, ast, sympy as S, numpy as np
x=S.symbols('x')
for line in open(sys.argv[1]):
    lam=line.split(' Cas')[0]; cas=re.search(r'Cas_nu= (\S+)',line).group(1)
    t=ast.literal_eval(line.split('t= ')[1])
    s=(1-x)/3
    E=S.expand(sum(S.Rational(v)*(-s)**j for j,v in enumerate(t)))
    P=S.Poly(E,x); r=np.roots([float(c) for c in P.all_coeffs()]) if P.degree()>0 else []
    print(lam,cas,'omega=',P.all_coeffs()[::-1],'roots=',np.round(sorted(r,key=lambda z:z.real),4))
