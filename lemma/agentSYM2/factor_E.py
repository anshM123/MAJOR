import sys, re, ast, sympy as S
s=S.symbols('s')
for line in open(sys.argv[1]):
    lam=line.split(' Cas')[0]; cas=re.search(r'Cas_nu= (\S+)',line).group(1)
    t=ast.literal_eval(line.split('t= ')[1])
    E=sum(S.Rational(x)*(-s)**j for j,x in enumerate(t))
    print(lam,cas,S.factor(E), '  E(2/5)=',E.subs(s,S.Rational(2,5)))
