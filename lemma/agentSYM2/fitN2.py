import pickle, sympy as S
from math import factorial
def dimS(lam):
    lam=[x for x in lam if x>0]; n=sum(lam); h=1
    for i,r in enumerate(lam):
        for j in range(r):
            arm=r-j-1; leg=sum(1 for k in range(i+1,len(lam)) if lam[k]>j); h*=arm+leg+1
    return factorial(n)//h
rows=[]
for n in [2,3,4,5,6,7]:
    res=pickle.load(open(f'transfer_n{n}.pkl','rb'))
    for (lam,nu),out in sorted(res.items()):
        beta=(-nu[2],-nu[1])
        for lp,val in out.items():
            i=[k for k in range(3) if lam[k]!=lp[k]][0]; c=lam[i]-1-i
            F=S.Rational(val.numerator,val.denominator)/(n*S.Rational(dimS(lp),dimS(lam)))
            rows.append((n,lam,beta,i+1,c,F*n))
            print(n,lam,beta,'row',i+1,'c=',c,'F*n=',F*n, S.factor(F*n))
pickle.dump(rows,open('Frows.pkl','wb'))
