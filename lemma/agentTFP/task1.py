from tklib import *
from fractions import Fraction as Fr
print("F(k,l)=int (1-3x)^k (1-2x)^l, exact")
for k in range(0,8):
    row=[F(k,l) for l in range(0,7)]
    print(k, [str(r) for r in row])
print("argmin over l (l<80) and c_k")
for k in range(1,12):
    vals=[F(k,l) for l in range(80)]
    l=min(range(80),key=lambda l:vals[l]); 
    print(k,"argmin l=",l,"c_k=",ck(k),float(ck(k)), " (2^{k+1}-1)/(3(k+1))=",Fr(2**(k+1)-1,3*(k+1)), " F(k,0)=",F(k,0), "F(k,1)=",F(k,1))
