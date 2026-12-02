# Full symbolic proof of (I1): sum_j Tr(Y_U^j Y_V^j) = 1/2 H_U H_V - 4 det N  (polynomial identity in 32 variables)
import sympy as sp, time
exec(open('chk_inv.py').read().split('def rv()')[0].split('random.seed(5)')[1])
u=sp.symbols('u0:16'); v=sp.symbols('v0:16')
t0=time.time()
lhs=sp.expand(sum((Ym(u,u,j)*Ym(v,v,j)).trace() for j in range(3)))
Um=sp.Matrix(8,2,list(u)); Vm=sp.Matrix(8,2,list(v)); N=Um.T*S3*Vm
rhs=sp.expand(H(u,u)*H(v,v)/2-4*N.det())
d=sp.expand(lhs-rhs)
print('I1 symbolic: difference expands to', d, ' (lhs has %d terms) time %.1fs'%(len(sp.Add.make_args(lhs)),time.time()-t0))
YU=[Ym(u,u,j) for j in range(3)]; YV=[Ym(v,v,j) for j in range(3)]; YUV=[Ym(u,v,j) for j in range(3)]; YVU=[Ym(v,u,j) for j in range(3)]
d2=sp.expand(sum(e2(YUV[j]+YVU[j],YUV[j]+YVU[j])+2*e2(YU[j],YV[j]) for j in range(3))-(3*H(u,v)**2+sp.Rational(3,2)*H(u,u)*H(v,v)))
d3=sp.expand(sum(e2(YU[j],YUV[j]+YVU[j]) for j in range(3))-sp.Rational(3,2)*H(u,u)*H(u,v))
d4=sp.expand(sum(e2(YU[j],YV[j]) for j in range(3))-(sp.Rational(5,4)*H(u,u)*H(v,v)+2*N.det()))
print('I2 (POL-ID) difference:',d2,'  I3 difference:',d3,'  I4 [sum_j e2(Y_U,Y_V) = 5/4 H_U H_V + 2 det N] difference:',d4)
