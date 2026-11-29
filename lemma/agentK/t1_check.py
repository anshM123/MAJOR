import numpy as np, klib
rng=np.random.default_rng(0)
# gradient check and compare with J's complex formula q(a^b)+g q(Im(ab^+-ba^+)) (L_g formula there = my L/?)
n=2; m=9; g=3.0
f=klib.make_obj(n,g)
p=rng.standard_normal(4*m); v,gr=f(p); e=1e-6; dp=rng.standard_normal(4*m)
print('grad check', (f(p+e*dp)[0]-f(p-e*dp)[0])/(2*e), gr@dp)
w=p.reshape(4,m)
L,G=klib.Lval(list(w),n,g)
xi=(w[0]+1j*w[1])/np.sqrt(2); eta=(w[2]+1j*w[3])/np.sqrt(2); a=xi.conj(); b=eta.conj()
ab=np.outer(a,b)-np.outer(b,a); M=np.outer(a,b.conj())-np.outer(b,a.conj())
LJ=klib.q(ab,n)+g*klib.q(M.imag,n)
print('my L', L, ' J form', LJ, ' ratio', L/LJ)
for gg in [3.9,4.1]:
    print(gg, klib.minimize_L(2,gg,rng,starts=6)[0])
