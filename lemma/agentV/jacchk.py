import numpy as np,sys
sys.argv=['x','2','0','0','0.1']
exec(open('t4_fat.py').read().split('for run in range')[0])
x=rng.standard_normal(8*N); J=nu3jac(x); h=1e-6
Jn=np.array([(nu3s(x+h*e)-nu3s(x-h*e))/(2*h) for e in np.eye(8*N)]).T
print(np.abs(J-Jn).max(), np.abs(J).max())
