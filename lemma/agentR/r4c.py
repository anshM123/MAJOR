import numpy as np, r4_mult as R
R.rng=np.random.default_rng(5)
for d in (2,3):
    F=np.eye(d*d)[:, [j*d+i for i in range(d) for j in range(d)]]
    Pa=(np.eye(d*d)-F)/2
    x1,x2=R.srnorm(Pa,d,d,1),R.srnorm(Pa,d,d,2)
    Z=np.kron(Pa,Pa).reshape(d,d,d,d,d,d,d,d).transpose(0,2,1,3,4,6,5,7).reshape(d**4,d**4)
    z1=R.srnorm(Z,d*d,d*d,1,starts=40); z2=R.srnorm(Z,d*d,d*d,2,starts=40)
    print(d,"x1 x2",x1,x2,"||PaPa||_1",z1,"||PaPa||_2",z2,"bound2",max(x1*x2,x2*x1))
