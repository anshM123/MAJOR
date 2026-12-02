# Exact (Gaussian-integer) verification of the polynomial identities, Schwartz-Zippel style:
#  (I0)  sum_j e2(Y_j(psi)) = 3/4 H^2                                   (RS identity)
#  (I1)  sum_j Tr(Y_U^j Y_V^j) = 1/2 H_U H_V - 4 det N,  N = Psi_U^T sy^{x3} Psi_V (2x2, L_U x L_V)
#  (I2)  POL-ID: sum_j [e2(Y_UV^j+Y_VU^j) + 2 e2(Y_U^j,Y_V^j)] = 3 H_UV^2 + 3/2 H_U H_V
#  (I3)  sum_j e2(Y_U^j, Y_UV^j+Y_VU^j) = 3/2 H_U H_UV
# with Y_XY^j = Psi_X^{jT} S Psi_Y^j S (S = sy x sy on the two other sites), H_XY = psi_X^T sy^{x4} psi_Y.
# Each identity is bihomogeneous of total degree 4; a nonzero such polynomial vanishes at a uniformly random
# point of {-10^6..10^6}^64 with probability <= 4/(2*10^6+1); 12 independent points -> error prob < 1e-62.
import sympy as sp, random
random.seed(5)
I=sp.I
sy=sp.Matrix([[0,-I],[I,0]])
def kron(A,B): return sp.kronecker_product(A,B)
S=kron(sy,sy); S3=kron(kron(sy,sy),sy); S4=kron(S,S)
def Psi(v,j):   # v: list of 16 (index a*8+b*4+c*2+l), rows (j,L) cols (others)
    oth=[x for x in range(3) if x!=j]; M=sp.zeros(4,4)
    for a in range(2):
        for b in range(2):
            for c in range(2):
                for l in range(2):
                    idx=[a,b,c]; val=v[a*8+b*4+c*2+l]
                    M[idx[j]*2+l, idx[oth[0]]*2+idx[oth[1]]]=val
    return M
def Ym(x,y,j): return sp.expand(Psi(x,j).T*S*Psi(y,j)*S)
def e2(X,Z): return sp.expand((X.trace()*Z.trace()-(X*Z).trace())/2)
def H(x,y): return sp.expand((sp.Matrix([x]) * S4 * sp.Matrix(y))[0])
def rv(): return [random.randint(-10**6,10**6)+I*random.randint(-10**6,10**6) for _ in range(16)]
res=[]
for t in range(12):
    u=rv(); v=rv()
    YU=[Ym(u,u,j) for j in range(3)]; YV=[Ym(v,v,j) for j in range(3)]; YUV=[Ym(u,v,j) for j in range(3)]; YVU=[Ym(v,u,j) for j in range(3)]
    HU=H(u,u); HV=H(v,v); HUV=H(u,v)
    Um=sp.Matrix(8,2,u); Vm=sp.Matrix(8,2,v); N=Um.T*S3*Vm
    i0=sp.expand(sum(e2(YU[j],YU[j]) for j in range(3))-sp.Rational(3,4)*HU**2)
    i1=sp.expand(sum((YU[j]*YV[j]).trace() for j in range(3))-(HU*HV/2-4*N.det()))
    i2=sp.expand(sum(e2(YUV[j]+YVU[j],YUV[j]+YVU[j])+2*e2(YU[j],YV[j]) for j in range(3))-(3*HUV**2+sp.Rational(3,2)*HU*HV))
    i3=sp.expand(sum(e2(YU[j],YUV[j]+YVU[j]) for j in range(3))-sp.Rational(3,2)*HU*HUV)
    res.append((i0,i1,i2,i3))
print('exact residuals over 12 random Gaussian-integer points (all must be 0):')
print('I0',set(r[0] for r in res),' I1',set(r[1] for r in res),' I2',set(r[2] for r in res),' I3',set(r[3] for r in res))
