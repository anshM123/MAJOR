"""agentRS library. psi = (u0|0>_L + u1|1>_L)/sqrt2 on A,B,C,L (order A,B,C,L), {u0,u1} orthonormal => rho_L = I/2.
R_j[mu,nu] = <sigma_mu^(j) sigma_nu^(L)>; a_j = R[1:,0], T_j = R[1:,1:].
Basis q in S^2 on L: conditional site-j Bloch vectors alpha_pm = a +- T q (= Bloch vectors of u_pm),
C_pm = sqrt(1-|alpha_pm|^2) (j|rest concurrence of u_pm).
RS: sum_j [ |T_j|_F^2 + 1/4 (C_+ - C_-)^2 ] <= 3  (q_j chosen independently per site).
"""
import numpy as np, torch
torch.set_default_dtype(torch.float64)
I2 = np.eye(2, dtype=complex); X = np.array([[0,1],[1,0]],dtype=complex); Y = np.array([[0,-1j],[1j,0]]); Z = np.diag([1.,-1.]).astype(complex)
PA = [I2, X, Y, Z]

def rho_jL(psi, j):
    T = psi.reshape(2,2,2,2); T = np.moveaxis(T,[j,3],[0,1]).reshape(4,4); return T @ T.conj().T

def Rmat(psi, j):
    r = rho_jL(psi, j)
    return np.array([[np.real(np.trace(r @ np.kron(PA[m],PA[n]))) for n in range(4)] for m in range(4)])

def psi_of(u0,u1):
    return (np.kron(u0,[1,0]) + np.kron(u1,[0,1]))/np.sqrt(2)

def rs_terms(psi, qs):
    out=[]
    for j in range(3):
        R = Rmat(psi,j); a=R[1:,0]; T=R[1:,1:]; q=qs[j]/np.linalg.norm(qs[j])
        ap=a+T@q; am=a-T@q
        Cp=np.sqrt(max(0,1-ap@ap)); Cm=np.sqrt(max(0,1-am@am))
        out.append((np.sum(T**2), 0.25*(Cp-Cm)**2))
    return out

# ---- torch
tPA = [torch.tensor(p) for p in PA]
def t_psi(p):
    """p: 32 reals -> orthonormal frame (8x2 complex) -> psi (16)"""
    M = torch.complex(p[:16].reshape(8,2), p[16:32].reshape(8,2))
    Q, Rr = torch.linalg.qr(M)
    return torch.stack([Q[:,0],Q[:,1]],1).reshape(8,2).reshape(-1)/np.sqrt(2)  # psi[(abc),l] = u_l(abc)/sqrt2

def t_R(psi, j):
    T = psi.reshape(2,2,2,2); T = torch.movedim(T,(j,3),(0,1)).reshape(4,4); r = T @ T.conj().T
    return torch.stack([torch.stack([torch.real(torch.trace(r @ torch.kron(tPA[m],tPA[n]))) for n in range(4)]) for m in range(4)])

def t_sqrt(x, eps=1e-14):
    return torch.sqrt(torch.clamp(x, min=eps))

def t_rs(p, w=1.0):
    psi = t_psi(p); tot = 0; parts=[]
    for j in range(3):
        R = t_R(psi,j); a=R[1:,0]; T=R[1:,1:]
        q = p[32+3*j:35+3*j]; q = q/torch.linalg.norm(q)
        ap=a+T@q; am=a-T@q
        Cp=t_sqrt(1-ap@ap); Cm=t_sqrt(1-am@am)
        tau=(T**2).sum(); corr=0.25*(Cp-Cm)**2
        tot = tot + tau + w*corr; parts.append((tau.item(),corr.item()))
    return tot, parts
