"""Candidate statements (gap functions; must be <= 0)."""
import torch, numpy as np

def _sq(a, b):
    return torch.sqrt(torch.clamp(a, min=0) * torch.clamp(b, min=0) + 1e-300)

def S1(Q, t):
    return Q['gap']

def S1e(Q, t):
    """B_nu truncated to the E = empty term."""
    return torch.abs(Q['o']) - _sq(Q['s'][0], Q['nu'][0]) - Q['kap'] * _sq(Q['e0'], Q['e1'])

REG = dict(S1=S1, S1e=S1e)

def get(name):
    return REG[name]

def _r(Q):
    return torch.sqrt(torch.clamp(Q['q0'], min=0) * torch.clamp(Q['q1'], min=0) + 1e-300)

def K(Q, t):
    """(K): |o| - sqrt(s0 nu0) <= 1 - sqrt(1 - mu_r),  mu_r = sum |T| sqrt(q0_T q1_T)."""
    pc = torch.tensor(Q['pc'], dtype=torch.float64)
    mur = (pc * _r(Q)).sum()
    return torch.abs(Q['o']) - _sq(Q['s'][0], Q['nu'][0]) - 1 + torch.sqrt(torch.clamp(1 - mur, min=1e-300))

def Kg(Q, t):
    """(K) with mu_r replaced by sqrt(mu0 mu1) (weaker)."""
    pc = torch.tensor(Q['pc'], dtype=torch.float64)
    mu0 = (pc * Q['q0']).sum(); mu1 = (pc * Q['q1']).sum()
    return torch.abs(Q['o']) - _sq(Q['s'][0], Q['nu'][0]) - 1 + torch.sqrt(torch.clamp(1 - _sq(mu0, mu1), min=1e-300))

REG.update(K=K, Kg=Kg)

def K2(Q, t):
    """(K2): s0 nu0 >= |o|^2 (1 - mu_r)  (implies K)."""
    pc = torch.tensor(Q['pc'], dtype=torch.float64)
    mur = (pc * _r(Q)).sum()
    return torch.abs(Q['o']) ** 2 * (1 - mur) - Q['s'][0] * Q['nu'][0].real

def K2g(Q, t):
    """(K2g): s0 nu0 >= |o|^2 (1 - sqrt(mu0 mu1))."""
    pc = torch.tensor(Q['pc'], dtype=torch.float64)
    mu0 = (pc * Q['q0']).sum(); mu1 = (pc * Q['q1']).sum()
    return torch.abs(Q['o']) ** 2 * (1 - _sq(mu0, mu1)) - Q['s'][0] * Q['nu'][0].real

REG.update(K2=K2, K2g=K2g)

def _muc(Q):
    pc = torch.tensor(Q['pc'], dtype=torch.float64).to(torch.complex128)
    return (pc * Q['c']).sum()

def K2c(Q, t):
    pc = torch.tensor(Q['pc'], dtype=torch.float64)
    m = (pc * torch.abs(Q['c'])).sum()
    return torch.abs(Q['o']) ** 2 * (1 - m) - Q['s'][0] * Q['nu'][0].real

def Ka(Q, t):
    o = Q['o']
    return (torch.abs(o) ** 2 - (o.conj() * _muc(Q)).real) - Q['s'][0] * Q['nu'][0].real

def Kb(Q, t):
    return torch.abs(Q['o']) ** 2 * (1 - torch.abs(_muc(Q))) - Q['s'][0] * Q['nu'][0].real

REG.update(K2c=K2c, Ka=Ka, Kb=Kb)

def _hT(Q, t):
    lam = 1 + 2 * t; kap = (1 - t) / t
    return torch.tensor([kap * (lam ** k - 1) for k in Q['pc']], dtype=torch.float64)

def S1R(Q, t):
    """Re(conj(o) sum_T (1-h_T) c_T)/|o| <= B_nu   (linearized S1; implies S1)."""
    o = Q['o']; h = _hT(Q, t).to(torch.complex128)
    return (o.conj() * ((1 - h) * Q['c']).sum()).real / (torch.abs(o) + 1e-300) - Q['Bnu']

def S1Re(Q, t):
    o = Q['o']; h = _hT(Q, t).to(torch.complex128)
    return (o.conj() * ((1 - h) * Q['c']).sum()).real / (torch.abs(o) + 1e-300) - _sq(Q['s'][0], Q['nu'][0])

REG.update(S1R=S1R, S1Re=S1Re)

def _G(Q, gam):
    pc = torch.tensor(Q['pc'])
    w = torch.where(pc == 0, 1.0, torch.where(pc == 1, gam, 0.0)).to(torch.complex128)
    return torch.abs((w * Q['c']).sum()) - _sq(Q['s'][0], Q['nu'][0].real)

def G(Q, t):
    """(G): |c_empty + (2t-1) sum_{|T|=1} c_T| <= sqrt(s_0 nu_0)."""
    return _G(Q, 2 * t - 1)

def Gmax(Q, t):
    return _G(Q, 2 ** 0.5 - 1)

REG.update(G=G, Gmax=Gmax)

def H(Q, t):
    """(H): |o| - sum_{T} h_T |c_T| <= sqrt(s_0 nu_0)   (implies S1e, hence S1)."""
    h = _hT(Q, t)
    return torch.abs(Q['o']) - (h * torch.abs(Q['c'])).sum() - _sq(Q['s'][0], Q['nu'][0].real)

def Hr(Q, t):
    """(Hr): |o| - sum_T h_T r_T <= sqrt(s_0 nu_0), r_T = sqrt(q0_T q1_T)."""
    h = _hT(Q, t)
    return torch.abs(Q['o']) - (h * _r(Q)).sum() - _sq(Q['s'][0], Q['nu'][0].real)

REG.update(H=H, Hr=Hr)

def S1p(Q, t):
    """(S1+), PROVED (Theorem 2):  |o| <= sqrt(s_0 nu_0) + (kappa/2)(sqrt(e0 e1) + Re(conj(o) w)/|o|),
    w = <phi chi0|A|phi chi1> = sum_T (lam^|T|-1) c_T."""
    lam = 1 + 2 * t; kap = (1 - t) / t
    hw = torch.tensor([lam ** k - 1 for k in Q['pc']], dtype=torch.float64).to(torch.complex128)
    w = (hw * Q['c']).sum(); o = Q['o']
    rew = (o.conj() * w).real / (torch.abs(o) + 1e-300)
    return torch.abs(o) - _sq(Q['s'][0], Q['nu'][0].real) - kap / 2 * (_sq(Q['e0'], Q['e1']) + rew)

REG.update(S1p=S1p)
