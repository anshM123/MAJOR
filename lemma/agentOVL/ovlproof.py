"""Step-by-step evaluation of the overlap-site chain (Theorem OVL, gamma^2 <= 1-t).
Basis: u-side {a,e,r}, v-side {b,q,r};  a=|0>, e=|1>, b=g a+s e, q=s a-g e, r=|2>.
Returns dict of all intermediate quantities; 'steps' = list of (name, lhs, rhs) inequalities lhs<=rhs."""
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentOVL")
from ovl import *

def chain(al, be, u1, v1, g, nA, tt=t):
    s = np.sqrt(max(1-g*g, 0.0)); DA = 3**nA
    F = frame(al, be, u1, v1, g, nA)
    U = F['U']; V = F['V']
    ua, ue, ur = U[0], U[1], U[2]
    va, ve, vr = V[0], V[1], V[2]
    vb = g*va + s*ve; vq = s*va - g*ve; uq = s*ua - g*ue
    eps = F['eps']
    st = []
    # T1: triangle at c
    z0 = zA(al, ua, be, vb, nA); zq = zA(al, uq, be, ve, nA); zr = zA(al, ur, be, vr, nA)
    T1 = sabs(z0[1:]).sum() + t*sabs(zq).sum() + t*g*sabs(zr).sum()
    st.append(('T1 triangle', F['lhs'], T1))
    # AMAH_{n-1} on {(ua,vb),(sqrt(tg)ur, sqrt(tg)vr)}
    lamr = t*g
    Lam = sabs(z0[1:]).sum() + lamr*sabs(zr[1:]).sum()
    Dl = wed2(al, ua) + lamr*wed2(al, ur); Dr = wed2(be, vb) + lamr*wed2(be, vr)
    E0r = eA(ua, vb, nA) + lamr*(eA(ua, vr, nA) + eA(ur, vb, nA)) + lamr**2*eA(ur, vr, nA)
    Ram = t*torch.sqrt(Dl*Dr+1e-30) + torch.sqrt(torch.clamp(eps*E0r, min=0)+1e-30)
    st.append(('AMAH_{n-1} member0+r', Lam, Ram))
    # AH_{n-1} on (al,uq,be,ve), plus empty term
    Et = eA(uq, ve, nA)
    Lq = sabs(zq).sum()
    Rq = t*torch.sqrt(wed2(al, uq)*wed2(be, ve)+1e-30) + torch.sqrt(torch.clamp(eps*Et, min=0)+1e-30) + torch.vdot(al, uq).abs()*torch.vdot(be, ve).abs()
    st.append(('AH_{n-1} c-member (+empty)', Lq, Rq))
    P = torch.sqrt(nrm2(uq)*nrm2(ve)); Q = torch.sqrt(nrm2(ue)*nrm2(vq))
    st.append(('2D CS c-member', Rq, P + torch.sqrt(torch.clamp(eps*Et, min=0)+1e-30)))
    # D-part
    ar = torch.vdot(al, ur).abs(); br = torch.vdot(be, vr).abs()
    Dpart = t*torch.sqrt(Dl*Dr+1e-30) + t*g*ar*br + t*P
    st.append(('D-part', Dpart, t*torch.sqrt(F['DU2']*F['DV2']+1e-30) + t*(P-Q)))
    # energy lemma
    rhsE = E0r + (t/s**2)*(Et + (P-Q)**2)
    st.append(('energy lemma (HEL)', rhsE, F['e1']))
    # final CS
    tot = torch.sqrt(torch.clamp(eps*E0r, min=0)+1e-30) + t*torch.sqrt(torch.clamp(eps*Et, min=0)+1e-30) + t*(P-Q)
    st.append(('CS combine', tot, torch.sqrt(torch.clamp(F['e0']*rhsE, min=0)+1e-30)))
    st.append(('AH_n final', F['lhs'], F['rhs']))
    # pieces of HEL proof
    A = torch.sqrt(eA(ua, vq, nA)+1e-30); B = torch.sqrt(eA(ue, vb, nA)+1e-30); C = torch.sqrt(eA(ue, vq, nA)+1e-30)
    cross = torch.vdot(torch.kron(uq, ve), torch.kron(ue, vq)) if False else None
    return dict(F=F, steps=st, P=P, Q=Q)

def H_cross_check(uq, ue, vq, ve, nA, tt=t):
    """H_{n-1} on crossed frame (u0,u1,v0,v1)=(uq,ue,vq,ve): |<uq ve|E|ue vq>| <= t|uq^ue||vq^ve| + sqrt(e(uq,vq)e(ue,ve))"""
    cr = sectors(Fvals(uq, ve, ue, vq, nA), nA, tt=tt)[1:].sum()
    return cr.abs(), tt*torch.sqrt(wed2(uq, ue)*wed2(vq, ve)+1e-30) + torch.sqrt(eA(uq, vq, nA)*eA(ue, ve, nA)+1e-30)
