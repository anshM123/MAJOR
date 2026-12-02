"""candidate statements; each returns gap (> 0 means violated). q = o1lib.extras(o1lib.quantities(...))."""
import o1lib as L

def _sq(a, b):
    return L.sqrtp(a, b)

def O1(q, t):
    return q['gap']

def Osplit(q, t):
    return t * q['oo'].abs() + t * q['Ahx'].abs() - t * q['B'] - _sq(q['e00'], q['e11'])

def S4(q, t):       # complementary-pair version of agentOVR's (S)
    k = (1 - t) / t
    return q['oo'].abs() - q['B'] - k * _sq(q['e00'], q['e11'])

def S4p(q, t):      # |<p|q>| <= Beven - (2t-1) Bodd + kappa sqrt(e00 e11)   (with AH_m this gives O1)
    k = (1 - t) / t
    return q['oo'].abs() - q['Beven'] + (2 * t - 1) * q['Bodd'] - k * _sq(q['e00'], q['e11'])

def AQ(q, t):       # cross energy: |<p|Ahat|q>| <= sqrt(e00 e11) + 2t Bodd   (equivalent to general AH_m)
    return q['Ahx'].abs() - _sq(q['e00'], q['e11']) - 2 * t * q['Bodd']

def CG(q, t):       # CGSL_tw on O1 frames (sector-wise)
    import torch
    pc = q['pc']; m = len(bin(len(pc) - 1)) - 2
    tw = torch.tensor([t ** k for k in pc])
    tw1 = torch.tensor([t ** (k - 1) if k > 0 else 0.0 for k in pc])
    lhs = (tw * q['secZ'].abs()).sum()
    rhs = q['B'] + (tw1 * _sq(q['sec00'], q['sec11'])).sum()
    return lhs - rhs

def O1p(q, t):
    return t * q['Z'].abs() - t * q['B'] - _sq(q['e01'], q['e10'])

ALL = dict(O1=O1, Osplit=Osplit, S4=S4, S4p=S4p, AQ=AQ, CG=CG, O1p=O1p)

def get(name):
    return ALL[name]

def _B0(q):
    return L.sqrtp(q['piU'][0], q['piV'][0])

def S4e(q, t):      # |<p|q>| <= sqrt(piU_0 piV_0) + kappa sqrt(e00 e11)   (empty-pattern budget only)
    k = (1 - t) / t
    return q['oo'].abs() - _B0(q) - k * _sq(q['e00'], q['e11'])

def S4w(q, t):      # PROVED (crude): |<p|q>| <= sqrt(piU_0 piV_0) + sqrt(e00 e11)/(2t)
    return q['oo'].abs() - _B0(q) - _sq(q['e00'], q['e11']) / (2 * t)

def AQ1(q, t):      # |<p|Ahat|q>| <= (B - sqrt(piU_0 piV_0)) + sqrt(e00 e11)
    return q['Ahx'].abs() - (q['B'] - _B0(q)) - _sq(q['e00'], q['e11'])

def AQh(q, t):      # |<p|Ahat|q>| <= (B - sqrt(piU_0 piV_0)) + sqrt(e00 e11)/(2t)
    return q['Ahx'].abs() - (q['B'] - _B0(q)) - _sq(q['e00'], q['e11']) / (2 * t)

ALL.update(S4e=S4e, S4w=S4w, AQ1=AQ1, AQh=AQh)

def _Bp(q, t):
    import torch
    pc = q['pc']
    w = torch.tensor([(2 * t - 1) ** k for k in pc])
    return (w * L.sqrtp(q['piU'], q['piV'])).sum()

def Pk(q, t):       # |Z| <= sum_E (2t-1)^|E| sqrt(piU piV) + sqrt(e00 e11)/t     (stronger than O1)
    return q['absZ'] - _Bp(q, t) - _sq(q['e00'], q['e11']) / t

def P1(q, t):       # |Z| <= sum_E (2t-1)^|E| sqrt(piU piV) + sqrt(e00 e11)       (product-proof intermediate)
    return q['absZ'] - _Bp(q, t) - _sq(q['e00'], q['e11'])

ALL.update(Pk=Pk, P1=P1)
