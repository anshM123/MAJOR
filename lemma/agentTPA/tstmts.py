"""candidate statements for agentTPA; each f(q, t, vecs) returns gap (> 0 = violated). q = tpalib.q_all(...)."""
import torch
import o1lib as L


def P1(q, t, vs):
    return q['P1']


def Pk(q, t, vs):
    return q['Pk']


def O1(q, t, vs):
    return q['O1']


ALL = dict(P1=P1, Pk=Pk, O1=O1)


def get(name):
    return ALL[name]


def _ext(q, t):
    if 'sec00' not in q:
        m = len(bin(len(q['pc']) - 1)) - 2
        L.extras(q, m, t)
    return q


def P1S(q, t, vs):
    """sector-split energy: |Z| <= B' + sum_{S!=0} t^|S| sqrt(<A0|L_S|A0><A1|L_S|A1>)  (stronger than P1)"""
    q = _ext(q, t)
    pc = q['pc']
    tw = torch.tensor([t ** k if k > 0 else 0.0 for k in pc])
    return q['absZ'] - q['Bp'] - (tw * L.sqrtp(q['sec00'], q['sec11'])).sum()


ALL.update(P1S=P1S)
