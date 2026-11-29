"""Combinatorial triangulations (ideal, multi-edges allowed) as gluing data;
flips and isomorphism classes.  Used to list all 4-vertex triangulations of a
closed genus-g surface and to test regular right-angled-hexagon surfaces."""
import itertools
from collections import deque


def vertices_of(nbr):
    nT = len(nbr)
    lab = {}
    k = 0
    for t in range(nT):
        for j in range(3):
            if (t, j) in lab:
                continue
            c = (t, j)
            while c not in lab:
                lab[c] = k
                tt, jj = c
                c = tuple(nbr[tt][(jj - 1) % 3])
            k += 1
    return lab, k


def to_tri(nbr):
    """build the dict used by hexsurf.Surface from gluing data."""
    nT = len(nbr)
    lab, nV = vertices_of(nbr)
    tri_vert = [tuple(lab[(t, j)] for j in range(3)) for t in range(nT)]
    edge_ids = {}
    tri_edge = [[None] * 3 for _ in range(nT)]
    for t in range(nT):
        for j in range(3):
            key = frozenset([(t, j), tuple(nbr[t][j])])
            if key not in edge_ids:
                edge_ids[key] = len(edge_ids)
            tri_edge[t][j] = edge_ids[key]
    return dict(N=None, tri_vert=tri_vert, tri_edge=tri_edge, nbr=[[tuple(x) for x in row] for row in nbr],
                nE=len(edge_ids), nT=nT)


def flip(nbr, t, j):
    """flip the edge on side j of triangle t; returns new gluing or None if not flippable."""
    t2, j2 = nbr[t][j]
    if t2 == t:
        return None
    nT = len(nbr)
    # new triangles occupy indices t (Ta) and t2 (Tb)
    # Ta = (p_j, q, p_{j+2}); Tb = (q, p_{j+1}, p_{j+2})
    old = {}
    old[(t, (j + 1) % 3)] = (t2, 1)
    old[(t, (j + 2) % 3)] = (t, 2)
    old[(t2, (j2 + 1) % 3)] = (t, 0)
    old[(t2, (j2 + 2) % 3)] = (t2, 0)
    new = [list(row) for row in nbr]
    new[t] = [None] * 3
    new[t2] = [None] * 3
    new[t][1] = (t2, 2)
    new[t2][2] = (t, 1)
    for (ot, os_), (nt, ns) in old.items():
        partner = tuple(nbr[ot][os_])
        partner = old.get(partner, partner)
        new[nt][ns] = partner
        if partner[0] not in (t, t2):
            new[partner[0]][partner[1]] = (nt, ns)
    return new


def canonical(nbr):
    nT = len(nbr)
    best = None
    for t0 in range(nT):
        for r in range(3):
            # relabel: BFS from (t0, rotation r)
            order = {t0: 0}
            rot = {t0: r}
            q = deque([t0])
            code = []
            while q:
                t = q.popleft()
                for k in range(3):
                    j = (k + rot[t]) % 3
                    t2, j2 = nbr[t][j]
                    if t2 not in order:
                        order[t2] = len(order)
                        rot[t2] = j2  # side j2 becomes local side 0
                        q.append(t2)
                    code.append((order[t2], (j2 - rot[t2]) % 3))
            code = tuple(code)
            if best is None or code < best:
                best = code
    return best


def all_types(nbr0, nV_target=None, limit=100000):
    seen = {canonical(nbr0): nbr0}
    q = deque([nbr0])
    while q and len(seen) < limit:
        nb = q.popleft()
        for t in range(len(nb)):
            for j in range(3):
                nn = flip(nb, t, j)
                if nn is None:
                    continue
                c = canonical(nn)
                if c not in seen:
                    seen[c] = nn
                    q.append(nn)
    return list(seen.values())


def degrees(nbr):
    lab, nV = vertices_of(nbr)
    d = [0] * nV
    for v in lab.values():
        d[v] += 1
    return sorted(d)
