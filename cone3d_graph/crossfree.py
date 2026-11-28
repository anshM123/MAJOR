"""For each of the 372 five-party facets: is the positive family / negative family cross-free on ABCDEO?
(U,V cross iff all four of U&V, U-V, V-U, complement(U|V) are nonempty.)"""
import json, itertools
d=json.load(open('/home/user/MAJOR/strips/data/facets_n5_all372.json'))
order=d['subset_order']; F=d['facets']; orbs=d['facet_orbits']
full=set('ABCDEO')
def cross(U,V):
    U,V=set(U),set(V)
    return bool(U&V) and bool(U-V) and bool(V-U) and bool(full-(U|V))
for oi,orb in enumerate(orbs):
    pos_cf=neg_cf=0
    for fi in orb:
        f=F[fi]
        P=[order[k] for k in range(31) if f[k]>0]
        N=[order[k] for k in range(31) if f[k]<0]
        pcf=all(not cross(a,b) for a,b in itertools.combinations(P,2))
        ncf=all(not cross(a,b) for a,b in itertools.combinations(N,2))
        pos_cf+=pcf; neg_cf+=ncf
    print(f'orbit {oi} size {len(orb)}: positive family cross-free in {pos_cf}, negative cross-free in {neg_cf}')
