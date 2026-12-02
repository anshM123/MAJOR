import itertools, networkx as nx
obs=[(a,j,b) for a in range(3) for j in range(3) for b in range(3)]  # sigma_a on L, sigma_b on site j
def anti(o1,o2):
    a,j,b=o1; a2,j2,b2=o2
    s=(a!=a2) ^ (j==j2 and b!=b2)
    return s
G=nx.Graph(); G.add_nodes_from(range(27))
for i in range(27):
    for k in range(i+1,27):
        if anti(obs[i],obs[k]): G.add_edge(i,k)
cl=[frozenset(c) for c in nx.find_cliques(G) if len(c)==9]
print('max clique size',max(len(c) for c in nx.find_cliques(G)),' #9-cliques',len(cl))
found=None
for c1 in cl:
    rest=[c for c in cl if not (c&c1)]
    for c2 in rest:
        c3=frozenset(range(27))-c1-c2
        if c3 in set(cl): found=(c1,c2,c3); break
    if found: break
print('partition into 3 anticommuting 9-sets:', 'FOUND' if found else 'none')
if found:
    for c in found: print(sorted(obs[i] for i in c))
