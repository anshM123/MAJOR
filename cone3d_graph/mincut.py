"""Small float max-flow / min-cut utility (Dinic) used by the label-graph tests."""
from collections import deque


class Flow:
    def __init__(self, n):
        self.n = n
        self.g = [[] for _ in range(n)]  # edges: [to, cap, rev_index]

    def add(self, u, v, c):
        """undirected edge of capacity c"""
        if c <= 0 or u == v:
            return
        self.g[u].append([v, c, len(self.g[v])])
        self.g[v].append([u, c, len(self.g[u]) - 1])

    def _bfs(self, s, t):
        self.lvl = [-1] * self.n
        self.lvl[s] = 0
        q = deque([s])
        while q:
            u = q.popleft()
            for v, c, _ in self.g[u]:
                if c > 1e-12 and self.lvl[v] < 0:
                    self.lvl[v] = self.lvl[u] + 1
                    q.append(v)
        return self.lvl[t] >= 0

    def _dfs(self, u, t, f):
        if u == t:
            return f
        while self.it[u] < len(self.g[u]):
            e = self.g[u][self.it[u]]
            v, c, r = e
            if c > 1e-12 and self.lvl[v] == self.lvl[u] + 1:
                d = self._dfs(v, t, min(f, c))
                if d > 0:
                    e[1] -= d
                    self.g[v][r][1] += d
                    return d
            self.it[u] += 1
        return 0.0

    def maxflow(self, s, t):
        tot = 0.0
        while self._bfs(s, t):
            self.it = [0] * self.n
            while True:
                f = self._dfs(s, t, float('inf'))
                if f <= 0:
                    break
                tot += f
        return tot

    def source_side(self, s):
        seen = {s}
        q = deque([s])
        while q:
            u = q.popleft()
            for v, c, _ in self.g[u]:
                if c > 1e-12 and v not in seen:
                    seen.add(v)
                    q.append(v)
        return seen


def mincut(nv, edges, S, T):
    """edges: dict (u,v)->cap (undirected). S,T vertex sets. returns value, source side"""
    F = Flow(nv + 2)
    s, t = nv, nv + 1
    BIG = 1e18
    for (u, v), c in edges.items():
        F.add(u, v, c)
    for u in S:
        F.g[s].append([u, BIG, len(F.g[u])]); F.g[u].append([s, 0.0, len(F.g[s]) - 1])
    for u in T:
        F.g[u].append([t, BIG, len(F.g[t])]); F.g[t].append([u, 0.0, len(F.g[u]) - 1])
    val = F.maxflow(s, t)
    return val, F.source_side(s)
