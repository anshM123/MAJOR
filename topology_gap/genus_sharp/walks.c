/* Exhaustive enumeration of closed L/R walks in a truncated triangulation with
   corner-cost lower bound <= L.  See hexsurf.py for the geometry. */
#include <math.h>
#include <stdint.h>
#define MAXD 96
typedef struct { double a,b,c,d; } M2;
static inline M2 mm(M2 x, M2 y){ M2 r={x.a*y.a+x.b*y.c, x.a*y.b+x.b*y.d, x.c*y.a+x.d*y.c, x.c*y.b+x.d*y.d}; return r; }

/* nbr[3*t+x] = 3*t2+s2 ; edge[3*t+x] ; beta[3*t+j]; M[4*(3*t+x)+k]
   outputs: len[], cls[] (bitmask, up to 64 edges), start[], nturn[], turns[] (bits)
   returns number of walks found (or -1 if maxout exceeded) */
long enumerate(int nT, const int *nbr, const int *edge, const double *beta, const double *Mflat,
               double L, long maxout, double *olen, uint64_t *ocls, int *ostart, int *onturn,
               uint64_t *oturns, int excl_peripheral, double lenmax, long maxnodes)
{
    long nout = 0; long nodes = 0;
    int nst = 3*nT;
    for (int s0 = 0; s0 < nst; s0++){
        int st[MAXD]; double cost[MAXD]; M2 g[MAXD]; uint64_t cls[MAXD]; uint64_t tb[MAXD]; int nxt[MAXD];
        int d = 0;
        st[0]=s0; cost[0]=0; g[0].a=1; g[0].b=0; g[0].c=0; g[0].d=1; cls[0]=0; tb[0]=0; nxt[0]=0;
        while (d >= 0){
            if (nxt[d] > 1 || d >= MAXD-1){ d--; continue; }
            int bit = nxt[d]++;
            if (++nodes > maxnodes) return -2;
            int t = st[d]/3, s = st[d]%3;
            int x; double c;
            if (bit==0){ x=(s+1)%3; c=beta[3*t+(s+1)%3]; } else { x=(s+2)%3; c=beta[3*t+s]; }
            double nc = cost[d]+c;
            if (nc > L) continue;
            int ns = nbr[3*t+x];
            if (ns < s0) continue;
            const double *mp = Mflat + 4*(3*t+x);
            M2 mx = {mp[0],mp[1],mp[2],mp[3]};
            M2 g2 = mm(g[d], mx);
            uint64_t c2 = cls[d] ^ ((uint64_t)1 << edge[3*t+x]);
            uint64_t tb2 = tb[d] | ((uint64_t)bit << d);
            int len = d+1;
            if (ns == s0){
                int ok = 1;
                if (excl_peripheral){
                    uint64_t mask = (len>=64)? ~(uint64_t)0 : (((uint64_t)1<<len)-1);
                    if ((tb2 & mask)==0 || (tb2 & mask)==mask) ok = 0;
                }
                if (ok){
                    double tr = fabs(g2.a+g2.d)/2;
                    double l = tr>1 ? 2*acosh(tr) : 0;
                    if (l <= lenmax){
                        if (nout >= maxout) return -1;
                        olen[nout]=l; ocls[nout]=c2; ostart[nout]=s0; onturn[nout]=len; oturns[nout]=tb2; nout++;
                    }
                }
            }
            if (len >= 64) continue;
            d++;
            st[d]=ns; cost[d]=nc; g[d]=g2; cls[d]=c2; tb[d]=tb2; nxt[d]=0;
        }
    }
    return nout;
}
