/* The time step of ring3d.c, eight sites at a time. Same lattice equations, same RK4, same projection and damping; only the arithmetic is arranged differently:
   links and currents are kept for three planes at a time, which fits the cache.
   ring3d.c stays the reference: tests/test_wct_production.py compares the two. Fields are kept component by component during the run. */
#include <math.h>
#include <stdlib.h>
#include <string.h>
typedef double R;
#define W 8
typedef double V __attribute__((vector_size(64), aligned(8), may_alias));
typedef struct { int N0, N1, N2; R h, s, m2; } Par;
#define LD(a) (*(const V *)(a))
#define ST(a, v) (*(V *)(a) = (v))
static inline V vsqrt(V x) { V r; for (int i = 0; i < W; i++) r[i] = sqrt(x[i]); return r; }

static inline void trig(V x, V *s, V *c) {                             /* Taylor, exact to rounding for |x| < 1 */
  int big = 0; for (int i = 0; i < W; i++) big |= !(fabs(x[i]) < 1);
  if (big) { for (int i = 0; i < W; i++) { (*s)[i] = sin(x[i]); (*c)[i] = cos(x[i]); } return; }
  V y = x*x;
  *s = x*(1 - y*(1./6)*(1 - y*(1./20)*(1 - y*(1./42)*(1 - y*(1./72)*(1 - y*(1./110)*(1 - y*(1./156)*(1 - y*(1./210)*(1 - y*(1./272)))))))));
  *c = 1 - y*.5*(1 - y*(1./12)*(1 - y*(1./30)*(1 - y*(1./56)*(1 - y*(1./90)*(1 - y*(1./132)*(1 - y*(1./182)*(1 - y*(1./240)*(1 - y*(1./306)))))))));
}

typedef struct { R *c[3][3], *s[3][3], *fp[3], *fm[3], *mu[3], *v[3]; } Work;                /* [slot = plane mod 3] */

static void links(const Par *P, const R *f, int i, Work *w) {
  long NP = (long)P->N1*P->N2, NS = NP*P->N0; int z = i%3;
  for (int d = 0; d < 3; d++) for (long x = 0; x < NP; x += W) {
    long y = x + W > NP ? NP - W : x; V s, c; trig(LD(f + (4+d)*NS + i*NP + y)*P->h, &s, &c); ST(w->s[z][d] + y, s); ST(w->c[z][d] + y, c);
  }
}

static void currents(const Par *P, const R *f, const R *p, int i, Work *w) {
  long NP = (long)P->N1*P->N2, NS = NP*P->N0, st[3] = {NP, P->N2, 1}; R sk = P->s, ih = 1/P->h; int z = i%3, zd = (i+2)%3;
  for (int j = 1; j < P->N1-1; j++) for (int k0 = 1; k0 < P->N2-1; k0 += W) {
    int k = k0 + W > P->N2-1 ? P->N2-1-W : k0; long y = (long)j*P->N2 + k, x = i*NP + y;
    V n[4], Dp[3][4], Dm[3][4], S[3][4][4], T[3], St[4][4], G[4][4];
    for (int a = 0; a < 4; a++) n[a] = LD(f + a*NS + x);
    for (int d = 0; d < 3; d++) {
      int zl = d ? z : zd; long yl = d ? y - st[d] : y;
      V u[4], l[4]; for (int a = 0; a < 4; a++) { u[a] = LD(f + a*NS + x + st[d]); l[a] = LD(f + a*NS + x - st[d]); }
      V c = LD(w->c[z][d]+y), q = LD(w->s[z][d]+y), c2 = LD(w->c[zl][d]+yl), q2 = LD(w->s[zl][d]+yl);
      Dp[d][0] = (c*u[0] + q*u[1] - n[0])*ih; Dp[d][1] = (c*u[1] - q*u[0] - n[1])*ih; Dp[d][2] = (u[2]-n[2])*ih; Dp[d][3] = (u[3]-n[3])*ih;
      Dm[d][0] = (n[0] - c2*l[0] + q2*l[1])*ih; Dm[d][1] = (n[1] - c2*l[1] - q2*l[0])*ih; Dm[d][2] = (n[2]-l[2])*ih; Dm[d][3] = (n[3]-l[3])*ih;
      for (int a = 0; a < 4; a++) for (int b = 0; b <= a; b++) S[d][a][b] = S[d][b][a] = .5*(Dp[d][a]*Dp[d][b] + Dm[d][a]*Dm[d][b]);
      T[d] = S[d][0][0] + S[d][1][1] + S[d][2][2] + S[d][3][3];
    }
    V Tt = T[0]+T[1]+T[2], g0 = 1 + sk*Tt;
    for (int a = 0; a < 4; a++) for (int b = 0; b < 4; b++) { St[a][b] = S[0][a][b]+S[1][a][b]+S[2][a][b]; G[a][b] = a == b ? g0 - sk*St[a][b] : -sk*St[a][b]; }
    V Gn[4], nGn, L[4][4], b1[4], v[4], inv[4];
    for (int a = 0; a < 4; a++) Gn[a] = G[a][0]*n[0] + G[a][1]*n[1] + G[a][2]*n[2] + G[a][3]*n[3];
    nGn = Gn[0]*n[0] + Gn[1]*n[1] + Gn[2]*n[2] + Gn[3]*n[3] + 1;
    for (int a = 0; a < 4; a++) {                                      /* Cholesky of the tangent block plus n n */
      for (int b = 0; b <= a; b++) {
        V q = G[a][b] - Gn[a]*n[b] - n[a]*Gn[b] + nGn*n[a]*n[b]; for (int c = 0; c < b; c++) q -= L[a][c]*L[b][c];
        if (a == b) { L[a][a] = vsqrt(q); inv[a] = 1/L[a][a]; } else L[a][b] = q*inv[b];
      }
      V q = .5*LD(p + a*NS + x); for (int c = 0; c < a; c++) q -= L[a][c]*b1[c]; b1[a] = q*inv[a];
    }
    for (int a = 3; a >= 0; a--) { V q = b1[a]; for (int c = a+1; c < 4; c++) q -= L[c][a]*v[c]; v[a] = q*inv[a]; }
    V vv = v[0]*v[0] + v[1]*v[1] + v[2]*v[2] + v[3]*v[3];
    ST(w->mu[z] + y, 2*(Gn[0]*v[0] + Gn[1]*v[1] + Gn[2]*v[2] + Gn[3]*v[3]));
    for (int a = 0; a < 4; a++) ST(w->v[z] + a*NP + y, v[a]);
    for (int d = 0; d < 3; d++) {
      V lead = 1 + sk*(Tt - T[d] - vv);
      for (int sg = 0; sg < 2; sg++) {
        const V *D = sg ? Dm[d] : Dp[d]; R *o = (sg ? w->fm[z] : w->fp[z]) + 4*d*NP + y; V vD = v[0]*D[0] + v[1]*D[1] + v[2]*D[2] + v[3]*D[3];
        for (int a = 0; a < 4; a++) { V q = -v[a]*vD; for (int c = 0; c < 4; c++) q += (St[a][c]-S[d][a][c])*D[c]; ST(o + a*NP, D[a]*lead - sk*q); }
      }
    }
  }
}

/* forces on plane i, added to the running sum (F, Q) with weight ww; the next stage's fields f0 + nx k go to (fn, pn) */
static void advance(const Par *P, const R *f, const R *p, int i, Work *w, const R *f0, const R *p0, R *F, R *Q, R *fn, R *pn, R ww, R nx) {
  long NP = (long)P->N1*P->N2, NS = NP*P->N0, st[3] = {NP, P->N2, 1}; R ih = 1/P->h; int z = i%3, zd = (i+2)%3, zu = (i+1)%3;
  V tmp[14];
  for (int j = 1; j < P->N1-1; j++) for (int k0 = 1; k0 < P->N2-1; k0 += W) {
    int k = k0, cut = 0; if (k0 + W > P->N2-1) { k = P->N2-1-W; cut = k0 - k; }                       /* the first `cut` lanes were done by the previous block */
    long y = (long)j*P->N2 + k, x = i*NP + y; V n[4], g[4], v[4], mu = LD(w->mu[z] + y);
    for (int a = 0; a < 4; a++) { n[a] = LD(f + a*NS + x); v[a] = LD(w->v[z] + a*NP + y); g[a] = a < 2 ? 0*n[a] : -2*P->m2*n[a]; }
    for (int d = 0; d < 3; d++) {
      long up = x + st[d]; int zl = d ? z : zd, zh = d ? z : zu; long yl = d ? y - st[d] : y, yh = d ? y + st[d] : y, o4 = 4*d*NP;
      V c = LD(w->c[z][d]+y), q = LD(w->s[z][d]+y), c2 = LD(w->c[zl][d]+yl), q2 = LD(w->s[zl][d]+yl), a[4], b[4], e[4], o[4];
      for (int t = 0; t < 4; t++) { a[t] = LD(w->fp[z]+o4+t*NP+y); b[t] = LD(w->fm[z]+o4+t*NP+y); e[t] = LD(w->fp[zl]+o4+t*NP+yl); o[t] = LD(w->fm[zh]+o4+t*NP+yh); }
      g[0] += (a[0] - b[0] - (c2*e[0] - q2*e[1]) + (c*o[0] + q*o[1]))*ih;
      g[1] += (a[1] - b[1] - (q2*e[0] + c2*e[1]) + (c*o[1] - q*o[0]))*ih;
      g[2] += (a[2] - b[2] - e[2] + o[2])*ih; g[3] += (a[3] - b[3] - e[3] + o[3])*ih;
      V u0 = LD(f + up), u1 = LD(f + NS + up);
      V H = -(a[0]*(c*u1 - q*u0) - a[1]*(c*u0 + q*u1)) - (o[0]*(c*n[1] + q*n[0]) - o[1]*(c*n[0] - q*n[1]));
      const R *Ad = f + (4+d)*NS;
      for (int t = 1; t < 3; t++) {
        int e2 = (d+t)%3; long ye = x + st[e2], we = x - st[e2]; const R *Ae = f + (4+e2)*NS;
        V B1 = LD(Ae+up) - LD(Ae+x) - LD(Ad+ye) + LD(Ad+x), B2 = LD(Ae+we+st[d]) - LD(Ae+we) - LD(Ad+x) + LD(Ad+we);
        H -= (B1 - B2)*ih*ih;
      }
      tmp[4+d] = LD(p + (4+d)*NS + x); tmp[11+d] = H;
    }
    V gn = 0*n[0], pv = gn; for (int a = 0; a < 4; a++) { g[a] -= mu*v[a]; gn += g[a]*n[a]; pv += LD(p + a*NS + x)*v[a]; tmp[a] = v[a]; }
    for (int a = 0; a < 4; a++) tmp[7+a] = g[a] - (gn + pv)*n[a];
    V m; for (int l = 0; l < W; l++) m[l] = l < cut ? 0 : ww;
    for (int a = 0; a < 7; a++) {
      long q = a*NS + x;
      ST(F + q, LD(F + q) + m*tmp[a]); ST(Q + q, LD(Q + q) + m*tmp[7+a]);
      if (nx != 0) { ST(fn + q, LD(f0 + q) + nx*tmp[a]); ST(pn + q, LD(p0 + q) + nx*tmp[7+a]); }
    }
  }
}

void run(const Par *P, R *f, R *p, R dt, int steps, const R *damp, R friction) {
  long NP = (long)P->N1*P->N2, NS = NP*P->N0, N = 7*NS; R *q[8]; for (int i = 0; i < 8; i++) q[i] = calloc(N, sizeof(R));
  R *f0 = q[0], *p0 = q[1], *F = q[6], *Q = q[7]; Work w;
  for (int z = 0; z < 3; z++) {
    for (int d = 0; d < 3; d++) { w.c[z][d] = calloc(NP, sizeof(R)); w.s[z][d] = calloc(NP, sizeof(R)); }
    w.fp[z] = calloc(12*NP, sizeof(R)); w.fm[z] = calloc(12*NP, sizeof(R)); w.mu[z] = calloc(NP, sizeof(R)); w.v[z] = calloc(4*NP, sizeof(R));
  }
  for (long x = 0; x < NS; x++) for (int c = 0; c < 7; c++) { f0[c*NS+x] = f[7*x+c]; p0[c*NS+x] = p[7*x+c]; }
  static const R c[4] = {0,.5,.5,1}, wt[4] = {1./6,1./3,1./3,1./6};
  memcpy(q[2], f0, N*sizeof(R)); memcpy(q[3], p0, N*sizeof(R)); memcpy(q[4], f0, N*sizeof(R)); memcpy(q[5], p0, N*sizeof(R));  /* the fixed outer layer */
  for (int t = 0; t < steps; t++) {
    memcpy(F, f0, N*sizeof(R)); memcpy(Q, p0, N*sizeof(R));
    const R *a = f0, *b = p0;
    for (int s = 0; s < 4; s++) {
      R *fn = q[2 + 2*(s%2)], *pn = q[3 + 2*(s%2)];
      memset(w.fp[0], 0, 12*NP*sizeof(R)); links(P, a, 0, &w); links(P, a, 1, &w); currents(P, a, b, 1, &w);
      for (int i = 1; i < P->N0-1; i++) {
        links(P, a, i+1, &w);
        if (i+1 < P->N0-1) currents(P, a, b, i+1, &w); else memset(w.fm[(i+1)%3], 0, 12*NP*sizeof(R));
        advance(P, a, b, i, &w, f0, p0, F, Q, fn, pn, wt[s]*dt, s < 3 ? c[s+1]*dt : 0);
      }
      a = fn; b = pn;
    }
    #pragma GCC ivdep
    for (long x = 0; x < NS; x++) {
      R g0 = F[x], g1 = F[NS+x], g2 = F[2*NS+x], g3 = F[3*NS+x], r = 1/sqrt(g0*g0 + g1*g1 + g2*g2 + g3*g3); g0 *= r; g1 *= r; g2 *= r; g3 *= r;
      R z = g0*Q[x] + g1*Q[NS+x] + g2*Q[2*NS+x] + g3*Q[3*NS+x];
      f0[x] = g0; f0[NS+x] = g1; f0[2*NS+x] = g2; f0[3*NS+x] = g3; f0[4*NS+x] = F[4*NS+x]; f0[5*NS+x] = F[5*NS+x]; f0[6*NS+x] = F[6*NS+x];
      p0[x] = Q[x] - z*g0; p0[NS+x] = Q[NS+x] - z*g1; p0[2*NS+x] = Q[2*NS+x] - z*g2; p0[3*NS+x] = Q[3*NS+x] - z*g3;
      p0[4*NS+x] = Q[4*NS+x]; p0[5*NS+x] = Q[5*NS+x]; p0[6*NS+x] = Q[6*NS+x];
    }
    if (friction != 0 || damp) for (long x = 0; x < NS; x++) { R e = exp(-dt*(friction + (damp ? damp[x] : 0))); for (int k = 0; k < 7; k++) p0[k*NS+x] *= e; }
  }
  for (long x = 0; x < NS; x++) for (int k = 0; k < 7; k++) { f[7*x+k] = f0[k*NS+x]; p[7*x+k] = p0[k*NS+x]; }
  for (int i = 0; i < 8; i++) free(q[i]);
  for (int z = 0; z < 3; z++) { for (int d = 0; d < 3; d++) { free(w.c[z][d]); free(w.s[z][d]); } free(w.fp[z]); free(w.fm[z]); free(w.mu[z]); free(w.v[z]); }
}
