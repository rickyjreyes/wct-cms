/* Time evolution in three dimensions, no symmetry assumed, of the neutral relativistic ring action (tied_string.py):
     L = n_t G n_t + A_t^2/2 - |D n|^2 - s (areas)^2 - m2 |sigma|^2 - B^2/2,   n in S^3, D acts on n0 + i n1 through A, A_0 = 0, G = 1 + s(tr S - S).
   The lattice action is gauge invariant (links), S_i = (D+ D+^T + D- D-^T)/2, so energy and Gauss's law are exact constants of the semi-discrete motion.
   Momentum p = tangent part of 2 G v. RK4 in time. Optional sponge near the walls (rate gamma) and global friction (relaxation).
   Library interface for Python (ctypes): arrays f[site][7], p[site][7], site = (i*N1 + j)*N2 + k. The outermost layer is held fixed. */
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <omp.h>
typedef double R;
typedef struct { int N0, N1, N2; R h, s, m2; } Par;
#define AT(i,j,k) (((long)(i)*P->N1 + (j))*P->N2 + (k))
static R *FP = 0, *FM = 0; static long cap = 0;

static inline void solve4(const R G[4][4], const R b[4], R x[4]) {          /* Cholesky */
  R L[4][4], y[4];
  for (int i = 0; i < 4; i++) {
    for (int j = 0; j <= i; j++) { R q = G[i][j]; for (int k = 0; k < j; k++) q -= L[i][k]*L[j][k]; L[i][j] = i == j ? sqrt(q) : q/L[j][j]; }
    R q = b[i]; for (int k = 0; k < i; k++) q -= L[i][k]*y[k]; y[i] = q/L[i][i];
  }
  for (int i = 3; i >= 0; i--) { R q = y[i]; for (int k = i+1; k < 4; k++) q -= L[k][i]*x[k]; x[i] = q/L[i][i]; }
}

/* df = velocities, dp = forces; en[0..2] = kinetic, potential, degree. mode 1: energies only, 2: the caller's p holds velocities v on entry -> p on exit */
void rhs(const Par *P, const R *f, R *p, R *df, R *dp, R *en, int mode) {
  long NS = (long)P->N0*P->N1*P->N2, st[3] = {(long)P->N1*P->N2, P->N2, 1};
  R h = P->h, s = P->s, m2 = P->m2, ih = 1/h, K = 0, V = 0, Q = 0;
  if (NS > cap) { free(FP); free(FM); FP = malloc(NS*12*sizeof(R)); FM = malloc(NS*12*sizeof(R)); cap = NS; }
  #pragma omp parallel for schedule(static) reduction(+:K,V,Q) collapse(2)
  for (int i = 0; i < P->N0; i++) for (int j = 0; j < P->N1; j++) for (int k = 0; k < P->N2; k++) {
    long x = AT(i,j,k); R *fp = FP + 12*x, *fm = FM + 12*x;
    int edge = i == 0 || j == 0 || k == 0 || i == P->N0-1 || j == P->N1-1 || k == P->N2-1;
    if (edge) { memset(fp, 0, 12*sizeof(R)); memset(fm, 0, 12*sizeof(R)); if (df) for (int c = 0; c < 7; c++) df[7*x+c] = 0; if (mode == 2) for (int c = 0; c < 7; c++) p[7*x+c] = 0; continue; }
    const R *n = f + 7*x; R Dp[3][4], Dm[3][4], S[3][4][4], T[3];
    for (int d = 0; d < 3; d++) {
      const R *u = f + 7*(x+st[d]), *w = f + 7*(x-st[d]);
      R c = cos(h*n[4+d]), q = sin(h*n[4+d]), c2 = cos(h*w[4+d]), q2 = sin(h*w[4+d]);
      Dp[d][0] = (c*u[0] + q*u[1] - n[0])*ih; Dp[d][1] = (c*u[1] - q*u[0] - n[1])*ih; Dp[d][2] = (u[2]-n[2])*ih; Dp[d][3] = (u[3]-n[3])*ih;
      Dm[d][0] = (n[0] - c2*w[0] + q2*w[1])*ih; Dm[d][1] = (n[1] - c2*w[1] - q2*w[0])*ih; Dm[d][2] = (n[2]-w[2])*ih; Dm[d][3] = (n[3]-w[3])*ih;
      T[d] = 0;
      for (int a = 0; a < 4; a++) { for (int b = 0; b < 4; b++) S[d][a][b] = .5*(Dp[d][a]*Dp[d][b] + Dm[d][a]*Dm[d][b]); T[d] += S[d][a][a]; }
    }
    R G[4][4], v[4], St[4][4], Tt = T[0]+T[1]+T[2];
    for (int a = 0; a < 4; a++) for (int b = 0; b < 4; b++) { St[a][b] = S[0][a][b]+S[1][a][b]+S[2][a][b]; G[a][b] = (a == b ? 1 + s*Tt : 0) - s*St[a][b]; }
    if (mode == 2) {
      R Gv[4], g = 0; for (int a = 0; a < 4; a++) v[a] = p[7*x+a];
      for (int a = 0; a < 4; a++) { Gv[a] = 0; for (int b = 0; b < 4; b++) Gv[a] += 2*G[a][b]*v[b]; g += Gv[a]*n[a]; }
      for (int a = 0; a < 4; a++) p[7*x+a] = Gv[a] - g*n[a];
      continue;
    }
    R Gn[4], nGn = 0, M[4][4], b[4];
    for (int a = 0; a < 4; a++) { Gn[a] = 0; for (int c = 0; c < 4; c++) Gn[a] += G[a][c]*n[c]; nGn += Gn[a]*n[a]; }
    for (int a = 0; a < 4; a++) { b[a] = .5*p[7*x+a]; for (int c = 0; c < 4; c++) M[a][c] = G[a][c] - Gn[a]*n[c] - n[a]*Gn[c] + (nGn + 1)*n[a]*n[c]; }
    solve4(M, b, v);
    R vv = 0, kin = 0, mu = 0; for (int a = 0; a < 4; a++) { vv += v[a]*v[a]; kin += .5*p[7*x+a]*v[a]; mu += 2*Gn[a]*v[a]; }
    R pot = Tt + m2*(n[2]*n[2]+n[3]*n[3]);
    for (int d = 0; d < 3; d++) { int e = (d+1)%3; R tr = 0; for (int a = 0; a < 4; a++) for (int c = 0; c < 4; c++) tr += S[d][a][c]*S[e][a][c]; pot += s*(T[d]*T[e] - tr); }
    for (int d = 0; d < 3; d++) {                                      /* B on the plaquette (d, e) and electric energy */
      int e = (d+1)%3; const R *u = f+7*(x+st[d]), *w = f+7*(x+st[e]); R B = (u[4+e]-n[4+e]-w[4+d]+n[4+d])*ih; pot += .5*B*B; kin += .5*p[7*x+4+d]*p[7*x+4+d];
    }
    K += kin; V += pot;
    R m[3][4]; for (int d = 0; d < 3; d++) for (int a = 0; a < 4; a++) m[d][a] = .5*ih*(f[7*(x+st[d])+a]-f[7*(x-st[d])+a]);   /* plain, not covariant: the degree */
    { R A[4][4]; memcpy(A[0], n, 4*sizeof(R)); memcpy(A[1], m[0], 4*sizeof(R)); memcpy(A[2], m[1], 4*sizeof(R)); memcpy(A[3], m[2], 4*sizeof(R)); R det = 1;
      for (int c = 0; c < 4; c++) { int q = c; for (int a = c+1; a < 4; a++) if (fabs(A[a][c]) > fabs(A[q][c])) q = a; if (A[q][c] == 0) { det = 0; break; }
        if (q != c) { det = -det; for (int b2 = 0; b2 < 4; b2++) { R t = A[q][b2]; A[q][b2] = A[c][b2]; A[c][b2] = t; } }
        det *= A[c][c]; for (int a = c+1; a < 4; a++) { R t = A[a][c]/A[c][c]; for (int b2 = c; b2 < 4; b2++) A[a][b2] -= t*A[c][b2]; } }
      Q += det; }
    if (mode == 1) continue;
    for (int a = 0; a < 4; a++) df[7*x+a] = v[a];
    for (int d = 0; d < 3; d++) df[7*x+4+d] = p[7*x+4+d];
    dp[7*x] = mu;                                                     /* kept for the second sweep */
    for (int d = 0; d < 3; d++) {
      R Tc = Tt - T[d];
      for (int sg = 0; sg < 2; sg++) {
        const R *D = sg ? Dm[d] : Dp[d]; R *o = (sg ? fm : fp) + 4*d, vD = 0; for (int a = 0; a < 4; a++) vD += v[a]*D[a];
        for (int a = 0; a < 4; a++) { R q = 0; for (int c = 0; c < 4; c++) q += (St[a][c]-S[d][a][c])*D[c]; o[a] = D[a]*(1 + s*(Tc - vv)) - s*q + s*v[a]*vD; }
      }
    }
  }
  R h3 = h*h*h; if (en) { en[0] = K*h3; en[1] = V*h3; en[2] = Q*h3/(2*M_PI*M_PI); }
  if (mode) return;
  #pragma omp parallel for schedule(static) collapse(2)
  for (int i = 0; i < P->N0; i++) for (int j = 0; j < P->N1; j++) for (int k = 0; k < P->N2; k++) {
    long x = AT(i,j,k);
    if (i == 0 || j == 0 || k == 0 || i == P->N0-1 || j == P->N1-1 || k == P->N2-1) { for (int c = 0; c < 7; c++) dp[7*x+c] = 0; continue; }
    const R *n = f + 7*x; R g[4] = {0, 0, -2*m2*n[2], -2*m2*n[3]}, mu = dp[7*x];
    for (int d = 0; d < 3; d++) {
      long y = x + st[d], w = x - st[d]; const R *u = f + 7*y;
      R c = cos(h*n[4+d]), q = sin(h*n[4+d]), c2 = cos(h*f[7*w+4+d]), q2 = sin(h*f[7*w+4+d]);
      const R *a = FP + 12*x + 4*d, *b = FM + 12*x + 4*d, *e = FP + 12*w + 4*d, *o = FM + 12*y + 4*d;
      g[0] += (a[0] - b[0] - (c2*e[0] - q2*e[1]) + (c*o[0] + q*o[1]))*ih;
      g[1] += (a[1] - b[1] - (q2*e[0] + c2*e[1]) + (c*o[1] - q*o[0]))*ih;
      g[2] += (a[2] - b[2] - e[2] + o[2])*ih; g[3] += (a[3] - b[3] - e[3] + o[3])*ih;
      R w0 = c*u[0]+q*u[1], w1 = c*u[1]-q*u[0], v0 = c*n[0]-q*n[1], v1 = c*n[1]+q*n[0];
      R F = -(a[0]*w1 - a[1]*w0) - (o[0]*v1 - o[1]*v0);
      for (int t = 1; t < 3; t++) {                                   /* - dB^2/2 / dA_d */
        int e2 = (d+t)%3; long ye = x + st[e2], we = x - st[e2];
        R B1 = (f[7*y+4+e2]-n[4+e2]-f[7*ye+4+d]+n[4+d])*ih, B2 = (f[7*(we+st[d])+4+e2]-f[7*we+4+e2]-n[4+d]+f[7*we+4+d])*ih;
        F -= (B1 - B2)*ih;
      }
      dp[7*x+4+d] = F;
    }
    R gn = 0, pv = 0; for (int a = 0; a < 4; a++) { g[a] -= mu*df[7*x+a]; gn += g[a]*n[a]; pv += p[7*x+a]*df[7*x+a]; }
    for (int a = 0; a < 4; a++) dp[7*x+a] = g[a] - (gn + pv)*n[a];
  }
}

void run(const Par *P, R *f, R *p, R dt, int steps, const R *damp, R friction) {
  long N = 7*(long)P->N0*P->N1*P->N2; static R *a = 0, *b = 0, *k1 = 0, *k2 = 0, *F = 0, *Pp = 0; static long have = 0;
  if (N > have) { R **q[6] = {&a,&b,&k1,&k2,&F,&Pp}; for (int i = 0; i < 6; i++) { free(*q[i]); *q[i] = malloc(N*sizeof(R)); } have = N; }
  static const R c[4] = {0,.5,.5,1}, w[4] = {1./6,1./3,1./3,1./6};
  for (int t = 0; t < steps; t++) {
    #pragma omp parallel for
    for (long i = 0; i < N; i++) { F[i] = f[i]; Pp[i] = p[i]; a[i] = f[i]; b[i] = p[i]; }
    for (int s = 0; s < 4; s++) {
      rhs(P, a, b, k1, k2, 0, 0);
      R nx = s < 3 ? c[s+1]*dt : 0, ww = w[s]*dt;
      #pragma omp parallel for
      for (long i = 0; i < N; i++) { F[i] += ww*k1[i]; Pp[i] += ww*k2[i]; if (s < 3) { a[i] = f[i] + nx*k1[i]; b[i] = p[i] + nx*k2[i]; } }
    }
    #pragma omp parallel for
    for (long x = 0; x < N/7; x++) {
      R *g = F+7*x, *q = Pp+7*x, r = 1/sqrt(g[0]*g[0]+g[1]*g[1]+g[2]*g[2]+g[3]*g[3]), z = 0;
      for (int c1 = 0; c1 < 4; c1++) { g[c1] *= r; z += g[c1]*q[c1]; }
      R e = exp(-dt*(friction + (damp ? damp[x] : 0)));
      for (int c1 = 0; c1 < 4; c1++) q[c1] = (q[c1]-z*g[c1])*e;
      for (int c1 = 4; c1 < 7; c1++) q[c1] *= e;
      memcpy(f+7*x, g, 7*sizeof(R)); memcpy(p+7*x, q, 7*sizeof(R));
    }
  }
}

/* largest violation of Gauss's law: div E = charge density of phi */
R gauss(const Par *P, const R *f, const R *p) {
  long st[3] = {(long)P->N1*P->N2, P->N2, 1}; R m = 0;
  #pragma omp parallel for reduction(max:m) collapse(2)
  for (int i = 2; i < P->N0-2; i++) for (int j = 2; j < P->N1-2; j++) for (int k = 2; k < P->N2-2; k++) {
    long x = AT(i,j,k); R q = p[7*x+1]*f[7*x] - p[7*x]*f[7*x+1], d = 0;
    for (int c = 0; c < 3; c++) d += (p[7*x+4+c] - p[7*(x-st[c])+4+c])/P->h;
    q = fabs(q - d); if (q > m) m = q;
  }
  return m;
}
