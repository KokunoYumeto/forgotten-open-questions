/* Question 19: hill climbing for walks that must go far from home. Compiled and called by 19_climb.py.
   k different steps v[0..k-1] in R^D, step i taken m[i] times. If ends = 1, step 0 is the prescribed first and step 1 the prescribed last one (m = 1 for both). */
#include <math.h>
#include <string.h>
#include <stdlib.h>
#ifdef _WIN32
#define API __declspec(dllexport)
#else
#define API
#endif
static double *B = 0; static long cap = 0;

/* moves v to sum 0, scales the longest step to 1, and returns the least possible greatest |partial sum|^2: a table over all sub-multisets */
API double value(int D, int k, const int *m, double *v, int ends) {
  int n = 0, f = ends ? 2 : 0, a[24] = {0}; double c[8] = {0}, p[8] = {0}, mx = 0, q0 = 0; long N = 1, st[24];
  for (int i = 0; i < k; i++) { n += m[i]; for (int d = 0; d < D; d++) c[d] += m[i] * v[i*D+d]; }
  for (int i = 0; i < k; i++) { double q = 0; for (int d = 0; d < D; d++) { v[i*D+d] -= c[d] / n; q += v[i*D+d] * v[i*D+d]; } if (q > mx) mx = q; }
  if (mx < 1e-12) return 0;
  for (int i = 0; i < k * D; i++) v[i] /= sqrt(mx);
  for (int i = f; i < k; i++) { st[i] = N; N *= m[i] + 1; }
  if (N > cap) { free(B); B = malloc(N * sizeof(double)); cap = N; }
  if (ends) for (int d = 0; d < D; d++) { p[d] = v[d]; q0 += v[d] * v[d]; }
  B[0] = q0;
  for (long x = 1; x < N; x++) {
    int i = f; while (a[i] == m[i]) { for (int d = 0; d < D; d++) p[d] -= m[i] * v[i*D+d]; a[i++] = 0; }
    a[i]++; for (int d = 0; d < D; d++) p[d] += v[i*D+d];
    double q = 0, b = 1e9; for (int d = 0; d < D; d++) q += p[d] * p[d];
    for (int j = f; j < k; j++) if (a[j] && B[x - st[j]] < b) b = B[x - st[j]];
    B[x] = b > q ? b : q; }
  return B[N-1]; }

static unsigned long long r;
static double rnd(void) { r ^= r << 13; r ^= r >> 7; r ^= r << 17; return (r >> 11) * (1.0 / 9007199254740992.0); }
static double gauss(void) { return sqrt(-2 * log(rnd() + 1e-300)) * cos(6.283185307179586 * rnd()); }

API double climb(int D, int k, const int *m, double *u, int its, unsigned long long seed, int ends) {
  double v[200], best; r = 88172645463325252ULL ^ (seed * 0x9E3779B97F4A7C15ULL); for (int i = 0; i < 20; i++) rnd();
  for (int i = 0; i < k * D; i++) u[i] = gauss();
  best = value(D, k, m, u, ends);
  for (int n = 0; n < its; n++) {
    double s = 0.5 * pow(1e-4, (double)n / its); memcpy(v, u, sizeof(double) * D * k); int all = rnd() < .4, c = (int)(rnd() * k);
    for (int i = 0; i < k; i++) if (all || i == c) for (int d = 0; d < D; d++) v[i*D+d] += s * gauss();
    double f = value(D, k, m, v, ends); if (f >= best) { best = f; memcpy(u, v, sizeof(double) * D * k); } }
  return best; }
