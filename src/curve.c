/* Functions of the elastic basis "jfpcah" without the SRVF, from their coefficients: the same as
 * .elasticToFunctions(), for predict.mvbMean().
 *   M    coefficients, functions x basis components (K)
 *   Af   the basis of the aligned functions, and their mean as last row, (K + 1) x time points
 *   Aw   the same for the log-derivatives of the warping functions, without the weight C
 *   t    time points
 * Returns functions x time points. */
#include <math.h>
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>

static SEXP mvb_curve(SEXP M_, SEXP Af_, SEXP Aw_, SEXP t_) {
    const int n = nrows(M_), K = ncols(M_), N = LENGTH(t_);
    if (!isReal(M_) || !isReal(Af_) || !isReal(Aw_) || !isReal(t_) || N < 2 || nrows(Af_) != K + 1 || nrows(Aw_) != K + 1 ||
        ncols(Af_) != N || ncols(Aw_) != N)
        error("the sizes or types of the arguments do not agree");
    const double *M = REAL(M_), *Af = REAL(Af_), *Aw = REAL(Aw_), *t = REAL(t_);
    SEXP ans = PROTECT(allocMatrix(REALSXP, n, N));
    double *m = (double *) R_alloc((size_t) K + 1 + 3 * (size_t) N, sizeof(double)), *f = m + K + 1, *w = f + N, *g = w + N, *out = REAL(ans);
    m[K] = 1;                                       /* the mean has weight 1 */
    for (int j = 0; j < n; j++) {
        double top = R_NegInf, was = 0;
        for (int l = 0; l < K; l++) m[l] = M[(size_t) l * n + j];
        for (int i = 0; i < N; i++) {
            const double *a = Af + (size_t) i * (K + 1), *b = Aw + (size_t) i * (K + 1);
            double u = 0, v = 0;
            for (int l = 0; l <= K; l++) { u += a[l] * m[l];  v += b[l] * m[l]; }
            f[i] = u;  w[i] = v;  if (v > top) top = v;
        }
        for (int i = 0; i < N; i++) {               /* the warp; slopes at least 1e-8 of the largest, as toFunctions has it */
            const double e = fmax(exp(w[i] - top), 1e-8);
            g[i] = i > 0 ? g[i - 1] + was + e : 0;
            was = e;
        }
        const double total = g[N - 1], t0 = t[0], span = t[N - 1] - t[0];
        for (int i = 0; i < N; i++) g[i] = t0 + span * (g[i] / total);
        g[N - 1] = t[N - 1];
        for (int i = 0, k = 0; i < N; i++) {        /* f(gam(s)) is the aligned function at s: interpolate */
            while (k < N - 2 && g[k + 1] <= t[i]) k++;
            out[(size_t) i * n + j] = f[k] + (f[k + 1] - f[k]) * ((t[i] - g[k]) / (g[k + 1] - g[k]));
        }
    }
    UNPROTECT(1);
    return ans;
}

static const R_CallMethodDef calls[] = {{"C_mvb_curve", (DL_FUNC) &mvb_curve, 4}, {NULL, NULL, 0}};

void R_init_mvBayes(DllInfo *dll) {
    R_registerRoutines(dll, NULL, calls, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
}
