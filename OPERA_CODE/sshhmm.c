/*
 * sshhmm.c
 *
 * Clip-level kernels for the shared-state hierarchical hidden Markov
 * mixture (Section 2.2 of the paper).  Everything that costs
 * O(Pbar S^2 sum T_{m,n}) lives here; the piece and opera levels are
 * cheap and are done in R (sshhmm.r).
 *
 * Compile with   R CMD SHLIB sshhmm.c   (sshhmm.r does this by itself,
 * with OpenMP switched on).
 *
 * Conventions
 *   Yt     d x Ttot   all clips of all pieces, one clip per column,
 *                     pieces stored one after another
 *   plen   npieces    number of clips T_{m,n} of each piece
 *   theta  d x S      state means in the coordinates of (2.12)
 *   eps2              noise variance epsilon^2 of (2.2)
 *   lsig   S x Pbar   log sigma~_p(s)                    of (2.4)
 *   lB     S x S x Pbar   log B~_p(s,s')  stored [s,s',p]  of (2.4)
 *
 * The forward and backward recursions of (2.5) are run with rescaling at
 * every step (Remark 2.4 iii): the emissions of a clip are divided by
 * their largest value and the forward variable is normalised to sum to
 * one, the logarithms of both factors being accumulated in log Z.
 * exp(log sigma~) and exp(log B~) are floored at 1e-300, which only
 * matters for Dirichlet parameters below about 0.0015.
 */

#include <R.h>
#include <Rinternals.h>
#include <Rmath.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>
#ifdef _OPENMP
#include <omp.h>
#endif

#define TINY 1e-300

/* log g_s(y_t) of (2.2) for one piece: ll[t*S + s] */
static void emis_log(const double *Y, int T, int d, const double *theta,
                     int S, double inv2e, double c0, double *ll)
{
    for (int t = 0; t < T; t++) {
        const double *y = Y + (size_t)t * d;
        for (int s = 0; s < S; s++) {
            const double *th = theta + (size_t)s * d;
            double acc = 0.0;
            for (int i = 0; i < d; i++) {
                double df = y[i] - th[i];
                acc += df * df;
            }
            ll[(size_t)t * S + s] = c0 - acc * inv2e;
        }
    }
}

/* in place: ll[t,] -> exp(ll[t,] - max), cmax[t] = max */
static void emis_scale(double *ll, int T, int S, double *cmax)
{
    for (int t = 0; t < T; t++) {
        double *l = ll + (size_t)t * S, mx = l[0];
        for (int s = 1; s < S; s++) if (l[s] > mx) mx = l[s];
        for (int s = 0; s < S; s++) l[s] = exp(l[s] - mx);
        cmax[t] = mx;
    }
}

/*
 * Scaled forward pass for one piece and one piece type.
 *   b, cmax   scaled emissions from emis_scale
 *   pi0       exp(log sigma~_p),  A[s + S*s'] = exp(log B~_p(s,s'))
 *   keep != 0 : alpha holds T*S values (all normalised u_t), cs the
 *               normalising constants; keep == 0 : alpha holds 2*S values
 * Returns log Z_{m,n}(p).
 */
static double forward(const double *b, const double *cmax, int T, int S,
                      const double *pi0, const double *A,
                      double *alpha, double *cs, int keep)
{
    double logZ = 0.0, c = 0.0;
    double *cur = alpha, *prev;
    for (int s = 0; s < S; s++) { cur[s] = pi0[s] * b[s]; c += cur[s]; }
    for (int s = 0; s < S; s++) cur[s] /= c;
    logZ += log(c) + cmax[0];
    if (keep) cs[0] = c;
    for (int t = 1; t < T; t++) {
        const double *bt = b + (size_t)t * S;
        prev = cur;
        cur  = keep ? alpha + (size_t)t * S : (prev == alpha ? alpha + S : alpha);
        c = 0.0;
        for (int sp = 0; sp < S; sp++) {
            const double *Ac = A + (size_t)sp * S;
            double acc = 0.0;
            for (int s = 0; s < S; s++) acc += prev[s] * Ac[s];
            acc *= bt[sp];
            cur[sp] = acc;
            c += acc;
        }
        double inv = 1.0 / c;
        for (int sp = 0; sp < S; sp++) cur[sp] *= inv;
        logZ += log(c) + cmax[t];
        if (keep) cs[t] = c;
    }
    return logZ;
}

/* exp() of the expected log parameters, floored */
static void exp_floor(const double *x, double *out, size_t n)
{
    for (size_t i = 0; i < n; i++) {
        double v = exp(x[i]);
        out[i] = (v > TINY) ? v : TINY;
    }
}

static int get_threads(SEXP nthreads)
{
    int nth = asInteger(nthreads);
#ifdef _OPENMP
    if (nth < 1) nth = omp_get_max_threads();
#else
    nth = 1;
#endif
    return nth;
}

/* ------------------------------------------------------------------ */
/* log Z_{m,n}(p) for every piece and every piece type: Pbar x npieces  */
/* ------------------------------------------------------------------ */
SEXP C_clip_forward(SEXP Yt, SEXP plen, SEXP theta, SEXP eps2, SEXP lsig,
                    SEXP lB, SEXP nthreads)
{
    const int d = nrows(Yt), S = ncols(theta), P = ncols(lsig);
    const int np = LENGTH(plen);
    const int *len = INTEGER(plen);
    const double *Y = REAL(Yt), *th = REAL(theta);
    const double e2 = asReal(eps2), inv2e = 0.5 / e2;
    const double c0 = -0.5 * d * log(2.0 * M_PI * e2);
    int nth = get_threads(nthreads), Tmax = 0, fail = 0;

    size_t *start = (size_t *) R_alloc(np, sizeof(size_t));
    size_t tot = 0;
    for (int j = 0; j < np; j++) {
        start[j] = tot; tot += len[j];
        if (len[j] > Tmax) Tmax = len[j];
    }
    if (tot != (size_t) ncols(Yt)) error("sum(plen) != ncol(Yt)");

    double *pi0 = (double *) R_alloc((size_t)S * P, sizeof(double));
    double *A   = (double *) R_alloc((size_t)S * S * P, sizeof(double));
    exp_floor(REAL(lsig), pi0, (size_t)S * P);
    exp_floor(REAL(lB),   A,   (size_t)S * S * P);

    SEXP ans = PROTECT(allocMatrix(REALSXP, P, np));
    double *out = REAL(ans);

#ifdef _OPENMP
#pragma omp parallel num_threads(nth)
#endif
    {
        double *b    = (double *) malloc((size_t)Tmax * S * sizeof(double));
        double *cmax = (double *) malloc((size_t)Tmax * sizeof(double));
        double *al   = (double *) malloc((size_t)2 * S * sizeof(double));
        if (!b || !cmax || !al) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
            fail = 1;
        } else {
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 4)
#endif
            for (int j = 0; j < np; j++) {
                int T = len[j];
                emis_log(Y + start[j] * d, T, d, th, S, inv2e, c0, b);
                emis_scale(b, T, S, cmax);
                for (int p = 0; p < P; p++)
                    out[(size_t)j * P + p] =
                        forward(b, cmax, T, S, pi0 + (size_t)p * S,
                                A + (size_t)p * S * S, al, NULL, 0);
            }
        }
        free(b); free(cmax); free(al);
    }
    UNPROTECT(1);
    if (fail) error("out of memory in C_clip_forward");
    return ans;
}

/* ------------------------------------------------------------------ */
/* Weighted sufficient statistics of the clip level.                   */
/*   W  Pbar x npieces,  W[p,j] = w_{m,n}(p) of (2.7); types with      */
/*      W[p,j] == 0 are skipped for piece j                             */
/* Returns                                                             */
/*   z0   S x Pbar        sum_{m,n} w(p) r_1(s|p)              (2.10)  */
/*   xi   S x S x Pbar    sum_{m,n} w(p) sum_t xi_t(s,s'|p)    (2.10)  */
/*   occ  S               sum_{m,n,t} c_t(s)                   (2.11)  */
/*   sy   d x S           sum_{m,n,t} c_t(s) Y_t               (2.12)  */
/*   post S x Ttot        c_{m,n,t}(s) = q(S_{m,n,t}=s), if wanted     */
/* ------------------------------------------------------------------ */
SEXP C_clip_stats(SEXP Yt, SEXP plen, SEXP theta, SEXP eps2, SEXP lsig,
                  SEXP lB, SEXP W, SEXP want_post, SEXP nthreads)
{
    const int d = nrows(Yt), S = ncols(theta), P = ncols(lsig);
    const int np = LENGTH(plen);
    const int *len = INTEGER(plen);
    const double *Y = REAL(Yt), *th = REAL(theta), *w = REAL(W);
    const double e2 = asReal(eps2), inv2e = 0.5 / e2;
    const double c0 = -0.5 * d * log(2.0 * M_PI * e2);
    const int wp = asLogical(want_post);
    int nth = get_threads(nthreads), Tmax = 0, fail = 0;

    size_t *start = (size_t *) R_alloc(np, sizeof(size_t));
    size_t tot = 0;
    for (int j = 0; j < np; j++) {
        start[j] = tot; tot += len[j];
        if (len[j] > Tmax) Tmax = len[j];
    }
    if (tot != (size_t) ncols(Yt)) error("sum(plen) != ncol(Yt)");
    if (nrows(W) != P || ncols(W) != np) error("W must be Pbar x npieces");

    double *pi0 = (double *) R_alloc((size_t)S * P, sizeof(double));
    double *A   = (double *) R_alloc((size_t)S * S * P, sizeof(double));
    exp_floor(REAL(lsig), pi0, (size_t)S * P);
    exp_floor(REAL(lB),   A,   (size_t)S * S * P);

    const size_t nz0 = (size_t)S * P, nxi = (size_t)S * S * P,
                 nsy = (size_t)d * S;
    SEXP z0 = PROTECT(allocMatrix(REALSXP, S, P));
    SEXP xi = PROTECT(alloc3DArray(REALSXP, S, S, P));
    SEXP occ = PROTECT(allocVector(REALSXP, S));
    SEXP sy = PROTECT(allocMatrix(REALSXP, d, S));
    SEXP post = PROTECT(wp ? allocMatrix(REALSXP, S, (int) tot) : R_NilValue);
    double *gz0 = REAL(z0), *gxi = REAL(xi), *gocc = REAL(occ), *gsy = REAL(sy);
    double *gpost = wp ? REAL(post) : NULL;
    memset(gz0, 0, nz0 * sizeof(double));
    memset(gxi, 0, nxi * sizeof(double));
    memset(gocc, 0, S * sizeof(double));
    memset(gsy, 0, nsy * sizeof(double));

#ifdef _OPENMP
#pragma omp parallel num_threads(nth)
#endif
    {
        double *b    = (double *) malloc((size_t)Tmax * S * sizeof(double));
        double *cmax = (double *) malloc((size_t)Tmax * sizeof(double));
        double *al   = (double *) malloc((size_t)Tmax * S * sizeof(double));
        double *cs   = (double *) malloc((size_t)Tmax * sizeof(double));
        double *cp   = (double *) malloc((size_t)Tmax * S * sizeof(double));
        double *bet  = (double *) malloc((size_t)3 * S * sizeof(double));
        double *lz0  = (double *) calloc(nz0, sizeof(double));
        double *lxi  = (double *) calloc(nxi, sizeof(double));
        double *locc = (double *) calloc(S, sizeof(double));
        double *lsy  = (double *) calloc(nsy, sizeof(double));
        if (!b || !cmax || !al || !cs || !cp || !bet || !lz0 || !lxi ||
            !locc || !lsy) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
            fail = 1;
        } else {
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 4)
#endif
            for (int j = 0; j < np; j++) {
                const int T = len[j];
                const double *Yj = Y + start[j] * d;
                emis_log(Yj, T, d, th, S, inv2e, c0, b);
                emis_scale(b, T, S, cmax);
                memset(cp, 0, (size_t)T * S * sizeof(double));
                for (int p = 0; p < P; p++) {
                    const double wt = w[(size_t)j * P + p];
                    if (!(wt > 0.0)) continue;
                    const double *Ap = A + (size_t)p * S * S;
                    double *xip = lxi + (size_t)p * S * S;
                    forward(b, cmax, T, S, pi0 + (size_t)p * S, Ap, al, cs, 1);
                    double *bt = bet, *nb = bet + S, *wv = bet + 2 * S, *tmp;
                    for (int s = 0; s < S; s++) bt[s] = 1.0;
                    for (int t = T - 1; t >= 0; t--) {
                        const double *at = al + (size_t)t * S;
                        double *cpt = cp + (size_t)t * S;
                        /* r_t(s|p) = u_t(s) v_t(s) / Z */
                        for (int s = 0; s < S; s++) cpt[s] += wt * at[s] * bt[s];
                        if (t == 0) {
                            double *z = lz0 + (size_t)p * S;
                            for (int s = 0; s < S; s++) z[s] += wt * at[s] * bt[s];
                            break;
                        }
                        const double *bb = b + (size_t)t * S;
                        const double *ap = al + (size_t)(t - 1) * S;
                        const double ic = 1.0 / cs[t];
                        for (int sp = 0; sp < S; sp++) wv[sp] = bb[sp] * bt[sp] * ic;
                        for (int s = 0; s < S; s++) nb[s] = 0.0;
                        for (int sp = 0; sp < S; sp++) {
                            const double *Ac = Ap + (size_t)sp * S;
                            double *xc = xip + (size_t)sp * S;
                            const double v = wv[sp], f = wt * v;
                            for (int s = 0; s < S; s++) {
                                /* xi_t(s,s'|p) and v_{t-1}(s) */
                                xc[s] += ap[s] * Ac[s] * f;
                                nb[s] += Ac[s] * v;
                            }
                        }
                        tmp = bt; bt = nb; nb = tmp;
                    }
                }
                for (int t = 0; t < T; t++) {
                    const double *cpt = cp + (size_t)t * S;
                    const double *y = Yj + (size_t)t * d;
                    for (int s = 0; s < S; s++) {
                        const double c = cpt[s];
                        double *sys = lsy + (size_t)s * d;
                        locc[s] += c;
                        for (int i = 0; i < d; i++) sys[i] += c * y[i];
                    }
                }
                if (wp)
                    memcpy(gpost + start[j] * S, cp, (size_t)T * S * sizeof(double));
            }
#ifdef _OPENMP
#pragma omp critical
#endif
            {
                for (size_t i = 0; i < nz0; i++) gz0[i] += lz0[i];
                for (size_t i = 0; i < nxi; i++) gxi[i] += lxi[i];
                for (int i = 0; i < S; i++) gocc[i] += locc[i];
                for (size_t i = 0; i < nsy; i++) gsy[i] += lsy[i];
            }
        }
        free(b); free(cmax); free(al); free(cs); free(cp); free(bet);
        free(lz0); free(lxi); free(locc); free(lsy);
    }

    const char *nms[] = {"z0", "xi", "occ", "sy", "post", ""};
    SEXP ans = PROTECT(mkNamed(VECSXP, nms));
    SET_VECTOR_ELT(ans, 0, z0);
    SET_VECTOR_ELT(ans, 1, xi);
    SET_VECTOR_ELT(ans, 2, occ);
    SET_VECTOR_ELT(ans, 3, sy);
    SET_VECTOR_ELT(ans, 4, post);
    UNPROTECT(6);
    if (fail) error("out of memory in C_clip_stats");
    return ans;
}

/* ------------------------------------------------------------------ */
/* Clip-level Viterbi: the sums of the forward recursion are replaced  */
/* by maxima.                                                          */
/*   ptype = NULL : Pbar x npieces matrix of the maximal log scores    */
/*   ptype = integer(npieces), 1-based piece types :                   */
/*                  list(path = integer(Ttot) 1-based clip states,     */
/*                       score = numeric(npieces))                     */
/* ------------------------------------------------------------------ */
static double viterbi(const double *ll, int T, int S, const double *ls,
                      const double *lA, double *dl, int *bp, int *path)
{
    double *cur = dl, *prev = dl + S, *tmp;
    for (int s = 0; s < S; s++) cur[s] = ls[s] + ll[s];
    for (int t = 1; t < T; t++) {
        tmp = cur; cur = prev; prev = tmp;
        const double *lt = ll + (size_t)t * S;
        for (int sp = 0; sp < S; sp++) {
            const double *Ac = lA + (size_t)sp * S;
            double best = prev[0] + Ac[0];
            int arg = 0;
            for (int s = 1; s < S; s++) {
                double v = prev[s] + Ac[s];
                if (v > best) { best = v; arg = s; }
            }
            cur[sp] = best + lt[sp];
            if (bp) bp[(size_t)t * S + sp] = arg;
        }
    }
    double best = cur[0];
    int arg = 0;
    for (int s = 1; s < S; s++) if (cur[s] > best) { best = cur[s]; arg = s; }
    if (path) {
        path[T - 1] = arg + 1;
        for (int t = T - 1; t > 0; t--) {
            arg = bp[(size_t)t * S + arg];
            path[t - 1] = arg + 1;
        }
    }
    return best;
}

SEXP C_clip_viterbi(SEXP Yt, SEXP plen, SEXP theta, SEXP eps2, SEXP lsig,
                    SEXP lB, SEXP ptype, SEXP nthreads)
{
    const int d = nrows(Yt), S = ncols(theta), P = ncols(lsig);
    const int np = LENGTH(plen);
    const int *len = INTEGER(plen);
    const double *Y = REAL(Yt), *th = REAL(theta);
    const double *ls = REAL(lsig), *lA = REAL(lB);
    const double e2 = asReal(eps2), inv2e = 0.5 / e2;
    const double c0 = -0.5 * d * log(2.0 * M_PI * e2);
    const int paths = !isNull(ptype);
    const int *pt = paths ? INTEGER(ptype) : NULL;
    int nth = get_threads(nthreads), Tmax = 0, fail = 0;

    size_t *start = (size_t *) R_alloc(np, sizeof(size_t));
    size_t tot = 0;
    for (int j = 0; j < np; j++) {
        start[j] = tot; tot += len[j];
        if (len[j] > Tmax) Tmax = len[j];
    }
    if (tot != (size_t) ncols(Yt)) error("sum(plen) != ncol(Yt)");
    if (paths) {
        if (LENGTH(ptype) != np) error("length(ptype) != npieces");
        for (int j = 0; j < np; j++)
            if (pt[j] < 1 || pt[j] > P) error("ptype out of range");
    }

    SEXP score = PROTECT(paths ? allocVector(REALSXP, np)
                               : allocMatrix(REALSXP, P, np));
    SEXP path = PROTECT(paths ? allocVector(INTSXP, (R_xlen_t) tot) : R_NilValue);
    double *sc = REAL(score);
    int *pa = paths ? INTEGER(path) : NULL;

#ifdef _OPENMP
#pragma omp parallel num_threads(nth)
#endif
    {
        double *ll = (double *) malloc((size_t)Tmax * S * sizeof(double));
        double *dl = (double *) malloc((size_t)2 * S * sizeof(double));
        int *bp = paths ? (int *) malloc((size_t)Tmax * S * sizeof(int)) : NULL;
        if (!ll || !dl || (paths && !bp)) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
            fail = 1;
        } else {
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 4)
#endif
            for (int j = 0; j < np; j++) {
                int T = len[j];
                emis_log(Y + start[j] * d, T, d, th, S, inv2e, c0, ll);
                if (paths) {
                    int p = pt[j] - 1;
                    sc[j] = viterbi(ll, T, S, ls + (size_t)p * S,
                                    lA + (size_t)p * S * S, dl, bp,
                                    pa + start[j]);
                } else {
                    for (int p = 0; p < P; p++)
                        sc[(size_t)j * P + p] =
                            viterbi(ll, T, S, ls + (size_t)p * S,
                                    lA + (size_t)p * S * S, dl, NULL, NULL);
                }
            }
        }
        free(ll); free(dl); free(bp);
    }
    if (fail) { UNPROTECT(2); error("out of memory in C_clip_viterbi"); }
    if (!paths) { UNPROTECT(2); return score; }
    const char *nms[] = {"path", "score", ""};
    SEXP ans = PROTECT(mkNamed(VECSXP, nms));
    SET_VECTOR_ELT(ans, 0, path);
    SET_VECTOR_ELT(ans, 1, score);
    UNPROTECT(3);
    return ans;
}
