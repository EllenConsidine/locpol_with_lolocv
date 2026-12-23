#include <R.h>
#include <Rmath.h>
#include <math.h>

extern void looLocPolSmoother(double *, double *, double *, int *, double *, int *,
                              int *, int *, int *, double *, double *);

void looLocPolSmootherLegacy(double *x, double *y, double *weight, int *n,
                             double *h, int *deg, int *kernel, int *det,
                             double *den, double *beta)
{
    int i;
    int *fold = (int *)R_alloc(*n, sizeof(int));
    for (i = 0; i < *n; i++) fold[i] = i + 1;
    looLocPolSmoother(x, y, weight, n, h, deg, kernel, det, fold, den, beta);
}

/* Status: 1 no positive training weight, 2 zero kernel weights,
   3 zero weighted variance, 4 non-finite calculation. */
static int centered_fit(const double *x, const double *y, const double *weight,
                        const int *fold, int n, double x0, int target_fold,
                        int exclude_fold, double h, double *cache,
                        double *intercept, double *slope)
{
    int j, anchor = -1, positive = 0;
    double best = 0.0;
    long double sw = 0, sx = 0, sy = 0, variance = 0, covariance = 0;
    long double mean_x, mean_y, xref, yref, slope_u, intercept_ld;

    *intercept = *slope = NA_REAL;
    for (j = 0; j < n; j++) {
        double u, q;
        if ((exclude_fold && fold[j] == target_fold) || weight[j] <= 0) {
            cache[j] = 0;
            continue;
        }
        positive++;
        u = (x[j] - x0) / h;
        q = weight[j] * (exp(-u * u / 2) / sqrt(2 * M_PI));
        cache[j] = q;
        if (q > best) {
            best = q;
            anchor = j;
        }
    }
    if (!positive) return 1;
    if (anchor < 0) return 2;
    xref = x[anchor];
    yref = y[anchor];
    for (j = 0; j < n; j++) {
        long double q, dx, dy;
        if (cache[j] == 0) continue;
        if (!R_FINITE(cache[j])) return 4;
        q = cache[j];
        dx = ((long double)x[j] - xref) / h;
        dy = (long double)y[j] - yref;
        sw += q;
        sx += q * dx;
        sy += q * dy;
    }
    if (!isfinite(sw) || !isfinite(sx) || !isfinite(sy) || sw <= 0) return 4;
    mean_x = sx / sw;
    mean_y = sy / sw;
    for (j = 0; j < n; j++) {
        long double dx, dy;
        if (cache[j] == 0) continue;
        dx = ((long double)x[j] - xref) / h - mean_x;
        dy = (long double)y[j] - yref - mean_y;
        variance += (long double)cache[j] * dx * dx;
        covariance += (long double)cache[j] * dx * dy;
    }
    if (variance == 0) return 3;
    if (!isfinite(variance) || !isfinite(covariance) || variance < 0) return 4;
    slope_u = covariance / variance;
    intercept_ld = yref + mean_y +
        slope_u * (((long double)x0 - xref) / h - mean_x);
    *intercept = (double)intercept_ld;
    *slope = (double)(slope_u / h);
    if (!R_FINITE(*intercept) || !R_FINITE(*slope)) {
        *intercept = *slope = NA_REAL;
        return 4;
    }
    return 0;
}

void llkr_centered_cv(double *x, double *y, double *weight, int *fold, int *n,
                      double *h, double *beta0, double *beta1, int *status,
                      double *score)
{
    int i;
    double *cache = (double *)R_alloc(*n, sizeof(double));
    *score = 0;
    for (i = 0; i < *n; i++) {
        double residual;
        status[i] = centered_fit(x, y, weight, fold, *n, x[i], fold[i], 1,
                                 *h, cache, beta0 + i, beta1 + i);
        residual = y[i] - beta0[i];
        *score += residual * residual * weight[i];
    }
    *score /= *n;
}

void llkr_centered_final(double *x, double *y, double *weight, int *n, double *h,
                         double *xeval, int *neval, double *beta0, double *beta1,
                         double *det, int *status, int *det_status)
{
    int i, j;
    double *cache = (double *)R_alloc(*n, sizeof(double));
    for (i = 0; i < *neval; i++) {
        int anchor = -1;
        double best = 0;
        long double sw = 0, sx = 0, variance = 0, mean_x, xref, d;
        det[i] = NA_REAL;
        status[i] = centered_fit(x, y, weight, NULL, *n, xeval[i], 0, 0,
                                 *h, cache, beta0 + i, beta1 + i);
        det_status[i] = status[i];
        if (status[i] != 0) continue;
        for (j = 0; j < *n; j++)
            if (cache[j] > best) { best = cache[j]; anchor = j; }
        xref = x[anchor];
        for (j = 0; j < *n; j++) {
            long double dx;
            if (cache[j] == 0) continue;
            dx = ((long double)x[j] - xref) / *h;
            sw += (long double)cache[j];
            sx += (long double)cache[j] * dx;
        }
        mean_x = sx / sw;
        for (j = 0; j < *n; j++) {
            long double dx;
            if (cache[j] == 0) continue;
            dx = ((long double)x[j] - xref) / *h - mean_x;
            variance += (long double)cache[j] * dx * dx;
        }
        d = sw * variance;
        det[i] = (double)d;
        if (!isfinite(d) || d <= 0 || !R_FINITE(det[i]) || det[i] == 0) {
            det[i] = NA_REAL;
            det_status[i] = 4;
        } else {
            det_status[i] = 0;
        }
    }
}
