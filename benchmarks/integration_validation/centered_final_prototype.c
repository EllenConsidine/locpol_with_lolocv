#include "centered_cv_prototype.c"

/* Preserve the candidate solver; calculate its degree-1 determinant separately. */
void centered_final(double *x, double *y, double *weight, int *n, double *h,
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
                                 *h, 0, cache, beta0 + i, beta1 + i);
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
