#include <R.h>
#include <Rmath.h>
#include <R_ext/Linpack.h>

#include <math.h>
#include <string.h>

#define BENCH_TOLERANCE 1.0e-200

static void fold_order(const int *folds, int n, int *order, int *starts,
                       int *group_count)
{
    int *counts = (int *) R_alloc(n + 1, sizeof(int));
    int *next = (int *) R_alloc(n + 1, sizeof(int));
    int f, i, position = 0;

    memset(counts, 0, (n + 1) * sizeof(int));
    for (i = 0; i < n; i++) {
        if (folds[i] < 1 || folds[i] > n)
            error("Benchmark fold labels must be between 1 and n.");
        counts[folds[i]]++;
    }
    *group_count = 0;
    for (f = 1; f <= n; f++) {
        if (counts[f] > 0) {
            starts[(*group_count)++] = position;
            next[f] = position;
            position += counts[f];
        }
    }
    starts[*group_count] = position;
    for (i = 0; i < n; i++)
        order[next[folds[i]]++] = i;
}

static void add_pair(double *s, double *t, int degree, double u,
                     double weighted_kernel, double y)
{
    int k, l, p = degree + 1;
    for (k = 0; k <= degree; k++) {
        t[k] += y * weighted_kernel * R_pow_di(u, k);
        for (l = k; l <= degree; l++)
            s[l * p + k] += weighted_kernel * R_pow_di(u, k + l);
    }
}

static void solve_one(double *s, double *t, int degree, double h, double x,
                      int i, int n, double *den, double *beta)
{
    int k, info = 0, p = degree + 1, factorial = 1;
    double rcond = BENCH_TOLERANCE + 1, z[10], scale = h;
    dpoco_(s, &p, &p, &rcond, z, &info);
    if (fabs(rcond) < BENCH_TOLERANCE || info != 0) {
        warning("Bad conditioning at %f.\n", x);
        for (k = 0; k <= degree; k++)
            beta[k * n + i] = NA_REAL;
        den[i] = NA_REAL;
        return;
    }
    dposl_(s, &p, &p, t);
    beta[i] = t[0];
    for (k = 1; k <= degree; k++) {
        factorial *= k;
        beta[k * n + i] = t[k] * factorial / scale;
        scale *= h;
    }
}

static double gaussian(double u)
{
    return exp(-u * u / 2) / sqrt(2 * M_PI);
}

void cv_grouped(double *x, double *y, double *weights, int *n, double *h,
                int *degree, int *folds, double *den, double *beta,
                double *score)
{
    int i, f, a, b, j, groups;
    int *order = (int *) R_alloc(*n, sizeof(int));
    int *starts = (int *) R_alloc(*n + 1, sizeof(int));
    double s[100], t[10], u;

    fold_order(folds, *n, order, starts, &groups);
    for (f = 0; f < groups; f++) {
        for (a = starts[f]; a < starts[f + 1]; a++) {
            i = order[a];
            memset(s, 0, sizeof(s));
            memset(t, 0, sizeof(t));
            for (int g = 0; g < groups; g++) {
                if (g == f) continue;
                for (b = starts[g]; b < starts[g + 1]; b++) {
                    j = order[b];
                    u = (x[j] - x[i]) / *h;
                    add_pair(s, t, *degree, u,
                             weights[j] * gaussian(u), y[j]);
                }
            }
            solve_one(s, t, *degree, *h, x[i], i, *n, den, beta);
        }
    }
    *score = 0;
    for (i = 0; i < *n; i++)
        *score += (y[i] - beta[i]) * (y[i] - beta[i]) * weights[i];
    *score /= *n;
}

void cv_pairwise(double *x, double *y, double *weights, int *n, double *h,
                 int *degree, int *folds, double *den, double *beta,
                 double *score)
{
    int f, g, a, b, i, j, groups, p = *degree + 1;
    int *order = (int *) R_alloc(*n, sizeof(int));
    int *starts = (int *) R_alloc(*n + 1, sizeof(int));
    double *s = (double *) R_alloc((size_t) *n * p * p, sizeof(double));
    double *t = (double *) R_alloc((size_t) *n * p, sizeof(double));
    double u, kernel;

    memset(s, 0, (size_t) *n * p * p * sizeof(double));
    memset(t, 0, (size_t) *n * p * sizeof(double));
    fold_order(folds, *n, order, starts, &groups);
    for (f = 0; f < groups; f++) {
        for (g = f + 1; g < groups; g++) {
            for (a = starts[f]; a < starts[f + 1]; a++) {
                i = order[a];
                for (b = starts[g]; b < starts[g + 1]; b++) {
                    j = order[b];
                    u = (x[j] - x[i]) / *h;
                    kernel = gaussian(u);
                    add_pair(s + i * p * p, t + i * p, *degree, u,
                             weights[j] * kernel, y[j]);
                    add_pair(s + j * p * p, t + j * p, *degree, -u,
                             weights[i] * kernel, y[i]);
                }
            }
        }
    }
    for (i = 0; i < *n; i++)
        solve_one(s + i * p * p, t + i * p, *degree, *h,
                  x[i], i, *n, den, beta);
    *score = 0;
    for (i = 0; i < *n; i++)
        *score += (y[i] - beta[i]) * (y[i] - beta[i]) * weights[i];
    *score /= *n;
}
