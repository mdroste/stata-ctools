/*
    civreghdfe_matrix.c
    Matrix operations for IV regression

    Helper functions for matrix multiplication, decomposition,
    eigenvalue computation, and linear algebra operations.

    OPTIMIZED: Uses ctools_dot_unrolled for K-way unrolled dot products,
    OpenMP parallelization, and restrict pointers for better performance.
*/

#include <stdlib.h>
#include <string.h>
#include <math.h>

#include "civreghdfe_matrix.h"
#include "../ctools_config.h"
#include "../ctools_ols.h"

/*
    HAC Kernel weight functions

    Kernel weights for HAC (Newey-West style) estimators.
    bw = bandwidth parameter
    j = lag index

    Kernels are classified as:
    - "lag" windows (Bartlett, Parzen, Truncated, Tukey-Hanning,
      Tukey-Hamming): truncated at bw
    - "spectral" windows (Quadratic Spectral, Daniell, Tent): weights
      computed for all lags

    The weights are those ivreg2 applies (verified against its e(S)); the
    Tent window is ivreg2's 2(1 - cos(j x))/x^2 with x = j/bw, which is not
    bounded by 1 and can leave S indefinite, as in ivreg2.
*/
ST_double civreghdfe_kernel_weight(ST_int kernel_type, ST_int j, ST_double bw)
{
    if (j == 0) return 1.0;
    if (bw <= 0) return 0.0;

    /* karg = tau / bw, following ivreg2's m_calckw() */
    ST_double x = (ST_double)j / bw;

    switch (kernel_type) {
        case 1:  /* Bartlett / Newey-West - lag window, truncate at bw */
            /* kw = 1 - karg */
            if (j > bw) return 0.0;
            return 1.0 - x;

        case 2:  /* Parzen - lag window, truncate at bw */
            if (j > bw) return 0.0;
            if (x <= 0.5) {
                return 1.0 - 6.0 * x * x + 6.0 * x * x * x;
            } else {
                ST_double t = 1.0 - x;
                return 2.0 * t * t * t;
            }

        case 3:  /* Quadratic Spectral - spectral window, no truncation */
            /* kw = 25/(12*pi^2*karg^2) * (sin(6*pi*karg/5)/(6*pi*karg/5) - cos(6*pi*karg/5)) */
            {
                ST_double pi = 3.14159265358979323846;
                ST_double z = 6.0 * pi * x / 5.0;
                if (fabs(z) < 1e-10) return 1.0;
                return 25.0 / (12.0 * pi * pi * x * x) *
                       (sin(z) / z - cos(z));
            }

        case 4:  /* Truncated - lag window, truncate at bw */
            if (j > bw) return 0.0;
            return 1.0;

        case 5:  /* Tukey-Hanning - lag window, truncate at bw */
            if (j > bw) return 0.0;
            {
                ST_double pi = 3.14159265358979323846;
                return 0.5 + 0.5 * cos(pi * x);
            }

        case 6:  /* Tukey-Hamming - lag window, truncate at bw */
            if (j > bw) return 0.0;
            {
                ST_double pi = 3.14159265358979323846;
                return 0.54 + 0.46 * cos(pi * x);
            }

        case 7:  /* Daniell - spectral window */
            {
                ST_double pi = 3.14159265358979323846;
                return sin(pi * x) / (pi * x);
            }

        case 8:  /* Tent - spectral window */
            return 2.0 * (1.0 - cos((ST_double)j * x)) / (x * x);

        default:
            return 0.0;
    }
}

/*
    Cyclic Jacobi on the symmetric K x K matrix D (column-major, overwritten
    with its eigenvalues on the diagonal); eigenvectors accumulate in the
    columns of V when V is not NULL. Each rotation zeroes its pair exactly and
    negligible pairs are set to zero, so a sweep without a rotation means
    convergence. Returns 0, or 1 if 60 sweeps did not converge (or the matrix
    is not finite). A cap on the total number of rotations, as in the former
    classical Jacobi, stops early for K >= 8 and gives wrong LIML lambdas.
*/
static int civ_cyclic_jacobi(ST_double *D, ST_int K, ST_double *V)
{
    if (V) {
        memset(V, 0, (size_t)K * K * sizeof(ST_double));
        for (ST_int i = 0; i < K; i++) V[(size_t)i * K + i] = 1.0;
    }
    for (ST_int i = 0; i < K * K; i++) {
        if (!isfinite(D[i])) return 1;
    }
    for (ST_int sweep = 0; sweep < 60; sweep++) {
        int rotated = 0;
        for (ST_int p = 0; p < K - 1; p++) {
            for (ST_int q = p + 1; q < K; q++) {
                ST_double apq = D[(size_t)q * K + p];
                if (apq == 0.0) continue;
                ST_double app = D[(size_t)p * K + p], aqq = D[(size_t)q * K + q];
                ST_double g = 100.0 * fabs(apq);
                if (fabs(app) + g == fabs(app) && fabs(aqq) + g == fabs(aqq)) {
                    D[(size_t)q * K + p] = D[(size_t)p * K + q] = 0.0;
                    continue;
                }
                rotated = 1;
                ST_double theta = (aqq - app) / (2.0 * apq);
                ST_double t = (theta >= 0.0 ? 1.0 : -1.0) /
                              (fabs(theta) + sqrt(theta * theta + 1.0));
                ST_double c = 1.0 / sqrt(t * t + 1.0), s = t * c;
                for (ST_int k = 0; k < K; k++) {
                    if (k == p || k == q) continue;
                    ST_double dkp = D[(size_t)p * K + k], dkq = D[(size_t)q * K + k];
                    ST_double np = c * dkp - s * dkq, nq = s * dkp + c * dkq;
                    D[(size_t)p * K + k] = D[(size_t)k * K + p] = np;
                    D[(size_t)q * K + k] = D[(size_t)k * K + q] = nq;
                }
                D[(size_t)p * K + p] = app - t * apq;
                D[(size_t)q * K + q] = aqq + t * apq;
                D[(size_t)q * K + p] = D[(size_t)p * K + q] = 0.0;
                if (V) {
                    for (ST_int k = 0; k < K; k++) {
                        ST_double vkp = V[(size_t)p * K + k], vkq = V[(size_t)q * K + k];
                        V[(size_t)p * K + k] = c * vkp - s * vkq;
                        V[(size_t)q * K + k] = s * vkp + c * vkq;
                    }
                }
            }
        }
        if (!rotated) return 0;
    }
    return 1;
}

/*
    Eigenvalues of a symmetric matrix (ascending in eigenvalues when given);
    returns the minimum, or NaN on allocation failure or non-convergence.
*/
ST_double civreghdfe_jacobi_eigenvalues(const ST_double *A, ST_int K, ST_double *eigenvalues)
{
    ST_int i;
    ST_double *D = (K > 0) ? (ST_double *)malloc((size_t)K * K * sizeof(ST_double)) : NULL;
    if (D) memcpy(D, A, (size_t)K * K * sizeof(ST_double));
    if (!D || civ_cyclic_jacobi(D, K, NULL) != 0) {
        /* NaN, never 1, which would pass as LIML's lambda (2SLS) */
        if (eigenvalues) {
            for (i = 0; i < K; i++) eigenvalues[i] = NAN;
        }
        free(D);
        return NAN;
    }

    /* Extract eigenvalues (diagonal elements) */
    ST_double min_eval = D[0];
    if (eigenvalues) {
        for (i = 0; i < K; i++) {
            eigenvalues[i] = D[i * K + i];
        }
        /* Sort eigenvalues in ascending order (simple exchange sort for small K) */
        for (i = 0; i < K - 1; i++) {
            for (ST_int j = i + 1; j < K; j++) {
                if (eigenvalues[j] < eigenvalues[i]) {
                    ST_double tmp = eigenvalues[i];
                    eigenvalues[i] = eigenvalues[j];
                    eigenvalues[j] = tmp;
                }
            }
        }
        min_eval = eigenvalues[0];
    } else {
        for (i = 1; i < K; i++) {
            if (D[i * K + i] < min_eval) {
                min_eval = D[i * K + i];
            }
        }
    }

    free(D);
    return min_eval;
}

/*
    Returns just the minimum eigenvalue of a symmetric matrix.
*/
static ST_double civreghdfe_jacobi_min_eigenvalue(const ST_double *A, ST_int K)
{
    return civreghdfe_jacobi_eigenvalues(A, K, NULL);
}

/*
    Compute matrix square root inverse: M^(-1/2)
    Returns 0, -1 if M is not positive definite, -2 on allocation failure or
    non-convergence of the eigen-decomposition.
*/
ST_int civreghdfe_matpowersym_neg_half(const ST_double *M, ST_int K, ST_double *Minv_sqrt)
{
    ST_int i, j;

    /* Work matrices */
    ST_double *D = (ST_double *)malloc((size_t)K * K * sizeof(ST_double));
    ST_double *V = (ST_double *)malloc((size_t)K * K * sizeof(ST_double));

    if (!D || !V) {
        free(D); free(V);
        return -2;  /* Allocation failure */
    }

    memcpy(D, M, (size_t)K * K * sizeof(ST_double));

    /* Diagonalize D, accumulate eigenvectors in V */
    if (civ_cyclic_jacobi(D, K, V) != 0) {
        free(D); free(V);
        return -2;  /* Not converged */
    }

    /* Compute V * diag(1/sqrt(eigenvalues)) * V' */
    ST_double *VD = (ST_double *)malloc((size_t)K * K * sizeof(ST_double));
    if (!VD) {
        free(D); free(V);
        return -2;  /* Allocation failure */
    }
    for (j = 0; j < K; j++) {
        ST_double eval = D[j * K + j];
        if (eval <= 0) {
            free(D); free(V); free(VD);
            return -1;  /* Not positive definite */
        }
        ST_double inv_sqrt_eval = 1.0 / sqrt(eval);
        for (i = 0; i < K; i++) {
            VD[j * K + i] = V[j * K + i] * inv_sqrt_eval;
        }
    }

    /* Compute VD * V' */
    for (i = 0; i < K; i++) {
        for (j = 0; j < K; j++) {
            ST_double sum = 0.0;
            for (ST_int k = 0; k < K; k++) {
                sum += VD[k * K + i] * V[k * K + j];
            }
            Minv_sqrt[j * K + i] = sum;
        }
    }

    free(D);
    free(V);
    free(VD);
    return 0;
}

/*
    Compute LIML lambda (minimum eigenvalue for k-class)
*/
ST_double civreghdfe_compute_liml_lambda(
    const ST_double *y,
    const ST_double *X_endog,
    const ST_double *X_exog,
    const ST_double *Z,
    const ST_double *weights,
    ST_int weight_type,
    ST_int N,
    ST_int K_exog,
    ST_int K_endog,
    ST_int K_iv)
{
    ST_int K_Y = 1 + K_endog;
    ST_int i, j;
    int use_weights = (weights != NULL && weight_type != 0);

    /* Initialize pointers to NULL for safe cleanup */
    ST_double *Y = NULL, *ZtZ = NULL, *ZtZ_inv = NULL, *ZtZ_L = NULL;
    ST_double *ZtY = NULL, *YtY = NULL, *ZtZ_inv_ZtY = NULL;
    ST_double *QWW = NULL, *ZtY_t_ZtZ_inv_ZtY = NULL;

    /* Allocate Y = [y, X_endog] */
    Y = (ST_double *)malloc((size_t)N * K_Y * sizeof(ST_double));
    if (!Y) return NAN;
    memcpy(Y, y, (size_t)N * sizeof(ST_double));
    if (K_endog > 0) {
        memcpy(Y + N, X_endog, (size_t)N * K_endog * sizeof(ST_double));
    }

    /* Compute Z'Z and its inverse */
    ZtZ = (ST_double *)calloc((size_t)K_iv * K_iv, sizeof(ST_double));
    ZtZ_inv = (ST_double *)calloc((size_t)K_iv * K_iv, sizeof(ST_double));
    if (!ZtZ || !ZtZ_inv) {
        free(Y); free(ZtZ); free(ZtZ_inv);
        return NAN;
    }
    if (use_weights)
        ctools_matmul_atdb(Z, Z, weights, N, K_iv, K_iv, ZtZ);
    else
        ctools_matmul_ata(Z, N, K_iv, ZtZ);

    /* Invert Z'Z using Cholesky */
    ZtZ_L = (ST_double *)malloc((size_t)K_iv * K_iv * sizeof(ST_double));
    if (!ZtZ_L) {
        free(Y); free(ZtZ); free(ZtZ_inv);
        return NAN;
    }
    memcpy(ZtZ_L, ZtZ, (size_t)K_iv * K_iv * sizeof(ST_double));
    if (ctools_cholesky(ZtZ_L, K_iv) != 0) {
        free(Y); free(ZtZ); free(ZtZ_inv); free(ZtZ_L);
        return -1.0;
    }
    ST_int inverse_rc = ctools_invert_from_cholesky(ZtZ_L, K_iv, ZtZ_inv);
    free(ZtZ_L);
    ZtZ_L = NULL;
    if (inverse_rc != 0) {
        free(Y); free(ZtZ); free(ZtZ_inv);
        return NAN;
    }

    /* Compute Z'Y */
    ZtY = (ST_double *)calloc((size_t)K_iv * K_Y, sizeof(ST_double));
    if (!ZtY) {
        free(Y); free(ZtZ); free(ZtZ_inv);
        return NAN;
    }
    if (use_weights)
        ctools_matmul_atdb(Z, Y, weights, N, K_iv, K_Y, ZtY);
    else
        ctools_matmul_atb(Z, Y, N, K_iv, K_Y, ZtY);

    /* Compute Y'Y */
    YtY = (ST_double *)calloc((size_t)K_Y * K_Y, sizeof(ST_double));
    if (!YtY) {
        free(Y); free(ZtZ); free(ZtZ_inv); free(ZtY);
        return NAN;
    }
    if (use_weights)
        ctools_matmul_atdb(Y, Y, weights, N, K_Y, K_Y, YtY);
    else
        ctools_matmul_atb(Y, Y, N, K_Y, K_Y, YtY);

    /* Compute (Z'Z)^-1 * Z'Y */
    ZtZ_inv_ZtY = (ST_double *)calloc((size_t)K_iv * K_Y, sizeof(ST_double));
    if (!ZtZ_inv_ZtY) {
        free(Y); free(ZtZ); free(ZtZ_inv); free(ZtY); free(YtY);
        return NAN;
    }
    ctools_matmul_ab(ZtZ_inv, ZtY, K_iv, K_iv, K_Y, ZtZ_inv_ZtY);

    /* Compute QWW = Y'Y - (Z'Y)'(Z'Z)^-1(Z'Y) = Y'M_Z Y */
    QWW = (ST_double *)calloc((size_t)K_Y * K_Y, sizeof(ST_double));
    ZtY_t_ZtZ_inv_ZtY = (ST_double *)calloc((size_t)K_Y * K_Y, sizeof(ST_double));
    if (!QWW || !ZtY_t_ZtZ_inv_ZtY) {
        free(Y); free(ZtZ); free(ZtZ_inv); free(ZtY); free(YtY);
        free(ZtZ_inv_ZtY); free(QWW); free(ZtY_t_ZtZ_inv_ZtY);
        return NAN;
    }

    for (i = 0; i < K_Y; i++) {
        for (j = 0; j < K_Y; j++) {
            ST_double sum = 0.0;
            for (ST_int k = 0; k < K_iv; k++) {
                sum += ZtY[i * K_iv + k] * ZtZ_inv_ZtY[j * K_iv + k];
            }
            ZtY_t_ZtZ_inv_ZtY[j * K_Y + i] = sum;
        }
    }

    for (i = 0; i < K_Y * K_Y; i++) {
        QWW[i] = YtY[i] - ZtY_t_ZtZ_inv_ZtY[i];
    }

    /* Compute QWW1 = Y'M_{X_exog} Y */
    ST_double *QWW1 = (ST_double *)calloc((size_t)K_Y * K_Y, sizeof(ST_double));
    if (!QWW1) {
        free(Y); free(ZtZ); free(ZtZ_inv); free(ZtY); free(YtY);
        free(ZtZ_inv_ZtY); free(QWW); free(ZtY_t_ZtZ_inv_ZtY);
        return NAN;
    }

    if (K_exog > 0) {
        ST_double *Z2tZ2 = (ST_double *)calloc((size_t)K_exog * K_exog, sizeof(ST_double));
        ST_double *Z2tZ2_inv = (ST_double *)calloc((size_t)K_exog * K_exog, sizeof(ST_double));
        ST_double *Z2tZ2_L = (ST_double *)malloc((size_t)K_exog * K_exog * sizeof(ST_double));
        if (!Z2tZ2 || !Z2tZ2_inv || !Z2tZ2_L) {
            free(Y); free(ZtZ); free(ZtZ_inv); free(ZtY); free(YtY);
            free(ZtZ_inv_ZtY); free(QWW); free(ZtY_t_ZtZ_inv_ZtY); free(QWW1);
            free(Z2tZ2); free(Z2tZ2_inv); free(Z2tZ2_L);
            return NAN;
        }
        if (use_weights)
            ctools_matmul_atdb(X_exog, X_exog, weights, N, K_exog, K_exog, Z2tZ2);
        else
            ctools_matmul_atb(X_exog, X_exog, N, K_exog, K_exog, Z2tZ2);

        memcpy(Z2tZ2_L, Z2tZ2, (size_t)K_exog * K_exog * sizeof(ST_double));
        if (ctools_cholesky(Z2tZ2_L, K_exog) != 0) {
            free(Y); free(ZtZ); free(ZtZ_inv); free(ZtY); free(YtY);
            free(ZtZ_inv_ZtY); free(QWW); free(ZtY_t_ZtZ_inv_ZtY); free(QWW1);
            free(Z2tZ2); free(Z2tZ2_inv); free(Z2tZ2_L);
            return -1.0;
        }
        ST_int inverse2_rc = ctools_invert_from_cholesky(Z2tZ2_L, K_exog, Z2tZ2_inv);
        free(Z2tZ2_L);
        if (inverse2_rc != 0) {
            free(Y); free(ZtZ); free(ZtZ_inv); free(ZtY); free(YtY);
            free(ZtZ_inv_ZtY); free(QWW); free(ZtY_t_ZtZ_inv_ZtY); free(QWW1);
            free(Z2tZ2); free(Z2tZ2_inv);
            return NAN;
        }

        ST_double *Z2tY = (ST_double *)calloc((size_t)K_exog * K_Y, sizeof(ST_double));
        ST_double *Z2tZ2_inv_Z2tY = (ST_double *)calloc((size_t)K_exog * K_Y, sizeof(ST_double));
        ST_double *Z2tY_t_Z2tZ2_inv_Z2tY = (ST_double *)calloc((size_t)K_Y * K_Y, sizeof(ST_double));
        if (!Z2tY || !Z2tZ2_inv_Z2tY || !Z2tY_t_Z2tZ2_inv_Z2tY) {
            free(Y); free(ZtZ); free(ZtZ_inv); free(ZtY); free(YtY);
            free(ZtZ_inv_ZtY); free(QWW); free(ZtY_t_ZtZ_inv_ZtY); free(QWW1);
            free(Z2tZ2); free(Z2tZ2_inv);
            free(Z2tY); free(Z2tZ2_inv_Z2tY); free(Z2tY_t_Z2tZ2_inv_Z2tY);
            return NAN;
        }
        if (use_weights)
            ctools_matmul_atdb(X_exog, Y, weights, N, K_exog, K_Y, Z2tY);
        else
            ctools_matmul_atb(X_exog, Y, N, K_exog, K_Y, Z2tY);
        ctools_matmul_ab(Z2tZ2_inv, Z2tY, K_exog, K_exog, K_Y, Z2tZ2_inv_Z2tY);

        for (i = 0; i < K_Y; i++) {
            for (j = 0; j < K_Y; j++) {
                ST_double sum = 0.0;
                for (ST_int k = 0; k < K_exog; k++) {
                    sum += Z2tY[i * K_exog + k] * Z2tZ2_inv_Z2tY[j * K_exog + k];
                }
                Z2tY_t_Z2tZ2_inv_Z2tY[j * K_Y + i] = sum;
            }
        }

        for (i = 0; i < K_Y * K_Y; i++) {
            QWW1[i] = YtY[i] - Z2tY_t_Z2tZ2_inv_Z2tY[i];
        }

        free(Z2tZ2); free(Z2tZ2_inv); free(Z2tY);
        free(Z2tZ2_inv_Z2tY); free(Z2tY_t_Z2tZ2_inv_Z2tY);
    }
    else {
        memcpy(QWW1, YtY, (size_t)K_Y * K_Y * sizeof(ST_double));
    }

    /* lambda, the smallest root of |QWW1 - lambda QWW| = 0, does not depend
     * on the units of y and X_endog: QWW and QWW1 are equilibrated by
     * D = diag(QWW)^(-1/2) first, so the absolute Jacobi tolerances act on
     * unit-scale matrices (the cross products scale with the data). A QWW
     * that is not positive definite has no LIML root (returned as -1). */
    for (i = 0; i < K_Y; i++) {
        if (!(QWW[i * K_Y + i] > 0.0)) {
            free(Y); free(ZtZ); free(ZtZ_inv); free(ZtY); free(YtY);
            free(ZtZ_inv_ZtY); free(QWW); free(ZtY_t_ZtZ_inv_ZtY); free(QWW1);
            return -1.0;
        }
    }
    {
        ST_double *dscale = (ST_double *)malloc((size_t)K_Y * sizeof(ST_double));
        if (!dscale) {
            free(Y); free(ZtZ); free(ZtZ_inv); free(ZtY); free(YtY);
            free(ZtZ_inv_ZtY); free(QWW); free(ZtY_t_ZtZ_inv_ZtY); free(QWW1);
            return NAN;
        }
        for (i = 0; i < K_Y; i++) dscale[i] = 1.0 / sqrt(QWW[i * K_Y + i]);
        for (j = 0; j < K_Y; j++) {
            for (i = 0; i < K_Y; i++) {
                QWW[j * K_Y + i] *= dscale[i] * dscale[j];
                QWW1[j * K_Y + i] *= dscale[i] * dscale[j];
            }
        }
        free(dscale);
    }

    /* Compute lambda = min eigenvalue of QWW^(-1/2) * QWW1 * QWW^(-1/2) */
    ST_double *QWW_inv_sqrt = (ST_double *)calloc((size_t)K_Y * K_Y, sizeof(ST_double));
    ST_double *temp1 = (ST_double *)calloc((size_t)K_Y * K_Y, sizeof(ST_double));
    ST_double *M_for_eigen = (ST_double *)calloc((size_t)K_Y * K_Y, sizeof(ST_double));
    if (!QWW_inv_sqrt || !temp1 || !M_for_eigen) {
        free(Y); free(ZtZ); free(ZtZ_inv); free(ZtY); free(YtY);
        free(ZtZ_inv_ZtY); free(QWW); free(ZtY_t_ZtZ_inv_ZtY);
        free(QWW1); free(QWW_inv_sqrt); free(temp1); free(M_for_eigen);
        return NAN;
    }

    ST_int pow_rc = civreghdfe_matpowersym_neg_half(QWW, K_Y, QWW_inv_sqrt);
    if (pow_rc != 0) {
        free(Y); free(ZtZ); free(ZtZ_inv); free(ZtY); free(YtY);
        free(ZtZ_inv_ZtY); free(QWW); free(ZtY_t_ZtZ_inv_ZtY);
        free(QWW1); free(QWW_inv_sqrt); free(temp1); free(M_for_eigen);
        return pow_rc == -2 ? NAN : -1.0;
    }

    ctools_matmul_ab(QWW_inv_sqrt, QWW1, K_Y, K_Y, K_Y, temp1);
    ctools_matmul_ab(temp1, QWW_inv_sqrt, K_Y, K_Y, K_Y, M_for_eigen);

    ST_double lambda = civreghdfe_jacobi_min_eigenvalue(M_for_eigen, K_Y);

    /* Cleanup */
    free(Y); free(ZtZ); free(ZtZ_inv); free(ZtY); free(YtY);
    free(ZtZ_inv_ZtY); free(QWW); free(ZtY_t_ZtZ_inv_ZtY);
    free(QWW1); free(QWW_inv_sqrt); free(temp1); free(M_for_eigen);

    return lambda;
}
