#ifndef CTOOLS_INVSYM_H
#define CTOOLS_INVSYM_H

#include <string.h>
#include "stplugin.h"

/* Allocation-free symmetric sweep shared with rolling least squares.
 * A is a read-only symmetric K by K matrix, W a separate K by K workspace
 * and inv the K by K result (it may equal W). swept holds K integers,
 * zeroed by the caller before each use. If in_order
 * is zero pivot on the largest remaining diagonal, otherwise use column
 * order. direct_division matches Mata's division order when the rounded
 * inverse enters another calculation. Existing estimators multiply by the
 * reciprocal. A column whose remaining diagonal is below tol times its
 * original one is dependent. The return value is the rank. */
static inline ST_int ctools_invsym_sweep_tol(const ST_double *A, ST_int K, ST_double *W,
                                             ST_double *inv, ST_int *swept, int in_order,
                                             int direct_division, ST_double tol)
{
    ST_int i, j;
    /* 0 = not yet pivoted, 1 = swept, 2 = dependent (zeroed) */
    memcpy(W, A, (size_t)K * K * sizeof(ST_double));

    ST_int rank = 0;
    for (;;)
    {
        /* Largest remaining diagonal among the columns not yet pivoted */
        ST_int p = -1;
        for (i = 0; i < K; i++)
        {
            if (!swept[i] && (p < 0 || W[(size_t)i * K + i] > W[(size_t)p * K + p]))
                p = i;
            if (in_order && p >= 0)
                break;
        }
        if (p < 0)
            break;

        ST_double d = W[(size_t)p * K + p];
        ST_double d0 = A[(size_t)p * K + p];
        if (!(d > 0.0) || !(d0 > 0.0) || d < tol * d0 || d < 1e-19)
        {
            swept[p] = 2;
            continue;
        }

        /* Sweep on column/row p (Gauss-Jordan pivot for symmetric matrix). */
        ST_double inv_d = 1.0 / W[(size_t)p * K + p];

        /* Update off-diagonal block: W[i,j] -= W[i,p] * W[p,j] / d
         * W[.,p] and W[p,.] are read-only during this loop (only W[i!=p, j!=p] written),
         * so we precompute scaled pivot column to avoid repeated division. */
        for (i = 0; i < K; i++)
        {
            if (i == p)
                continue;
            const ST_double w = W[(size_t)p * K + i];
            const ST_double wip = direct_division ? w / d : w * inv_d;
            for (j = i; j < K; j++)
            {
                if (j == p)
                    continue;
                W[(size_t)j * K + i] -= wip * W[(size_t)j * K + p];
                if (i != j)
                    W[(size_t)i * K + j] = W[(size_t)j * K + i];
            }
        }

        /* Update pivot row/col: W[i,p] /= d, W[p,i] /= d */
        for (i = 0; i < K; i++)
        {
            if (i != p)
            {
                if (direct_division)
                {
                    W[(size_t)p * K + i] /= d;
                    W[(size_t)i * K + p] /= d;
                }
                else
                {
                    W[(size_t)p * K + i] *= inv_d;
                    W[(size_t)i * K + p] *= inv_d;
                }
            }
        }

        /* Pivot diagonal: the symmetric sweep keeps the swept block as
         * -inverse (the later updates use W[p,p] with that sign), so the
         * result is negated below. */
        W[(size_t)p * K + p] = -inv_d;
        swept[p] = 1;
        rank++;
    }

    /* Swept positions have -W (the inverse of the swept
     * submatrix, as invsym gives), zero out dependent columns */
    for (i = 0; i < K; i++)
    {
        for (j = 0; j < K; j++)
        {
            if (swept[i] == 1 && swept[j] == 1)
            {
                inv[(size_t)j * K + i] = -W[(size_t)j * K + i];
            }
            else
            {
                inv[(size_t)j * K + i] = 0.0;
            }
        }
    }

    return rank;
}

/* The sweep with invsym()'s tolerance */
static inline ST_int ctools_invsym_sweep_work(const ST_double *A, ST_int K, ST_double *W,
                                              ST_double *inv, ST_int *swept, int in_order,
                                              int direct_division)
{
    return ctools_invsym_sweep_tol(A, K, W, inv, swept, in_order, direct_division, 1e-9);
}

#endif
