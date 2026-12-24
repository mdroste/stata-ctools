/* The binary-response engine's loops for FM_L lanes, included by
   binary_kernels.c after ctools_fastmath_kernels.inc (with FM_KERNELS_ONLY)
   once per lane width. A group of BIN_CHAINS rows takes BIN_V vectors, one
   chain per lane, so the chains and their results are the same for every
   width. */

#define BIN_V (BIN_CHAINS / FM_L)
#define BIN_LOAD(v, p) memcpy(&(v), (p), sizeof(v))
#define BIN_STORE(p, v) memcpy((p), &(v), sizeof(v))

/* One row's terms at its own-side predictor z: the log likelihood is
 * -ln(*larg) + *l for logit and ln(*larg) + *l for probit, *u is |dl/dxb|
 * and *h is -d2l/dxb2. Where *larg is 1 plus or minus something small, the
 * rounding error of that sum is in *l, so a likelihood near 0 keeps its
 * digits.
 *
 * logit, with e = exp(-|z|) and q = 1 / (1 + e): ln invlogit(z) is
 * -ln(1 + e), plus z when z < 0; the score's size is invlogit(-z). */
FMI void FM_N(bin_logit)(vd z, vd *larg, vd *l, vd *u, vd *h)
{
    vd az = FM_N(fm_abs)(z);
    vd e = FM_N(fm_exp)(-SEL(az > 708.0, SP(708.0), az));
    vd sum = 1.0 + e, q = 1.0 / sum, r = e * q;
    vl neg = z < 0.0;
    *larg = sum;
    *l = SEL(neg, z, SP(0.0)) - (e - (sum - 1.0));
    *u = SEL(neg, q, r);
    *h = r * q;
}

/* probit, with E = erfcx(|z| / sqrt(2)): for z < 0 normal(z) is
 * exp(-z^2/2) E / 2, so its log and the Mills ratio come from E alone,
 * however far the tail; for z >= 0 normal(z) is 1 - exp(-z^2/2) E / 2,
 * whose rounding error enters *l. */
FMI void FM_N(bin_probit)(vd z, vd *larg, vd *l, vd *u, vd *h)
{
    const double sqrt1_2 = 0.70710678118654752440, inv_sqrt2pi = 0.39894228040143267794;
    vd E = FM_N(fm_erfcx)(FM_N(fm_abs)(z) * sqrt1_2);
    vl neg = z < 0.0;
    vd zz = -0.5 * z * z;
    vd e = FM_N(fm_exp)(SEL(zz < -700.0, SP(-700.0), zz));
    vd tail = 0.5 * e * E, cdf = 1.0 - tail, err = (1.0 - cdf) - tail;
    vd arg = SEL(neg, 0.5 * E, cdf);
    vd mills = SEL(neg, SP(inv_sqrt2pi), inv_sqrt2pi * e) / arg;
    *larg = arg;
    *l = SEL(neg, zz, err);
    *u = mills;
    *h = mills * (mills + z);
}

/* (S, C) += x with the addition's exact error (Knuth's two-sum) */
#define BIN_ADD(S, C, x)                                                                           \
    do                                                                                             \
    {                                                                                              \
        vd x_ = (x), t_ = (S) + x_, b_ = t_ - (S);                                                 \
        (C) += ((S) - (t_ - b_)) + (x_ - b_);                                                      \
        (S) = t_;                                                                                  \
    } while (0)

/* Rows of a chain whose logs may be one log of their product */
#define BIN_LOGS 8
/* A product no nearer to 1 than this has lost at most some 2e-14 of its
 * log to the 8 roundings (typically 3e-15, before the batches average out);
 * nearer, when all 8 rows are predicted almost surely, the logs are taken
 * one by one, each to its last digits */
#define BIN_LOGS_NEAR 0.05

/* The sum of the logs of the count arguments a[..][v] with product P, each
 * lane's by the rule above (so the lanes do not affect each other) */
FMI vd FM_N(bin_logs)(int probit, vd P, vd (*a)[BIN_V], int v, int count)
{
    vl each = probit ? P > 1.0 - BIN_LOGS_NEAR : P < 1.0 + BIN_LOGS_NEAR;
    vd x = FM_N(fm_ln)(P);
    if (FM_N(fm_any)(each))
    {
        vd sum = SP(0.0);
        for (int k = 0; k < count; k++)
            sum += FM_N(fm_ln)(a[k][v]);
        x = SEL(each, sum, x);
    }
    return probit ? x : -x;
}

/* bin_k_rows() for one link. The logs of an unweighted chain are taken
 * BIN_LOGS rows at a time from their product where that keeps their digits
 * (bin_logs()). The arguments are between 1/2 and 2 except far in
 * probit's lower tail, where 1 / |z| is still far from underflow and
 * -z^2/2 carries the likelihood. */
FMI void FM_N(bin_rows_body)(int probit, ST_int n, const ST_double *xb, const ST_double *y,
                             const ST_double *w, ST_double *s, ST_double *h, ST_double ll[2],
                             bin_zrange *zr)
{
    const double bound = probit ? BIN_DETERMINED_PROBIT : BIN_DETERMINED_LOGIT;
    vd S[BIN_V], C[BIN_V], P[BIN_V], lo[BIN_V], hi[BIN_V], bad[BIN_V];
    vd args[BIN_LOGS][BIN_V];
    int pending = 0; /* groups of rows whose logs are still to be added */
    for (int v = 0; v < BIN_V; v++)
    {
        S[v] = C[v] = bad[v] = SP(0.0);
        P[v] = SP(1.0);
        lo[v] = SP(zr->lo);
        hi[v] = SP(zr->hi);
    }
    for (ST_int i = 0; i < n; i += BIN_CHAINS)
    {
        double tx[BIN_CHAINS], ty[BIN_CHAINS], tw[BIN_CHAINS], ts[BIN_CHAINS], th[BIN_CHAINS];
        const double *px = xb + i, *py = y + i, *pw = w ? w + i : NULL;
        double *ps = s ? s + i : NULL, *ph = s ? h + i : NULL;
        const int part = n - i < BIN_CHAINS;
        if (part)
        {
            /* the last rows, filled up with copies of the last at weight 0 */
            for (int j = 0; j < BIN_CHAINS; j++)
            {
                const ST_int r = i + j < n ? i + j : n - 1;
                tx[j] = xb[r];
                ty[j] = y[r];
                tw[j] = i + j < n ? (w ? w[r] : 1.0) : 0.0;
            }
            px = tx, py = ty, pw = tw;
            ps = s ? ts : NULL, ph = s ? th : NULL;
        }
        for (int v = 0; v < BIN_V; v++)
        {
            vd x, yy, ww = SP(1.0), larg, l, u, hh;
            BIN_LOAD(x, px + v * FM_L);
            BIN_LOAD(yy, py + v * FM_L);
            if (pw)
                BIN_LOAD(ww, pw + v * FM_L);
            vd sign = 2.0 * yy - 1.0, z = sign * x;
            if (probit)
                FM_N(bin_probit)(z, &larg, &l, &u, &hh);
            else
                FM_N(bin_logit)(z, &larg, &l, &u, &hh);
            vl det = z > bound;
            l = (vd)((vl)l & ~det);
            larg = SEL(det, SP(1.0), larg);
            lo[v] = SEL(z < lo[v], z, lo[v]);
            hi[v] = SEL(z > hi[v], z, hi[v]);
            bad[v] += x - x; /* 0, or NaN when x is not finite */
            if (pw)
            {
                vd lg = FM_N(fm_ln)(larg);
                BIN_ADD(S[v], C[v], ww * (l + (probit ? lg : -lg)));
            }
            else
            {
                args[pending][v] = larg;
                P[v] = P[v] * larg;
                BIN_ADD(S[v], C[v], l);
            }
            if (ps)
            {
                u = (vd)((vl)(sign * u) & ~det);
                hh = (vd)((vl)hh & ~det);
                if (pw)
                    u = ww * u, hh = ww * hh;
                BIN_STORE(ps + v * FM_L, u);
                BIN_STORE(ph + v * FM_L, hh);
            }
        }
        if (part && s)
            for (int j = 0; i + j < n; j++)
                s[i + j] = ts[j], h[i + j] = th[j];
        if (!pw && ++pending == BIN_LOGS)
        {
            for (int v = 0; v < BIN_V; v++)
            {
                BIN_ADD(S[v], C[v], FM_N(bin_logs)(probit, P[v], args, v, BIN_LOGS));
                P[v] = SP(1.0);
            }
            pending = 0;
        }
    }
    for (int v = 0; v < BIN_V; v++)
    {
        if (pending)
            BIN_ADD(S[v], C[v], FM_N(bin_logs)(probit, P[v], args, v, pending));
        S[v] += bad[v];
        for (int j = 0; j < FM_L; j++)
        {
            const double t = ll[0] + S[v][j], b = t - ll[0];
            ll[1] += ((ll[0] - (t - b)) + (S[v][j] - b)) + C[v][j];
            ll[0] = t;
            zr->lo = lo[v][j] < zr->lo ? lo[v][j] : zr->lo;
            zr->hi = hi[v][j] > zr->hi ? hi[v][j] : zr->hi;
        }
    }
}
static FM_ATTR void FM_N(bin_rows_logit)(ST_int n, const ST_double *xb, const ST_double *y,
                                         const ST_double *w, ST_double *s, ST_double *h,
                                         ST_double ll[2], bin_zrange *zr)
{
    FM_N(bin_rows_body)(0, n, xb, y, w, s, h, ll, zr);
}
static FM_ATTR void FM_N(bin_rows_probit)(ST_int n, const ST_double *xb, const ST_double *y,
                                          const ST_double *w, ST_double *s, ST_double *h,
                                          ST_double ll[2], bin_zrange *zr)
{
    FM_N(bin_rows_body)(1, n, xb, y, w, s, h, ll, zr);
}

static FM_ATTR void FM_N(bin_probit_value)(ST_double z, ST_double *lnphi, ST_double *mills)
{
    vd larg, l, u, h;
    FM_N(bin_probit)(SP(z), &larg, &l, &u, &h);
    l = l + FM_N(fm_ln)(larg);
    *lnphi = l[0];
    *mills = u[0];
}

/* bin_k_dots() with nl left columns (1 or 2) */
FMI void FM_N(bin_dots_body)(int nl, const ST_double *l0, const ST_double *l1,
                             const ST_double *const *r, ST_int n, ST_double *a, ST_double *b)
{
    vd s[4][BIN_V], t[4][BIN_V];
    for (int k = 0; k < 4; k++)
        for (int v = 0; v < BIN_V; v++)
            s[k][v] = t[k][v] = SP(0.0);
    ST_int i = 0;
    for (; i + BIN_CHAINS <= n; i += BIN_CHAINS)
        for (int v = 0; v < BIN_V; v++)
        {
            vd x0, x1 = SP(0.0), rk;
            BIN_LOAD(x0, l0 + i + v * FM_L);
            if (nl > 1)
                BIN_LOAD(x1, l1 + i + v * FM_L);
            for (int k = 0; k < 4; k++)
            {
                BIN_LOAD(rk, r[k] + i + v * FM_L);
                s[k][v] += x0 * rk;
                if (nl > 1)
                    t[k][v] += x1 * rk;
            }
        }
    for (int k = 0; k < 4; k++)
    {
        double e[BIN_CHAINS], f[BIN_CHAINS];
        for (int v = 0; v < BIN_V; v++)
        {
            BIN_STORE(e + v * FM_L, s[k][v]);
            BIN_STORE(f + v * FM_L, t[k][v]);
        }
        for (ST_int q = i; q < n; q++)
        {
            e[q - i] += l0[q] * r[k][q];
            if (nl > 1)
                f[q - i] += l1[q] * r[k][q];
        }
        a[k] = (e[0] + e[1]) + (e[2] + e[3]);
        if (nl > 1)
            b[k] = (f[0] + f[1]) + (f[2] + f[3]);
    }
}
static FM_ATTR void FM_N(bin_dots)(const ST_double *l0, const ST_double *l1,
                                   const ST_double *const *r, ST_int n, ST_double *a, ST_double *b)
{
    if (l1)
        FM_N(bin_dots_body)(2, l0, l1, r, n, a, b);
    else
        FM_N(bin_dots_body)(1, l0, NULL, r, n, a, b);
}

/* Two columns against four at a time; the left ones times h go to hx */
static FM_ATTR void FM_N(bin_syrk)(const ST_double *const *c, ST_int p, ST_int n,
                                   const ST_double *h, ST_double *hx, ST_double *acc)
{
    size_t at0 = 0; /* the packed row of column j starts here */
    for (ST_int j = 0; j < p; j += 2)
    {
        const int nl = p - j > 1 ? 2 : 1;
        const size_t at1 = at0 + (size_t)(p - j);
        const ST_double *l0 = c[j], *l1 = nl > 1 ? c[j + 1] : NULL;
        if (h)
        {
            for (ST_int i = 0; i < n; i++)
                hx[i] = h[i] * l0[i];
            for (ST_int i = 0; i < n && nl > 1; i++)
                hx[n + i] = h[i] * l1[i];
            l0 = hx;
            l1 = nl > 1 ? hx + n : NULL;
        }
        for (ST_int k = j; k < p; k += 4)
        {
            double a[4], b[4] = {0.0, 0.0, 0.0, 0.0};
            const int m = p - k < 4 ? (int)(p - k) : 4;
            FM_N(bin_dots)(l0, l1, c + k, n, a, b);
            for (int q = 0; q < m; q++)
            {
                acc[at0 + (size_t)(k - j) + q] += a[q];
                if (nl > 1 && k + q > j)
                    acc[at1 + (size_t)(k - j) + q - 1] += b[q];
            }
        }
        at0 = at1 + (size_t)(p - j - 1);
    }
}
static FM_ATTR void FM_N(bin_gemv)(const ST_double *const *c, ST_int p, ST_int n,
                                   const ST_double *s, ST_double *acc)
{
    for (ST_int k = 0; k < p; k += 4)
    {
        double a[4], b[4];
        const int m = p - k < 4 ? (int)(p - k) : 4;
        FM_N(bin_dots)(s, NULL, c + k, n, a, b);
        for (int q = 0; q < m; q++)
            acc[k + q] += a[q];
    }
}

#undef BIN_V
#undef BIN_LOAD
#undef BIN_STORE
#undef BIN_ADD
#undef BIN_LOGS
#undef BIN_LOGS_NEAR
