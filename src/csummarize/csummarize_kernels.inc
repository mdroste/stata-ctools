/* csummarize's row loops for vectors of CSK_L doubles, included by
   csummarize_kernels.c once per width with CSK_L (2 or 4) and CSK_ATTR
   (empty, or the AVX2 target attribute) defined.

   Every loop takes CS_LANES rows a step and keeps one running sum per lane.
   The rows left at the end are padded with missing values, whose terms are
   +0 and change no sum. A running sum s takes each term with Knuth's
   two-sum: the rounding error of s + t, itself a double, goes to c. */

#define CSK_CAT2(a, b) a##b
#define CSK_CAT(a, b) CSK_CAT2(a, b)
#define CSK_N(name) CSK_CAT(CSK_CAT(name, _), CSK_L)
#define CSK_Q (CS_LANES / CSK_L)

typedef double CSK_N(csk_vd) __attribute__((vector_size(8 * CSK_L)));
typedef int64_t CSK_N(csk_vl) __attribute__((vector_size(8 * CSK_L)));
#define vd CSK_N(csk_vd)
#define vl CSK_N(csk_vl)
#define CSKI static inline __attribute__((always_inline)) CSK_ATTR

CSKI vd CSK_N(csk_load)(const double *p)
{
    vd v;
    memcpy(&v, p, sizeof(v));
    return v;
}
CSKI void CSK_N(csk_store)(double *p, vd v) { memcpy(p, &v, sizeof(v)); }
CSKI vd CSK_N(csk_set)(double x)
{
    vd v;
    for (int j = 0; j < CSK_L; j++)
        v[j] = x;
    return v;
}
CSKI vd CSK_N(csk_sel)(vl m, vd a, vd b) { return (vd)(((vl)a & m) | ((vl)b & ~m)); }
CSKI void CSK_N(csk_add)(vd *s, vd *c, vd t)
{
    vd sum = *s + t, part = sum - *s;
    *c += (*s - (sum - part)) + (t - part);
    *s = sum;
}

#define LD CSK_N(csk_load)
#define ST CSK_N(csk_store)
#define SET CSK_N(csk_set)
#define SEL CSK_N(csk_sel)
#define ADD CSK_N(csk_add)

/* The last n % CS_LANES rows, padded */
#define CSK_TAIL(p, from, buffer, fill)                                                            \
    do                                                                                             \
    {                                                                                              \
        size_t left_ = n - (from);                                                                 \
        for (size_t j_ = 0; j_ < CS_LANES; j_++)                                                   \
            (buffer)[j_] = j_ < left_ ? (p)[(from) + j_] : (fill);                                 \
    } while (0)

CSKI void CSK_N(csk_first)(const double *x, const double *w, size_t n, double miss, cs_first *a,
                           int weighted)
{
    vd s[CSK_Q], c[CSK_Q], ws[CSK_Q], wc[CSK_Q], mn[CSK_Q], mx[CSK_Q];
    vl count[CSK_Q];
    const vd vmiss = SET(miss), floor_ = SET(-HUGE_VAL);
    for (int q = 0; q < CSK_Q; q++)
    {
        s[q] = LD(a->s + q * CSK_L);
        c[q] = LD(a->c + q * CSK_L);
        ws[q] = LD(a->ws + q * CSK_L);
        wc[q] = LD(a->wc + q * CSK_L);
        mn[q] = LD(a->mn + q * CSK_L);
        mx[q] = LD(a->mx + q * CSK_L);
        count[q] = (vl)SET(0.0);
    }
    double xt[CS_LANES], wt[CS_LANES];
    for (size_t i = 0; i < n; i += CS_LANES)
    {
        const double *xi = x + i, *wi = weighted ? w + i : NULL;
        if (i + CS_LANES > n)
        {
            CSK_TAIL(x, i, xt, miss);
            xi = xt;
            if (weighted)
            {
                CSK_TAIL(w, i, wt, 0.0);
                wi = wt;
            }
        }
        for (int q = 0; q < CSK_Q; q++)
        {
            vd v = LD(xi + q * CSK_L);
            vl ok = (vl)(v < vmiss);
            count[q] += ok; /* -1 a value */
            mn[q] = SEL((vl)(v < mn[q]), v, mn[q]); /* missing values are the greatest */
            vd top = SEL(ok, v, floor_);
            mx[q] = SEL((vl)(top > mx[q]), top, mx[q]);
            if (weighted)
            {
                vd vw = (vd)((vl)LD(wi + q * CSK_L) & ok);
                ADD(&ws[q], &wc[q], vw);
                v = vw * (vd)((vl)v & ok);
            }
            else
                v = (vd)((vl)v & ok);
            ADD(&s[q], &c[q], v);
        }
    }
    for (int q = 0; q < CSK_Q; q++)
    {
        ST(a->s + q * CSK_L, s[q]);
        ST(a->c + q * CSK_L, c[q]);
        ST(a->ws + q * CSK_L, ws[q]);
        ST(a->wc + q * CSK_L, wc[q]);
        ST(a->mn + q * CSK_L, mn[q]);
        ST(a->mx + q * CSK_L, mx[q]);
        for (int j = 0; j < CSK_L; j++)
            a->n -= count[q][j];
    }
}
CSK_ATTR static void CSK_N(csk_first_plain)(const double *x, const double *w, size_t n, double miss,
                                            cs_first *a)
{
    CSK_N(csk_first)(x, w, n, miss, a, 0);
}
CSK_ATTR static void CSK_N(csk_first_weighted)(const double *x, const double *w, size_t n,
                                               double miss, cs_first *a)
{
    CSK_N(csk_first)(x, w, n, miss, a, 1);
}

/* w (d d) */
CSKI void CSK_N(csk_square)(const double *x, const double *w, size_t n, double miss, double mean,
                            cs_second *a, int weighted)
{
    vd s[CSK_Q], c[CSK_Q];
    const vd vmiss = SET(miss), vmean = SET(mean);
    for (int q = 0; q < CSK_Q; q++)
    {
        s[q] = LD(a->s + q * CSK_L);
        c[q] = LD(a->c + q * CSK_L);
    }
    double xt[CS_LANES], wt[CS_LANES];
    for (size_t i = 0; i < n; i += CS_LANES)
    {
        const double *xi = x + i, *wi = weighted ? w + i : NULL;
        if (i + CS_LANES > n)
        {
            CSK_TAIL(x, i, xt, miss);
            xi = xt;
            if (weighted)
            {
                CSK_TAIL(w, i, wt, 0.0);
                wi = wt;
            }
        }
        for (int q = 0; q < CSK_Q; q++)
        {
            vd v = LD(xi + q * CSK_L);
            vl ok = (vl)(v < vmiss);
            vd d = (vd)((vl)(v - vmean) & ok);
            vd t = d * d;
            if (weighted)
                t = LD(wi + q * CSK_L) * t;
            ADD(&s[q], &c[q], t);
        }
    }
    for (int q = 0; q < CSK_Q; q++)
    {
        ST(a->s + q * CSK_L, s[q]);
        ST(a->c + q * CSK_L, c[q]);
    }
}
CSK_ATTR static void CSK_N(csk_square_plain)(const double *x, const double *w, size_t n,
                                             double miss, double mean, cs_second *a)
{
    CSK_N(csk_square)(x, w, n, miss, mean, a, 0);
}
CSK_ATTR static void CSK_N(csk_square_weighted)(const double *x, const double *w, size_t n,
                                                double miss, double mean, cs_second *a)
{
    CSK_N(csk_square)(x, w, n, miss, mean, a, 1);
}

/* (w d) d, ((w d) d) d and (((w d) d) d) d. The last two are added one after
 * the other in the order of the rows, as summarize adds them, so the terms
 * of a tile are computed first. */
CSKI void CSK_N(csk_moments)(const double *x, const double *w, size_t n, double miss, double mean,
                             cs_second *a, int weighted)
{
    vd s[CSK_Q], c[CSK_Q];
    const vd vmiss = SET(miss), vmean = SET(mean);
    for (int q = 0; q < CSK_Q; q++)
    {
        s[q] = LD(a->s + q * CSK_L);
        c[q] = LD(a->c + q * CSK_L);
    }
    double xt[CS_LANES], wt[CS_LANES], t3[CS_TILE], t4[CS_TILE];
    double m3 = a->m3, m4 = a->m4;
    for (size_t lo = 0; lo < n; lo += CS_TILE)
    {
        size_t hi = lo + CS_TILE < n ? lo + CS_TILE : n;
        for (size_t i = lo; i < hi; i += CS_LANES)
        {
            const double *xi = x + i, *wi = weighted ? w + i : NULL;
            if (i + CS_LANES > n)
            {
                CSK_TAIL(x, i, xt, miss);
                xi = xt;
                if (weighted)
                {
                    CSK_TAIL(w, i, wt, 0.0);
                    wi = wt;
                }
            }
            for (int q = 0; q < CSK_Q; q++)
            {
                vd v = LD(xi + q * CSK_L);
                vl ok = (vl)(v < vmiss);
                vd d = (vd)((vl)(v - vmean) & ok);
                vd t = weighted ? (LD(wi + q * CSK_L) * d) * d : d * d;
                ADD(&s[q], &c[q], t);
                t = t * d;
                ST(t3 + (i - lo) + q * CSK_L, t);
                ST(t4 + (i - lo) + q * CSK_L, t * d);
            }
        }
        for (size_t i = 0; i < hi - lo; i++)
        {
            m3 += t3[i];
            m4 += t4[i];
        }
    }
    a->m3 = m3;
    a->m4 = m4;
    for (int q = 0; q < CSK_Q; q++)
    {
        ST(a->s + q * CSK_L, s[q]);
        ST(a->c + q * CSK_L, c[q]);
    }
}
CSK_ATTR static void CSK_N(csk_moments_plain)(const double *x, const double *w, size_t n,
                                              double miss, double mean, cs_second *a)
{
    CSK_N(csk_moments)(x, w, n, miss, mean, a, 0);
}
CSK_ATTR static void CSK_N(csk_moments_weighted)(const double *x, const double *w, size_t n,
                                                 double miss, double mean, cs_second *a)
{
    CSK_N(csk_moments)(x, w, n, miss, mean, a, 1);
}

#undef LD
#undef ST
#undef SET
#undef SEL
#undef ADD
#undef CSK_TAIL
#undef vd
#undef vl
#undef CSKI
#undef CSK_Q
#undef CSK_N
#undef CSK_CAT
#undef CSK_CAT2
