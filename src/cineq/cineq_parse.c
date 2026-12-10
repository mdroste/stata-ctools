/*
 * cineq_parse.c
 *
 * The statistics a user names, as columns: what to compute (ci_stat), the
 * name of the result (r(), matrix columns, variables), its label and its
 * display class. The ado's parse call and the compute call read the same
 * two lists through this one parser, so their columns always agree.
 *
 * Names (case does not matter, except that Var is ineqdeco's name for the
 * variance):
 *   N obs count  sumw  mean  sd  var variance  min max  total sum  median
 *   iqr  gini  theil (= GE(1))  mld (= GE(0))  wgini sen  cv  vlog varlog
 *   sdlog  hoover  rmd  lgmean  ahalf edehalf whalf  palma (= s90s40)
 *   p#            percentile #, 0 < # < 100
 *   p#p#          percentile ratio
 *   ge# gem# ge(#)        GE(#), GE(-#)
 *   a# a(#) atkinson(#)   Atkinson A(#), # > 0
 *   ede# ede(#)           Yede(#);   w# w(#)   welfare W(#)
 *   top# bottom# bot#     income share of the top or bottom # percent
 *   lorenz# glorenz#      (generalized) Lorenz ordinate at # percent
 *   s#s#                  share above percentile # / share below percentile #
 *   share(#-#) share(#,#) share between two percentiles, 0 <= # < # <= 100
 *   sgini# sgini(#)       S-Gini with parameter # > 0 (sgini2 is the Gini)
 *   qsh(j/n) qcush(j/n) qgl(j/n) q(j/n) qrel(j/n)
 *                         sumdist's quantile group j of n: share, cumulative
 *                         share, GL ordinate, largest value, and that over
 *                         the median; named sh<j> cush<j> gl<j> q<j> qrel<j>
 */

#include <ctype.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "cineq_parse.h"

/* An unsigned decimal number filling s exactly (digits and one point) */
static int ci_number(const char *s, size_t len, int allow_sign, double *out)
{
    char buf[64];
    if (len == 0 || len >= sizeof(buf))
        return -1;
    size_t i = 0, digits = 0, points = 0;
    if (allow_sign && s[0] == '-')
        i = 1;
    for (; i < len; i++)
    {
        if (isdigit((unsigned char)s[i]))
            digits++;
        else if (s[i] == '.')
            points++;
        else
            return -1;
    }
    if (!digits || points > 1)
        return -1;
    memcpy(buf, s, len);
    buf[len] = '\0';
    *out = strtod(buf, NULL);
    return 0;
}

/* The shortest text of a (up to 15 significant digits) */
static void ci_numtext(double a, char *out, size_t size)
{
    snprintf(out, size, "%.15g", a);
}

/* The text of |a| for a name: '.' becomes '_' */
static void ci_numname(double a, char *out, size_t size)
{
    ci_numtext(a < 0 ? -a : a, out, size);
    if (strchr(out, 'e'))
    {
        /* no exponent in a name ("1e-05" is not one): fixed notation
           without trailing zeros */
        snprintf(out, size, "%.15f", a < 0 ? -a : a);
        char *end = out + strlen(out);
        while (end > out && end[-1] == '0')
            *--end = '\0';
        if (end > out && end[-1] == '.')
            *--end = '\0';
    }
    for (char *p = out; *p; p++)
        if (*p == '.')
            *p = '_';
}

static int ci_starts(const char *t, const char *prefix, const char **rest)
{
    size_t n = strlen(prefix);
    if (strncmp(t, prefix, n))
        return 0;
    *rest = t + n;
    return 1;
}

/* "(<num>)" filling s, the number signed when allowed */
static int ci_paren_number(const char *s, int allow_sign, double *out)
{
    size_t len = strlen(s);
    if (len < 3 || s[0] != '(' || s[len - 1] != ')')
        return -1;
    return ci_number(s + 1, len - 2, allow_sign, out);
}

/* "(k/n)" with whole k and n, 1 <= n <= 100000: 0 and *k, *n, else -1 */
static int ci_paren_fraction(const char *s, double *k, double *n)
{
    size_t len = strlen(s);
    const char *slash = strchr(s, '/');
    if (len < 5 || s[0] != '(' || s[len - 1] != ')' || !slash ||
        ci_number(s + 1, (size_t)(slash - s - 1), 0, k) ||
        ci_number(slash + 1, (size_t)(s + len - 1 - (slash + 1)), 0, n))
        return -1;
    if (*k != floor(*k) || *n != floor(*n) || !(*n >= 1 && *n <= 100000))
        return -1;
    return 0;
}

/* the value Stata's %9.0g shows of a percent (7 significant digits), which
 * names and labels a column computed at the exact value */
static double ci_shown(double a)
{
    char buf[32];
    snprintf(buf, sizeof(buf), "%.7g", a);
    return strtod(buf, NULL);
}

static void ci_set(ci_column *c, ci_kind kind, double a, double b, const char *name,
                   const char *label, int level)
{
    memset(c, 0, sizeof(*c));
    c->stat.kind = kind;
    c->stat.a = a;
    c->stat.b = b;
    /* a name Stata cannot hold (over 32 characters) stays empty: the caller
       rejects the token rather than cut the name, which could make two
       statistics share one */
    if (strlen(name) < sizeof(c->name))
        snprintf(c->name, sizeof(c->name), "%s", name);
    snprintf(c->label, sizeof(c->label), "%s", label);
    c->level = level;
}

/* One token. Returns 0, or 198 with *why */
static int ci_token(const char *tok, ci_column *c, const char **why)
{
    char t[64], na[40], nb[40], ta[40], tb[40], name[96], label[64];
    const char *r;
    double a = 0, b = 0;
    size_t len = strlen(tok);
    *why = NULL;
    if (len == 0 || len >= sizeof(t))
        return 198;
    for (size_t i = 0; i <= len; i++)
        t[i] = (char)tolower((unsigned char)tok[i]);

    static const struct
    {
        const char *word;
        ci_kind kind;
        double a, b;
        const char *name, *label;
        int level;
    } words[] = {
        {"n", CI_N, 0, 0, "N", "Obs.", 1},
        {"obs", CI_N, 0, 0, "N", "Obs.", 1},
        {"count", CI_N, 0, 0, "N", "Obs.", 1},
        {"sumw", CI_SUMW, 0, 0, "sumw", "Sum wgt.", 1},
        {"mean", CI_MEAN, 0, 0, "mean", "Mean", 1},
        {"sd", CI_SD, 0, 0, "sd", "Std. dev.", 1},
        {"var", CI_VAR, 0, 0, "var", "Variance", 1},
        {"variance", CI_VAR, 0, 0, "var", "Variance", 1},
        {"min", CI_MIN, 0, 0, "min", "Min", 1},
        {"max", CI_MAX, 0, 0, "max", "Max", 1},
        {"total", CI_TOTAL, 0, 0, "total", "Total", 1},
        {"sum", CI_TOTAL, 0, 0, "total", "Total", 1},
        {"median", CI_PCT, 50, 0, "median", "Median", 1},
        {"iqr", CI_IQR, 0, 0, "iqr", "IQR", 1},
        {"gini", CI_GINI, 0, 0, "gini", "Gini", 0},
        {"theil", CI_GE, 1, 0, "theil", "Theil", 0},
        {"mld", CI_GE, 0, 0, "mld", "MLD", 0},
        {"wgini", CI_WGINI, 0, 0, "wgini", "mean*(1-Gini)", 1},
        {"sen", CI_WGINI, 0, 0, "wgini", "mean*(1-Gini)", 1},
        {"cv", CI_CV, 0, 0, "cv", "CV", 0},
        {"vlog", CI_VLOG, 0, 0, "vlog", "Var(log)", 0},
        {"varlog", CI_VLOG, 0, 0, "vlog", "Var(log)", 0},
        {"sdlog", CI_SDLOG, 0, 0, "sdlog", "SD(log)", 0},
        {"hoover", CI_HOOVER, 0, 0, "hoover", "Hoover", 0},
        {"rmd", CI_RMD, 0, 0, "rmd", "RMD", 0},
        {"lgmean", CI_LGMEAN, 0, 0, "lgmean", "log(mean)", 1},
        {"ahalf", CI_ATK, 0.5, 0, "ahalf", "A(0.5)", 0},
        {"edehalf", CI_EDE, 0.5, 0, "edehalf", "Yede(0.5)", 1},
        {"whalf", CI_WELF, 0.5, 0, "whalf", "W(0.5)", 1},
        {"palma", CI_SRATIO, 90, 40, "palma", "Palma", 0},
    };
    for (size_t k = 0; k < sizeof(words) / sizeof(words[0]); k++)
    {
        if (!strcmp(t, words[k].word))
        {
            ci_set(c, words[k].kind, words[k].a, words[k].b, words[k].name, words[k].label,
                   words[k].level);
            if (words[k].kind == CI_VAR && !strcmp(tok, "Var"))
                snprintf(c->name, sizeof(c->name), "Var");
            return 0;
        }
    }

    /* sgini# sgini(#): the S-Gini */
    if (ci_starts(t, "sgini", &r) && r[0])
    {
        if (r[0] == '(' ? ci_paren_number(r, 0, &a) : ci_number(r, strlen(r), 0, &a))
            return 198;
        if (!(a > 0.0 && a <= 100.0))
        {
            *why = "the S-Gini parameter must be greater than 0 (and at most 100)";
            return 198;
        }
        ci_numname(a, na, sizeof(na));
        ci_numtext(a, ta, sizeof(ta));
        snprintf(name, sizeof(name), "sgini%s", na);
        snprintf(label, sizeof(label), "S-Gini(%s)", ta);
        ci_set(c, CI_SGINI, a, 0, name, label, 0);
        return 0;
    }
    /* sumdist's quantile groups: qsh(j/n) qcush(j/n) qgl(j/n) q(j/n) qrel(j/n),
       named as sumdist names its results: sh# cush# gl# q# qrel# */
    {
        static const struct
        {
            const char *prefix;
            ci_kind kind;
            const char *stem, *lab;
            int level, last;
        } fam[] = {
            {"qsh(", CI_QSH, "sh", "Share", 0, 1},
            {"qcush(", CI_QCUSH, "cush", "L(p)", 0, 1},
            {"qgl(", CI_QGL, "gl", "GL(p)", 1, 1},
            {"qrel(", CI_QREL, "qrel", "Rel. quantile", 0, 0},
            {"q(", CI_QCUT, "q", "Quantile", 1, 0},
        };
        for (size_t k = 0; k < sizeof(fam) / sizeof(fam[0]); k++)
        {
            if (!ci_starts(t, fam[k].prefix, &r))
                continue;
            size_t n = strlen(r);
            const char *slash = strchr(r, '/');
            if (n < 4 || r[n - 1] != ')' || !slash || ci_number(r, (size_t)(slash - r), 0, &a) ||
                ci_number(slash + 1, (size_t)(r + n - 1 - (slash + 1)), 0, &b))
                return 198;
            if (a != floor(a) || b != floor(b) || !(b >= 2 && b <= 100 && a >= 1 && a <= b) ||
                (!fam[k].last && a == b))
            {
                *why = fam[k].last ? "quantile groups j/n need whole numbers 1 <= j <= n, 2 <= n <= 100"
                                   : "quantile cut points j/n need whole numbers 1 <= j < n, 2 <= n <= 100";
                return 198;
            }
            snprintf(name, sizeof(name), "%s%.0f", fam[k].stem, a);
            snprintf(label, sizeof(label), "%s %.0f/%.0f", fam[k].lab, a, b);
            ci_set(c, fam[k].kind, a, b, name, label, fam[k].level);
            return 0;
        }
    }
    /* share(j/n): the j-th of n equal groups, at the exact percents
       100 (j-1)/n and 100 j/n, named as share(#-#) of the shown values */
    if (ci_starts(t, "share(", &r) && strchr(r, '/'))
    {
        double j, n;
        /* r follows "share(": the fraction with its parentheses starts at r - 1 */
        if (ci_paren_fraction(r - 1, &j, &n) || !(j >= 1 && j <= n))
            return 198;
        a = 100.0 * (j - 1.0) / n;
        b = 100.0 * j / n;
        ci_numname(ci_shown(a), na, sizeof(na));
        ci_numname(ci_shown(b), nb, sizeof(nb));
        ci_numtext(ci_shown(a), ta, sizeof(ta));
        ci_numtext(ci_shown(b), tb, sizeof(tb));
        snprintf(name, sizeof(name), "share%s_%s", na, nb);
        snprintf(label, sizeof(label), "Share %s-%s", ta, tb);
        ci_set(c, CI_SHARE, a, b, name, label, 0);
        return 0;
    }
    /* share(#-#), share(#,#) */
    if (ci_starts(t, "share(", &r))
    {
        size_t n = strlen(r);
        const char *sep = strpbrk(r, ",-");
        if (n < 4 || r[n - 1] != ')' || !sep || ci_number(r, (size_t)(sep - r), 0, &a) ||
            ci_number(sep + 1, (size_t)(r + n - 1 - (sep + 1)), 0, &b))
            return 198;
        if (!(a >= 0 && a < b && b <= 100))
        {
            *why = "share(a-b) needs 0 <= a < b <= 100";
            return 198;
        }
        ci_numname(a, na, sizeof(na));
        ci_numname(b, nb, sizeof(nb));
        ci_numtext(a, ta, sizeof(ta));
        ci_numtext(b, tb, sizeof(tb));
        snprintf(name, sizeof(name), "share%s_%s", na, nb);
        snprintf(label, sizeof(label), "Share %s-%s", ta, tb);
        ci_set(c, CI_SHARE, a, b, name, label, 0);
        return 0;
    }
    /* p#p# and p# */
    if (t[0] == 'p' && (isdigit((unsigned char)t[1]) || t[1] == '.'))
    {
        const char *second = strchr(t + 1, 'p');
        if (second)
        {
            if (ci_number(t + 1, (size_t)(second - t - 1), 0, &a) ||
                ci_number(second + 1, strlen(second + 1), 0, &b))
                return 198;
            if (!(a > 0 && a < 100 && b > 0 && b < 100))
            {
                *why = "percentiles lie strictly between 0 and 100";
                return 198;
            }
            ci_numname(a, na, sizeof(na));
            ci_numname(b, nb, sizeof(nb));
            ci_numtext(a, ta, sizeof(ta));
            ci_numtext(b, tb, sizeof(tb));
            snprintf(name, sizeof(name), "p%sp%s", na, nb);
            snprintf(label, sizeof(label), "p%s/p%s", ta, tb);
            ci_set(c, CI_PRATIO, a, b, name, label, 0);
            return 0;
        }
        if (ci_number(t + 1, strlen(t + 1), 0, &a))
            return 198;
        if (!(a > 0 && a < 100))
        {
            *why = "percentiles lie strictly between 0 and 100";
            return 198;
        }
        ci_numname(a, na, sizeof(na));
        ci_numtext(a, ta, sizeof(ta));
        snprintf(name, sizeof(name), "p%s", na);
        snprintf(label, sizeof(label), "p%s", ta);
        ci_set(c, CI_PCT, a, 0, name, label, 1);
        return 0;
    }
    /* s#s# */
    if (t[0] == 's' && (isdigit((unsigned char)t[1]) || t[1] == '.'))
    {
        const char *second = strchr(t + 1, 's');
        if (!second || ci_number(t + 1, (size_t)(second - t - 1), 0, &a) ||
            ci_number(second + 1, strlen(second + 1), 0, &b))
            return 198;
        if (!(a > 0 && a < 100 && b > 0 && b < 100))
        {
            *why = "s#s# needs percentiles strictly between 0 and 100";
            return 198;
        }
        ci_numname(a, na, sizeof(na));
        ci_numname(b, nb, sizeof(nb));
        ci_numtext(a, ta, sizeof(ta));
        ci_numtext(b, tb, sizeof(tb));
        snprintf(name, sizeof(name), "s%ss%s", na, nb);
        snprintf(label, sizeof(label), "S%s/S%s", ta, tb);
        ci_set(c, CI_SRATIO, a, b, name, label, 0);
        return 0;
    }
    /* generalized entropy */
    if (ci_starts(t, "ge", &r))
    {
        if (r[0] == '(')
        {
            if (ci_paren_number(r, 1, &a))
                return 198;
        }
        else if (r[0] == 'm')
        {
            if (ci_number(r + 1, strlen(r + 1), 0, &a))
                return 198;
            a = -a;
        }
        else if (ci_number(r, strlen(r), 0, &a))
            return 198;
        ci_numname(a, na, sizeof(na));
        ci_numtext(a, ta, sizeof(ta));
        snprintf(name, sizeof(name), "ge%s%s", a < 0 ? "m" : "", na);
        snprintf(label, sizeof(label), "GE(%s)", ta);
        ci_set(c, CI_GE, a + 0.0, 0, name, label, 0);
        return 0;
    }
    /* Atkinson, equally distributed equivalent, welfare */
    {
        static const struct
        {
            const char *prefix;
            ci_kind kind;
            const char *stem, *half, *labstem;
            int level;
        } fam[] = {
            {"atkinson", CI_ATK, "a", "ahalf", "A", 0},
            {"ede", CI_EDE, "ede", "edehalf", "Yede", 1},
            {"a", CI_ATK, "a", "ahalf", "A", 0},
            {"w", CI_WELF, "w", "whalf", "W", 1},
        };
        for (size_t k = 0; k < sizeof(fam) / sizeof(fam[0]); k++)
        {
            if (!ci_starts(t, fam[k].prefix, &r) || !r[0])
                continue;
            if (r[0] == '(')
            {
                if (ci_paren_number(r, 0, &a))
                    return 198;
            }
            else if (!strcmp(fam[k].prefix, "atkinson") || ci_number(r, strlen(r), 0, &a))
                continue;
            if (!(a > 0))
            {
                *why = "the inequality aversion parameter must be positive";
                return 198;
            }
            ci_numname(a, na, sizeof(na));
            ci_numtext(a, ta, sizeof(ta));
            if (a == 0.5)
                snprintf(name, sizeof(name), "%s", fam[k].half);
            else
                snprintf(name, sizeof(name), "%s%s", fam[k].stem, na);
            snprintf(label, sizeof(label), "%s(%s)", fam[k].labstem, ta);
            ci_set(c, fam[k].kind, a, 0, name, label, fam[k].level);
            return 0;
        }
    }
    /* shares and Lorenz ordinates */
    {
        static const struct
        {
            const char *prefix;
            ci_kind kind;
            const char *stem, *lab1, *lab2;
            int level;
        } fam[] = {
            {"top", CI_TOP, "top", "Top ", "%", 0},
            {"bottom", CI_BOTTOM, "bottom", "Bottom ", "%", 0},
            {"bot", CI_BOTTOM, "bottom", "Bottom ", "%", 0},
            {"glorenz", CI_GLORENZ, "glorenz", "GL(", "%)", 1},
            {"lorenz", CI_LORENZ, "lorenz", "L(", "%)", 0},
        };
        for (size_t k = 0; k < sizeof(fam) / sizeof(fam[0]); k++)
        {
            if (!ci_starts(t, fam[k].prefix, &r))
                continue;
            /* lorenz(k/n), glorenz(k/n), ...: the exact percent 100 k/n,
               named and labelled as the %9.0g value lorenz(#) would be */
            double kf, nf;
            if (r[0] == '(' && !ci_paren_fraction(r, &kf, &nf))
            {
                a = 100.0 * kf / nf;
                if (!(a > 0 && a < 100))
                {
                    *why = "the percent must lie strictly between 0 and 100";
                    return 198;
                }
                ci_numname(ci_shown(a), na, sizeof(na));
                ci_numtext(ci_shown(a), ta, sizeof(ta));
                snprintf(name, sizeof(name), "%s%s", fam[k].stem, na);
                snprintf(label, sizeof(label), "%s%s%s", fam[k].lab1, ta, fam[k].lab2);
                ci_set(c, fam[k].kind, a, 0, name, label, fam[k].level);
                return 0;
            }
            if (ci_number(r, strlen(r), 0, &a))
                continue;
            if (!(a > 0 && a < 100))
            {
                *why = "the percent must lie strictly between 0 and 100";
                return 198;
            }
            ci_numname(a, na, sizeof(na));
            ci_numtext(a, ta, sizeof(ta));
            snprintf(name, sizeof(name), "%s%s", fam[k].stem, na);
            snprintf(label, sizeof(label), "%s%s%s", fam[k].lab1, ta, fam[k].lab2);
            ci_set(c, fam[k].kind, a, 0, name, label, fam[k].level);
            return 0;
        }
    }
    return 198;
}

static int ci_same_stat(const ci_stat *x, const ci_stat *y)
{
    return x->kind == y->kind && x->a == y->a && x->b == y->b;
}

static int ci_has_name(const char *list, const char *name)
{
    size_t n = strlen(name);
    for (const char *p = list; (p = strstr(p, name)) != NULL; p += n)
        if ((p == list || p[-1] == ' ') && (p[n] == '\0' || p[n] == ' '))
            return 1;
    return 0;
}

int ci_parse_columns(const char *shown, const char *hidden, ci_column **out, size_t *K,
                     size_t *nshown, char *bad, size_t badlen, const char **why)
{
    size_t cap = 16, n = 0;
    ci_column *cols = malloc(cap * sizeof(*cols));
    *out = NULL;
    *K = *nshown = 0;
    *why = NULL;
    if (bad && badlen)
        bad[0] = '\0';
    if (!cols)
        return 920;
    const char *lists[2] = {shown ? shown : "", hidden ? hidden : ""};
    for (int pass = 0; pass < 2; pass++)
    {
        const char *p = lists[pass];
        while (*p)
        {
            while (*p == ' ' || *p == '\t')
                p++;
            if (!*p)
                break;
            const char *start = p;
            while (*p && *p != ' ' && *p != '\t')
                p++;
            char tok[64];
            size_t len = (size_t)(p - start);
            ci_column c;
            int rc = len >= sizeof(tok) ? 198 : 0;
            if (!rc)
            {
                memcpy(tok, start, len);
                tok[len] = '\0';
                rc = ci_token(tok, &c, why);
                if (!rc && !c.name[0])
                {
                    rc = 198;
                    *why = "its result name would be longer than 32 characters";
                }
            }
            if (rc)
            {
                if (bad && badlen)
                    snprintf(bad, badlen, "%.*s", (int)(len < 60 ? len : 60), start);
                free(cols);
                return rc;
            }
            size_t found = n;
            for (size_t j = 0; j < n; j++)
            {
                if (!ci_same_stat(&cols[j].stat, &c.stat) &&
                    ci_has_name(cols[j].aliases, c.name)) {
                    if (bad && badlen) snprintf(bad, badlen, "%s", c.name);
                    *why = "different statistics have the same result name";
                    free(cols);
                    return 198;
                }
                if (ci_same_stat(&cols[j].stat, &c.stat))
                    found = j;
            }
            if (found < n)
            {
                /* the same statistic again: one column, both names */
                ci_column *f = &cols[found];
                if (!ci_has_name(f->aliases, c.name) &&
                    strlen(f->aliases) + strlen(c.name) + 2 < sizeof(f->aliases))
                {
                    strcat(f->aliases, " ");
                    strcat(f->aliases, c.name);
                }
                continue;
            }
            if (n == cap)
            {
                cap *= 2;
                ci_column *grown = realloc(cols, cap * sizeof(*cols));
                if (!grown)
                {
                    free(cols);
                    return 920;
                }
                cols = grown;
            }
            snprintf(c.aliases, sizeof(c.aliases), "%s", c.name);
            c.shown = pass == 0;
            cols[n++] = c;
        }
        if (pass == 0)
            *nshown = n;
    }
    if (n == 0)
    {
        free(cols);
        *why = "no statistics";
        return 198;
    }
    *out = cols;
    *K = n;
    return 0;
}
