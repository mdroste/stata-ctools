/* Stata's mt64 generator and the draws of its random-number functions (see
 * ctools_stata_rng.h). Every expression keeps Stata's order of IEEE
 * operations: the build compiles with -ffp-contract=off, and no multiply and
 * add below may fuse. */
#include "ctools_stata_rng.h"
#include "ctools_config.h"
#include "ctools_stata_math.h"
#include <float.h>
#include <math.h>
#include <string.h>

/* ---- mt64 ----------------------------------------------------------------- */

#define MT_MM 156
#define MT_MATRIX_A 0xB5026F5AA96619E9ULL
#define MT_UPPER 0xFFFFFFFF80000000ULL
#define MT_LOWER 0x7FFFFFFFULL

static void srng_temper(ctools_mt64 *g)
{
    for (int i = 0; i < CTOOLS_MT64_WORDS; i++)
    {
        uint64_t x = g->mt[i];
        x ^= (x >> 29) & 0x5555555555555555ULL;
        x ^= (x << 17) & 0x71D67FFFEDA60000ULL;
        x ^= (x << 37) & 0xFFF7EEE000000000ULL;
        g->out[i] = x ^ (x >> 43);
    }
}

void ctools_mt64_refill(ctools_mt64 *g)
{
    /* the reference recurrence, with the matrix applied by mask instead of
     * a table so that both loops vectorize */
    uint64_t *mt = g->mt, x;
    int i;
    for (i = 0; i < CTOOLS_MT64_WORDS - MT_MM; i++)
    {
        x = (mt[i] & MT_UPPER) | (mt[i + 1] & MT_LOWER);
        mt[i] = mt[i + MT_MM] ^ (x >> 1) ^ ((0 - (x & 1ULL)) & MT_MATRIX_A);
    }
    for (; i < CTOOLS_MT64_WORDS - 1; i++)
    {
        x = (mt[i] & MT_UPPER) | (mt[i + 1] & MT_LOWER);
        mt[i] = mt[i + (MT_MM - CTOOLS_MT64_WORDS)] ^ (x >> 1) ^ ((0 - (x & 1ULL)) & MT_MATRIX_A);
    }
    x = (mt[CTOOLS_MT64_WORDS - 1] & MT_UPPER) | (mt[0] & MT_LOWER);
    mt[CTOOLS_MT64_WORDS - 1] = mt[MT_MM - 1] ^ (x >> 1) ^ ((0 - (x & 1ULL)) & MT_MATRIX_A);
    srng_temper(g);
    g->mti = 0;
}

/* c(rngstate): "XAA", 312 words, "0001", "0000", mti, check. */
#define ST_WORDS 3
#define ST_TAIL (ST_WORDS + 16 * CTOOLS_MT64_WORDS)
#define ST_CHECK (ST_TAIL + 12)

static unsigned ctools_mt64_check(const char *text)
{
    uint32_t h = 0;
    for (int i = 0; i < ST_CHECK; i++)
        h = h * 31u + (unsigned char)text[i];
    return h % 20009u;
}

static int hex_value(char c)
{
    if (c >= '0' && c <= '9')
        return c - '0';
    if (c >= 'a' && c <= 'f')
        return c - 'a' + 10;
    return -1;
}

static int hex_field(const char *s, int digits, uint64_t *out)
{
    uint64_t v = 0;
    for (int i = 0; i < digits; i++)
    {
        int d = hex_value(s[i]);
        if (d < 0)
            return -1;
        v = (v << 4) | (uint64_t)d;
    }
    *out = v;
    return 0;
}

int ctools_mt64_parse(ctools_mt64 *g, const char *text)
{
    uint64_t v, check;
    if (!text || strlen(text) != CTOOLS_RNGSTATE_LEN || memcmp(text, "XAA", 3) ||
        memcmp(text + ST_TAIL, "00010000", 8))
        return -1;
    for (int i = 0; i < CTOOLS_MT64_WORDS; i++)
        if (hex_field(text + ST_WORDS + 16 * i, 16, &g->mt[i]))
            return -1;
    if (hex_field(text + ST_TAIL + 8, 4, &v) || v > CTOOLS_MT64_WORDS ||
        hex_field(text + ST_CHECK, 4, &check) || check != ctools_mt64_check(text))
        return -1;
    g->mti = (int)v;
    srng_temper(g);
    return 0;
}

void ctools_mt64_format(const ctools_mt64 *g, char *out)
{
    static const char digits[] = "0123456789abcdef";
    memcpy(out, "XAA", 3);
    for (int i = 0; i < CTOOLS_MT64_WORDS; i++)
        for (int k = 0; k < 16; k++)
            out[ST_WORDS + 16 * i + k] = digits[(g->mt[i] >> (60 - 4 * k)) & 15];
    memcpy(out + ST_TAIL, "00010000", 8);
    for (int k = 0; k < 4; k++)
        out[ST_TAIL + 8 + k] = digits[((unsigned)g->mti >> (12 - 4 * k)) & 15];
    unsigned check = ctools_mt64_check(out);
    for (int k = 0; k < 4; k++)
        out[ST_CHECK + k] = digits[(check >> (12 - 4 * k)) & 15];
    out[CTOOLS_RNGSTATE_LEN] = 0;
}

/* ---- rnormal() ------------------------------------------------------------ */

/* Slot j = floor(64 u2) of the alias table. With the third draw's 52 bits
 * k = x3 >> 12 and f its uniform: k >= K gives the alias rectangle,
 * Y + f Z; otherwise slots below 32 give rectangle j - 1 (j for slot 0),
 * S + f Q kept below its top S + 1/8, slots 32-62 the wedge over
 * [(j - 32)/8, (j - 31)/8] and slot 63 the tail beyond 3.875. Each column
 * holds the exact doubles Stata's results imply. */
#define CTOOLS_SRNG_NOALIAS (1ULL << 52)
static const struct
{
    uint64_t K;
    double S, Q, Y, Z;
} srng_slot[64] = {
    {CTOOLS_SRNG_NOALIAS, 0.0, 0x1.0000000000000p-3, 0.0, 0.0}, /*  0 */
    {3804299233664026ULL, 0.0, 0x1.2f0eb9dd10af6p-3, -0x1.1c2b6c1613187p-1, 0x1.9c2b6c1613187p-1}, /*  1 */
    {2799892332336319ULL, 0x1.0000000000000p-3, 0x1.9bc605040cf63p-3, 0x1.6d258269c00d0p-5, 0x1.525b4fb2c7fe6p-2}, /*  2 */
    {3404136093603877ULL, 0x1.0000000000000p-2, 0x1.52aebbd3524eep-3, -0x1.89f32be3a0500p-7, 0x1.0627ccaf8e814p-1}, /*  3 */
    {1067217239400914ULL, 0x1.8000000000000p-2, 0x1.0e139a61264f9p-1, 0x1.d83f6eee388bbp-2, 0x1.4f8122238ee8ap-3}, /*  4 */
    {4234417633657854ULL, 0x1.0000000000000p-1, 0x1.10461fe0ac69ep-3, -0x1.5761c94570db0p+0, 0x1.0bb0e4a2b86d8p+1}, /*  5 */
    {1339161181474714ULL, 0x1.4000000000000p-1, 0x1.ae76cc4cce6dep-2, 0x1.64ea71358200bp-1, 0x1.6c563b29f7fd4p-3}, /*  6 */
    {3796979225365511ULL, 0x1.8000000000000p-1, 0x1.2fa44b3ec6438p-3, 0x1.a066863d717f0p-3, 0x1.97e65e70a3a04p-1}, /*  7 */
    {3806091261022370ULL, 0x1.c000000000000p-1, 0x1.2eea3298d0891p-3, 0x1.458afa7efce0cp-2, 0x1.9d3a82c0818fap-1}, /*  8 */
    {1368878608161681ULL, 0x1.0000000000000p+0, 0x1.a51e74f3739e5p-2, 0x1.1206b1e38647ap+0, 0x1.6fca70e3cdc33p-3}, /*  9 */
    {1097991081913057ULL, 0x1.2000000000000p+0, 0x1.0681cc9d6da38p-1, 0x1.35aed81a03b7ap+0, 0x1.52893f2fe2432p-3}, /* 10 */
    {3300887350676506ULL, 0x1.4000000000000p+0, 0x1.5d46b74f29dc2p-3, 0x1.082cc279146eap+0, 0x1.df4cf61bae457p-2}, /* 11 */
    {3651821621736392ULL, 0x1.6000000000000p+0, 0x1.3bb61a80d6e6dp-3, 0x1.ed9cff191eae9p-1, 0x1.526300e6e1517p-1}, /* 12 */
    {2337289328529116ULL, 0x1.8000000000000p+0, 0x1.ed45dd5163429p-3, 0x1.7d796f626d65ep+0, 0x1.0a1a42764a688p-2}, /* 13 */
    {4050625715840261ULL, 0x1.a000000000000p+0, 0x1.1ca0c4be44c39p-3, 0x1.43b1762173cd4p-1, 0x1.3e2744ef46196p+0}, /* 14 */
    {CTOOLS_SRNG_NOALIAS, 0x1.c000000000000p+0, 0x1.0000000000000p-3, 0.0, 0.0}, /* 15 */
    {3890459146722666ULL, 0x1.e000000000000p+0, 0x1.28588b0141e5dp-3, -0x1.5616b144c97c3p-1, 0x1.d616b144c97c3p-1}, /* 16 */
    {3006313818463624ULL, 0x1.0000000000000p+1, 0x1.7f800362438a6p-3, -0x1.0201f45db9476p-3, 0x1.8100fa2edca3bp-2}, /* 17 */
    {2287082946879696ULL, 0x1.1000000000000p+1, 0x1.f819ef4f1ea76p-3, -0x1.04ce1b06b7140p-8, 0x1.0413386c1adc5p-2}, /* 18 */
    {1712945979511810ULL, 0x1.2000000000000p+1, 0x1.5088227527af1p-2, 0x1.62dcffafa9f06p-3, 0x1.9d230050560fap-3}, /* 19 */
    {1263047161140373ULL, 0x1.3000000000000p+1, 0x1.c8679f2c8b8bbp-2, 0x1.9c387f75d8460p-3, 0x1.63c7808a27ba0p-3}, /* 20 */
    {916873911969353ULL, 0x1.4000000000000p+1, 0x1.3a5cb047ca645p-1, 0x1.5f4785f7a9e86p-2, 0x1.4170f410ac2f5p-3}, /* 21 */
    {655260235098172ULL, 0x1.5000000000000p+1, 0x1.b7df21fd703dcp-1, 0x1.6a34901d88bdcp-2, 0x1.2b96dfc4ee849p-3}, /* 22 */
    {461033155955939ULL, 0x1.6000000000000p+1, 0x1.389780c5d77fep+0, 0x1.38b37dfcdfe15p-1, 0x1.1d32080c807abp-3}, /* 23 */
    {319348333705064ULL, 0x1.7000000000000p+1, 0x1.c3476ac6eb2f5p+0, 0x1.3b1d8c6dbd6f5p-1, 0x1.1389ce490a42cp-3}, /* 24 */
    {217776642578218ULL, 0x1.8000000000000p+1, 0x1.4ae0e0ec97edbp+1, 0x1.bcbf79bc497e3p-1, 0x1.0d02190eda073p-3}, /* 25 */
    {146208321196353ULL, 0x1.9000000000000p+1, 0x1.ecd789ff0fbb6p+1, 0x1.fdda3fecfd930p-1, 0x1.0897004c09b40p-3}, /* 26 */
    {96637799342573ULL, 0x1.a000000000000p+1, 0x1.74d2b1ff00fadp+2, 0x1.fe98b97484455p-1, 0x1.059d1a2deeeabp-3}, /* 27 */
    {62883415363532ULL, 0x1.b000000000000p+1, 0x1.1e79144c3b0d3p+3, 0x1.1f8bfef873770p+0, 0x1.03a0083c64481p-3}, /* 28 */
    {40284628211232ULL, 0x1.c000000000000p+1, 0x1.bf2d8fd6a8459p+3, 0x1.3fb60fb1dcbaep+0, 0x1.024f82711a294p-3}, /* 29 */
    {25407196539559ULL, 0x1.d000000000000p+1, 0x1.628381d9c1e2bp+4, 0x1.5fd185ba49534p+0, 0x1.0173d22db5661p-3}, /* 30 */
    {15775687076101ULL, 0x1.e000000000000p+1, 0x1.1d7a2c7dba690p+5, 0x1.7fe3340cccb50p+0, 0x1.00e65f999a580p-3}, /* 31 */
    {149023153026544ULL, 0.0, 0.0, -0x1.1859238899a87p-8, 0x1.08c2c91c44cd4p-3}, /* 32 */
    {365814068491404ULL, 0.0, 0.0, 0x1.d2bc29ea12871p-4, 0x1.16a1eb0af6bc7p-3}, /* 33 */
    {565827504885884ULL, 0.0, 0.0, 0x1.db36fb5da5ab4p-3, 0x1.24c904a25a54cp-3}, /* 34 */
    {740480412896140ULL, 0.0, 0.0, 0x1.66d024174699bp-2, 0x1.325fb7d172ccap-3}, /* 35 */
    {883073659694876ULL, 0.0, 0.0, -0x1.f385cebb0d54cp-6, 0x1.3e70b9d761aa9p-3}, /* 36 */
    {989205297700588ULL, 0.0, 0.0, 0x1.6fe2d6b6d5dacp-4, 0x1.480e94a49512ap-3}, /* 37 */
    {1056955043516136ULL, 0.0, 0.0, 0x1.d8bf4c656f3b5p-2, 0x1.4e81673521896p-3}, /* 38 */
    {1086835096353936ULL, 0.0, 0.0, 0x1.ae91b8b64adfep-3, 0x1.516e4749b5202p-3}, /* 39 */
    {1081530341099092ULL, 0.0, 0.0, 0x1.2bc5e82f64cbfp-1, 0x1.50e85f426cd03p-3}, /* 40 */
    {1045473714653360ULL, 0.0, 0.0, 0x1.594d74477d11dp-2, 0x1.4d65177105dc6p-3}, /* 41 */
    {984317187655140ULL, 0.0, 0.0, -0x1.1e67bb5b920b8p-5, 0x1.4799eed6e482ep-3}, /* 42 */
    {904364093739958ULL, 0.0, 0.0, 0x1.7f5a1d58337d6p-4, 0x1.4052f153e6415p-3}, /* 43 */
    {812024715652273ULL, 0.0, 0.0, 0x1.e3d81eef370e4p-2, 0x1.384fc22191e38p-3}, /* 44 */
    {713345795583763ULL, 0.0, 0.0, 0x1.73f471d3feaefp-1, 0x1.302e38b005445p-3}, /* 45 */
    {613648592966563ULL, 0.0, 0.0, 0x1.d79d8c25b90aep-3, 0x1.286273da46f52p-3}, /* 46 */
    {517292245917397ULL, 0.0, 0.0, 0x1.37b1e49985e7ep-1, 0x1.21386d99e860ap-3}, /* 47 */
    {427562290451191ULL, 0.0, 0.0, 0x1.7292bfe31ab42p-2, 0x1.1ada8039ca97cp-3}, /* 48 */
    {346670418815343ULL, 0.0, 0.0, 0x1.baa9a4ae43533p-1, 0x1.15596d46f2b34p-3}, /* 49 */
    {275842208970877ULL, 0.0, 0.0, -0x1.0b3ee1807dc94p-7, 0x1.10b3ee1807dc9p-3}, /* 50 */
    {215465008367210ULL, 0.0, 0.0, 0x1.e6460d6f10c81p-4, 0x1.0cdcf948779bfp-3}, /* 51 */
    {165267990622071ULL, 0.0, 0.0, 0x1.fb1fb56f34a36p-2, 0x1.09c0952196b94p-3}, /* 52 */
    {124509651394179ULL, 0.0, 0.0, 0x1.7e2e28535278dp-1, 0x1.07475eb2b61ccp-3}, /* 53 */
    {92153422999069ULL, 0.0, 0.0, 0x1.faa6fa60d2583p-3, 0x1.0559059f2da7dp-3}, /* 54 */
    {67018408659159ULL, 0.0, 0.0, 0x1.ff08816620d76p-1, 0x1.03ddfa677ca28p-3}, /* 55 */
    {47898399527382ULL, 0.0, 0.0, 0x1.3f4fdf990e054p-1, 0x1.02c0819bc7eb1p-3}, /* 56 */
    {33647581509951ULL, 0.0, 0.0, 0x1.7f0956b870864p-2, 0x1.01ed528f1ef38p-3}, /* 57 */
    {23235247281555ULL, 0.0, 0.0, 0x1.bfab08444d4dep-1, 0x1.0153deeecac89p-3}, /* 58 */
    {15774294138356ULL, 0.0, 0.0, 0x1.1fe334b40529cp+0, 0x1.00e65a5fd6b22p-3}, /* 59 */
    {10529437762401ULL, 0.0, 0.0, -0x1.332a45a1acc77p-12, 0x1.00999522d0d66p-3}, /* 60 */
    {6911176651800ULL, 0.0, 0.0, 0x1.ff368c9493a1dp-4, 0x1.0064b9b5b62f2p-3}, /* 61 */
    {4460930422779ULL, 0.0, 0.0, 0x1.ffdf82a18a911p-2, 0x1.0040fabceaddep-3}, /* 62 */
    {30732477244608ULL, 0.0, 0.0, 0x1.7f8f6d7e4478bp-1, 0x1.01c24a06ee1d5p-3}, /* 63 */
};

/* Wedge w accepts the ordered pair U <= V when
 * V <= U + E_w (exp((S'^2 - X^2)/2) - 1), X = w/8 + U/8, S' = (w + 1)/8:
 * 64/(w + 1) where the density is concave (the 6th differs by one ulp),
 * 1/(exp((S'^2 - S^2)/2) - 1) within a few ulps beyond. */
static const double srng_wedge[31] = {
    0x1.0000000000000p+6, 0x1.0000000000000p+5, 0x1.5555555555555p+4, 0x1.0000000000000p+4,
    0x1.999999999999ap+3, 0x1.5555555555555p+3, 0x1.2492492492493p+3, 0x1.0000000000000p+3,
    0x1.c2972992fe518p+2, 0x1.8ff30369d1761p+2, 0x1.66f847d0b6816p+2, 0x1.4521b92096071p+2,
    0x1.28b893c8848a2p+2, 0x1.1088153c15f3fp+2, 0x1.f7614f79bcc0fp+1, 0x1.d318d11740d47p+1,
    0x1.b33b57b21bbf0p+1, 0x1.9706feb95a516p+1, 0x1.7de3cdc8a3f6bp+1, 0x1.6758f8d158983p+1,
    0x1.530545ae48aa8p+1, 0x1.409990e781d58p+1, 0x1.2fd4c8a84bf18p+1, 0x1.2080ee70e5e92p+1,
    0x1.1270d472f03c0p+1, 0x1.057e631455790p+1, 0x1.f3128543afb46p+0, 0x1.dceb9f618c6d3p+0,
    0x1.c8588fafd3151p+0, 0x1.b53042c26b181p+0, 0x1.a34f082ef0dbep+0,
};

/* The wedges and the tail, about 4% of draws: further pairs of uniforms. */
/* Below the least threshold of each wedge (by at least 1e-6, far beyond
 * the rounding of the test), so a pair with V under it is accepted without
 * the exp: the same decisions, fewer expm1 calls. */
static const double srng_wedge_quick[31] = {
    0.501957, 0.758857, 0.849822, 0.899366, 0.932394, 0.957206,
    0.977362, 0.994640, 0.998066, 0.994599, 0.991400, 0.988416,
    0.985597, 0.982907, 0.980319, 0.977814, 0.975377, 0.972996,
    0.970663, 0.968371, 0.966112, 0.963884, 0.961682, 0.959503,
    0.957343, 0.955202, 0.953077, 0.950967, 0.948869, 0.946784,
    0.944709,
};

static double srng_normal_slow(ctools_mt64 *g, int j)
{
    double x;
    if (j == 63)
        for (;;)
        {
            const double a = ctools_mt64_uniform(g), b = ctools_mt64_uniform(g);
            x = sqrt(15.015625 - 2 * CTOOLS_LOG(b));
            if (a * x < 3.875)
                return x;
        }
    const int w = j - 32;
    const double s = w * 0.125, s1 = s + 0.125, e = srng_wedge[w];
    for (;;)
    {
        const double a = ctools_mt64_uniform(g), b = ctools_mt64_uniform(g);
        const double u = a < b ? a : b, v = a < b ? b : a;
        x = s + u / 8;
        if (v <= srng_wedge_quick[w] || v <= u + e * CTOOLS_EXPM1((s1 * s1 - x * x) / 2))
            return x;
    }
}

/* The next tempered word, the index held by the caller (in a register in
 * the loops below; g->mti is current only after srng_sync). */
static CTOOLS_INLINE uint64_t srng_word(ctools_mt64 *g, int *mti)
{
    if (*mti >= CTOOLS_MT64_WORDS)
    {
        ctools_mt64_refill(g);
        *mti = 0;
    }
    return g->out[(*mti)++];
}

static CTOOLS_INLINE double srng_signed(double x, uint64_t sign)
{
    uint64_t bits;
    memcpy(&bits, &x, sizeof(bits));
    bits |= sign; /* x > 0 */
    memcpy(&x, &bits, sizeof(x));
    return x;
}

/* A rectangle without branches the data decide (primary or alias, the
 * top), which cost more than the arithmetic. */
static CTOOLS_INLINE double srng_rectangle(uint64_t sign, int j, uint64_t k)
{
    const double f = ((double)k + 0.5) * 0x1p-52;
    const double top = srng_slot[j].S + 0.125;
    const double xa = srng_slot[j].Y + f * srng_slot[j].Z;
    double xp = srng_slot[j].S + f * srng_slot[j].Q;
    xp = xp > top ? top : xp;
    return srng_signed(k >= srng_slot[j].K ? xa : xp, sign);
}

/* The three words of a draw: the first uniform is below 1/2 exactly when
 * its word's top bit is clear, the slot is the second's top 6 bits, the
 * position the third's top 52. */
static CTOOLS_INLINE double srng_normal(ctools_mt64 *g, int *mti)
{
    uint64_t w0, w1, w2;
    if (CTOOLS_LIKELY(*mti <= CTOOLS_MT64_WORDS - 3))
    {
        w0 = g->out[*mti];
        w1 = g->out[*mti + 1];
        w2 = g->out[*mti + 2];
        *mti += 3;
    }
    else
    {
        w0 = srng_word(g, mti);
        w1 = srng_word(g, mti);
        w2 = srng_word(g, mti);
    }
    const uint64_t sign = w0 & 0x8000000000000000ULL;
    const int j = (int)(w1 >> 58);
    const uint64_t k = w2 >> 12;
    if (CTOOLS_LIKELY(k >= srng_slot[j].K || j < 32))
        return srng_rectangle(sign, j, k);
    g->mti = *mti;
    double x = srng_normal_slow(g, j);
    *mti = g->mti;
    return srng_signed(x, sign);
}

double ctools_srng_normal(ctools_mt64 *g)
{
    int mti = g->mti;
    double x = srng_normal(g, &mti);
    g->mti = mti;
    return x;
}

/* ---- the functions -------------------------------------------------------- */

static double srng_finite(double v, double m) { return isfinite(v) ? v : m; }

int ctools_srng_normal_draws(int kind, double a, double b, double m)
{
    if (kind == CTOOLS_SRNG_NORMAL)
        return 1;
    if (a >= m)
        return 0;
    return kind == CTOOLS_SRNG_NORMAL1 || (b < m && b >= DBL_MIN);
}

static CTOOLS_INLINE double srng_normal_scale(int kind, double a, double b, double z, double m)
{
    if (kind == CTOOLS_SRNG_NORMAL)
        return z;
    /* Stata takes a scale within 2^-42 of 1 as 1 */
    if (kind == CTOOLS_SRNG_NORMAL1 || fabs(b - 1) <= 0x1p-42)
        return srng_finite(a + z, m);
    return srng_finite(a + b * z, m);
}

double ctools_srng_normal_scale(int kind, double a, double b, double z, double m)
{
    return srng_normal_scale(kind, a, b, z, m);
}


/* runiformint(a, b), a and b within +-2^53: as many top bits of a draw as
 * the count floor(b) - floor(a) + 1 needs, an offset t, drawn again until
 * a + t <= b; the result is a + t (a itself, not its floor). Equal floors
 * return floor(b) without drawing. srng_uniformint_bits: the bits, or 0 and
 * the value in *v when nothing is drawn. */
static int srng_uniformint_bits(double a, double b, double m, double *v)
{
    *v = m;
    if (a >= m || b >= m || a < -0x1p53 || a > 0x1p53 || b < -0x1p53 || b > 0x1p53)
        return 0;
    const double fa = floor(a), fb = floor(b);
    if (fb < fa)
        return 0;
    if (fb == fa)
    {
        *v = fb + 0.0; /* +0 for -0, as Stata */
        return 0;
    }
    /* the count is a whole double from 2 to 2^54 (it rounds there) */
    const uint64_t count = (uint64_t)(fb - fa + 1);
    return 64 - __builtin_clzll(count - 1);
}

static double srng_uniformint(ctools_mt64 *g, double a, double b, double m)
{
    double v;
    const int bits = srng_uniformint_bits(a, b, m, &v);
    if (!bits)
        return v;
    do
        v = a + (double)(ctools_mt64_next(g) >> (64 - bits));
    while (!(v <= b));
    return v;
}

/* These distributions take exactly one uniform for valid parameters.
 * Otherwise they return a constant and leave the stream untouched. */
static inline int srng_takes_uniform(int kind, double a, double b, double m, double *constant)
{
    *constant = m;
    switch (kind)
    {
    case CTOOLS_SRNG_UNIFORM2:
        return a < m && b < m && b - a >= 0x1p-51;
    case CTOOLS_SRNG_EXPONENTIAL:
        return a < m && a > 0;
    case CTOOLS_SRNG_LOGISTIC:
        return 1;
    case CTOOLS_SRNG_LOGISTIC1:
        if (a < m && a > 0)
        {
            *constant = 0;
            return a >= DBL_MIN;
        }
        return 0;
    case CTOOLS_SRNG_LOGISTIC2:
        if (a < m && b < m && b > 0)
        {
            *constant = a;
            return b >= DBL_MIN;
        }
        return 0;
    default:
        return 0;
    }
}

static inline double srng_transform(int kind, double a, double b, double m, double u)
{
    if (kind == CTOOLS_SRNG_UNIFORM2)
        return srng_finite((a + u * b) - u * a, m);
    if (kind == CTOOLS_SRNG_EXPONENTIAL)
        return srng_finite(-a * CTOOLS_LOG(u), m);
    const double z = CTOOLS_LOG(u / (1 - u));
    if (kind == CTOOLS_SRNG_LOGISTIC)
        return z;
    return srng_finite(kind == CTOOLS_SRNG_LOGISTIC1 ? a * z : a + b * z, m);
}

double ctools_srng_draw(ctools_mt64 *g, int kind, double a, double b, double m)
{
    double constant;
    switch (kind)
    {
    case CTOOLS_SRNG_UNIFORM:
        return ctools_mt64_uniform(g);
    case CTOOLS_SRNG_UNIFORMINT:
        return srng_uniformint(g, a, b, m);
    case CTOOLS_SRNG_NORMAL:
    case CTOOLS_SRNG_NORMAL1:
    case CTOOLS_SRNG_NORMAL2:
        if (!ctools_srng_normal_draws(kind, a, b, m))
            return kind == CTOOLS_SRNG_NORMAL2 && a < m && b >= 0 && b < m ? a : m;
        return ctools_srng_normal_scale(kind, a, b, ctools_srng_normal(g), m);
    default:
        if (!srng_takes_uniform(kind, a, b, m, &constant))
            return constant;
        return srng_transform(kind, a, b, m, ctools_mt64_uniform(g));
    }
}

void ctools_srng_fill(ctools_mt64 *g, int kind, double a, double b, double m, double *out, int n)
{
    int mti = g->mti;
    switch (kind)
    {
    case CTOOLS_SRNG_UNIFORM:
        /* A span of tempered words can be converted together. Refill only
         * on demand, including when the final word ends a span. */
        for (int i = 0; i < n;)
        {
            if (mti >= CTOOLS_MT64_WORDS)
            {
                ctools_mt64_refill(g);
                mti = 0;
            }
            int count = CTOOLS_MT64_WORDS - mti;
            if (count > n - i)
                count = n - i;
            for (int j = 0; j < count; j++)
                out[i + j] = ((double)(g->out[mti + j] >> 12) + 0.5) * 0x1p-52;
            i += count;
            mti += count;
        }
        g->mti = mti;
        return;
    case CTOOLS_SRNG_NORMAL:
    case CTOOLS_SRNG_NORMAL1:
    case CTOOLS_SRNG_NORMAL2:
        if (!ctools_srng_normal_draws(kind, a, b, m))
            break;
        for (int i = 0; i < n; i++)
            out[i] = srng_normal_scale(kind, a, b, srng_normal(g, &mti), m);
        g->mti = mti;
        return;
    case CTOOLS_SRNG_UNIFORMINT:
    {
        double v;
        const int bits = srng_uniformint_bits(a, b, m, &v);
        if (!bits)
            break;
        /* A rejected candidate leaves the output position unchanged.
         * Keep the scalar draw order without branching on acceptance. */
        for (int i = 0; i < n;)
        {
            v = a + (double)(srng_word(g, &mti) >> (64 - bits));
            out[i] = v;
            i += v <= b;
        }
        g->mti = mti;
        return;
    }
    default:
        break;
    }
    for (int i = 0; i < n; i++)
        out[i] = ctools_srng_draw(g, kind, a, b, m);
}

/* Fixed arguments on a contiguous range. Only the calling thread advances
 * mt64. The per-row logarithms need no generator state. */
void ctools_srng_fill_parallel(ctools_mt64 *g, int kind, double a, double b, double m,
                               double *out, int n, int workers)
{
    double constant;
    if (kind == CTOOLS_SRNG_UNIFORM || kind == CTOOLS_SRNG_UNIFORMINT ||
        (kind >= CTOOLS_SRNG_NORMAL && kind <= CTOOLS_SRNG_NORMAL2))
    {
        ctools_srng_fill(g, kind, a, b, m, out, n);
        return;
    }
    if (!srng_takes_uniform(kind, a, b, m, &constant))
    {
        for (int i = 0; i < n; i++)
            out[i] = constant;
        return;
    }
    ctools_srng_fill(g, CTOOLS_SRNG_UNIFORM, 0, 0, m, out, n);
    (void)workers;
#pragma omp parallel for schedule(dynamic, 4096) num_threads(workers) if(workers > 1)
    for (int i = 0; i < n; i++)
        out[i] = srng_transform(kind, a, b, m, out[i]);
}
