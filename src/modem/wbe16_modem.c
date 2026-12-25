/* SPDX-License-Identifier: GPL-3.0-or-later OR LicenseRef-WBE16-Commercial
 * Copyright (C) 2026 Cristian Termure (YO3TCO) <yo3tco@gmail.com>. See NOTICE and COMMERCIAL.md */
/* WBE16 4FSK modem. See wbe16_modem.h and README.md. */
#include "wbe16_modem.h"
#include "wbe16_tables.h"
#include <string.h>

#define NINFO  127                      /* 109 voice + 8 signalling + CRC-10 */
#define NSTAGE 133                      /* + 6 tail */
#define NCODED 200
#define NUNC   (WBE16_VOICE_BITS - WBE16_CRIT_BITS)
#define L_UNC  NCODED

/* experiment switches; the defaults are the measured best (README) */
#ifndef WBE16_LOCAL_WEIGHT
#define WBE16_LOCAL_WEIGHT 1              /* scale LLRs by the local residual (fades, clicks) */
#endif
#ifndef WBE16_NFLOOR
#define WBE16_NFLOOR 1200                 /* noise floor of that weight, unit^2/16384 */
#endif
#ifndef WBE16_LSH
#define WBE16_LSH 11                      /* LLR scale */
#endif
#ifndef WBE16_EQ_DIV
#define WBE16_EQ_DIV 80                   /* equaliser step */
#endif
#ifndef WBE16_LIST
#define WBE16_LIST 8                     /* paths tried when the best one fails the CRC */
#endif
#ifndef WBE16_LIST_ON
#define WBE16_LIST_ON 1
#endif
#ifndef WBE16_LIST_MAX
#define WBE16_LIST_MAX 130                /* metric distance limit for those paths */
#endif
#ifndef WBE16_MAX_ERRS_NEWSIG
#define WBE16_MAX_ERRS_NEWSIG 6          /* accept an unexpected signalling chunk only on a good frame */
#endif
#ifndef WBE16_CRIT_NUM
#define WBE16_CRIT_NUM 1                  /* scale of the critical soft values */
#define WBE16_CRIT_SH 1
#endif
#ifndef WBE16_REDO
#define WBE16_REDO 1                      /* resolve clicks and decode again when the CRC fails */
#endif
#define WBE16_NOLIST (-10)                /* 'want' = WBE16_NOLIST - chunk: known, but no list search */
#define WBE16_PROBE (-2)                  /* 'want' while searching: unknown, and give up early */
#ifndef WBE16_ASC
#define WBE16_ASC 500                     /* correlation score floor */
#endif
#ifndef WBE16_APASS
#define WBE16_APASS 4                     /* level/offset passes on a new signal */
#endif
#ifndef WBE16_TRIES
#define WBE16_TRIES 2                     /* full decodes per frame time while searching */
#endif
#ifndef WBE16_ACQ_SUM
#define WBE16_ACQ_SUM 19                  /* new signal: most wrong coded bits + wrong sync bits */
#endif
#define WBE16_ACQ_SYNC 6
#ifndef WBE16_BAD_LIMIT
#define WBE16_BAD_LIMIT 5                 /* bad frames in a row before a new search */
#endif

/* unroll and inline here even at -O2: worth about 15 % of the receiver for some 5 kB */
#if defined(__GNUC__) && !defined(__clang__) && !defined(WBE16_SMALL)
#define WBE16_HOT __attribute__((optimize("O3")))
#else
#define WBE16_HOT
#endif
#if defined(__GNUC__) && !defined(__clang__)
#define WBE16_ONE __attribute__((noinline, noclone))
#else
#define WBE16_ONE
#endif

/* Placement. Three groups, each with its own section macro; without one a group goes to .text.
 *   WBE16_COLD_SECTION  transmit, signalling, search, list decoder, soft critical bits, set-up
 *   WBE16_WARM_SECTION  runs once or twice a frame, long loops: little is lost in cached flash
 *   WBE16_RES_SECTION   the click resolver, which jumps between its functions all the time: RAM */
#ifdef __GNUC__
#define WBE16_AT(s) __attribute__((noinline, section(s)))
#else
#define WBE16_AT(s)
#endif
#ifdef WBE16_COLD_SECTION
#define COLD WBE16_AT(WBE16_COLD_SECTION)
#else
#define COLD WBE16_ONE
#endif
#ifdef WBE16_WARM_SECTION
#define WARM WBE16_AT(WBE16_WARM_SECTION)
#else
#define WARM WBE16_ONE
#endif
#ifdef WBE16_RES_SECTION
#define RES WBE16_AT(WBE16_RES_SECTION)
#else
#define RES WBE16_ONE
#endif

static inline int getbit(const uint8_t *p, int i) { return (p[i >> 3] >> (7 - (i & 7))) & 1; }
static inline void putbit(uint8_t *p, int i, int b)
{
    uint8_t m = (uint8_t)(0x80 >> (i & 7));
    if (b) p[i >> 3] |= m; else p[i >> 3] &= (uint8_t)~m;
}
static inline int32_t iabs32(int32_t v) { return v < 0 ? -v : v; }
static inline int32_t clamp32(int32_t v, int32_t m) { return v > m ? m : (v < -m ? -m : v); }

static unsigned par7(unsigned v) { v ^= v >> 4; return (0x6996u >> (v & 15)) & 1u; }

/* Both checks run over the trellis stages in order (st), so that they catch every error burst
 * the convolutional decoder can make up to their length. The stages WBE16_SC.. hold 8 signalling
 * and 10 CRC bits. */
/* CRC-10, x^10+x^9+x^5+x^4+x+1 (0x233), preset all ones, over voice and signalling */
WARM static unsigned crc10(const uint8_t *st)
{
    unsigned c = 0x3FF;
    for (int i = 0; i < NINFO; i++) {
        if (i == WBE16_SC + 8) i += 10;
        unsigned fb = ((c >> 9) & 1u) ^ (unsigned)getbit(st, i);
        c = (c << 1) & 0x3FF;
        if (fb) c ^= 0x233;
    }
    return c;
}
/* CRC-8 0x2F over the voice bits. It masks the signalling chunk on air: a receiver
 * that knows which chunk to expect gets 8 more check bits for nothing. */
WARM static unsigned crc8(const uint8_t *st)
{
    unsigned c = 0xFF;
    for (int i = 0; i < NINFO; i++) {
        if (i == WBE16_SC) i += 18;
        unsigned fb = (c >> 7 & 1u) ^ (unsigned)getbit(st, i);
        c = (c << 1) & 0xFF;
        if (fb) c ^= 0x2F;
    }
    return c;
}
static unsigned field(const uint8_t *st, int at, int n)
{
    unsigned v = 0;
    for (int i = 0; i < n; i++) v = v << 1 | (unsigned)getbit(st, at + i);
    return v;
}
static int crc_holds(const uint8_t *st) { return field(st, WBE16_SC + 8, 10) == crc10(st); }
static unsigned st_sig(const uint8_t *st) { return field(st, WBE16_SC, 8) ^ crc8(st); }

/* ---------- signalling ---------- */
COLD static unsigned crc12_28(uint32_t v)
{
    unsigned c = 0xFFF;
    for (int i = 27; i >= 0; i--) {
        unsigned fb = (c >> 11 ^ v >> i) & 1u;
        c = (c << 1) & 0xFFF;
        if (fb) c ^= 0x80F;
    }
    return c;
}
COLD uint8_t wbe16_slow_chunk(uint8_t mode4, uint32_t id24, unsigned index)
{
    uint32_t v = ((uint32_t)(mode4 & 15) << 24) | (id24 & 0xFFFFFFu);
    unsigned c = crc12_28(v), k = index & 7, d;
    /* 40 bits = v(28) | c(12); chunk k carries bits 39-5k .. 35-5k */
    if (k <= 4) d = v >> (23 - 5 * k) & 31;
    else if (k == 5) d = (v << 2 & 28) | (c >> 10 & 3);
    else d = c >> (k == 6 ? 5 : 0) & 31;
    return (uint8_t)(k << 5 | d);
}
COLD int wbe16_slow_push(wbe16_slow_t *s, int ok, uint8_t chunk, uint8_t *mode4, uint32_t *id24)
{
    for (int i = 0; i < 8; i++) if (s->age[i]) s->age[i]--;
    if (!ok) return 0;
    s->part[chunk >> 5] = chunk & 31; s->age[chunk >> 5] = 32;   /* parts live 32 frames */
    for (int i = 0; i < 8; i++) if (!s->age[i]) return 0;
    uint32_t v = 0;
    for (int i = 0; i < 5; i++) v = v << 5 | s->part[i];
    v = v << 3 | (uint32_t)(s->part[5] >> 2);
    unsigned c = (unsigned)(s->part[5] & 3) << 10 | (unsigned)s->part[6] << 5 | s->part[7];
    if (crc12_28(v) != c) return 0;
    *mode4 = (uint8_t)(v >> 24); *id24 = v & 0xFFFFFFu;
    return 1;
}

/* ---------- encode ---------- */
/* stage order in, the 200 transmitted bits out */
WARM static void conv_encode(const uint8_t *st, uint8_t *coded)
{
    unsigned r = 0; int j = 0;
    memset(coded, 0, NCODED / 8);
    for (int i = 0; i < NSTAGE; i++) {
        r = (r << 1 | (unsigned)getbit(st, i)) & 0x7F;
        if (j < NCODED && wbe16_punct[j] == 2 * i) { if (par7(r & 0x79)) coded[j >> 3] |= (uint8_t)(0x80 >> (j & 7)); j++; }
        if (j < NCODED && wbe16_punct[j] == 2 * i + 1) { if (par7(r & 0x5B)) coded[j >> 3] |= (uint8_t)(0x80 >> (j & 7)); j++; }
    }
}

COLD void wbe16_frame_encode(const uint8_t voice[WBE16_VOICE_BYTES], uint8_t sig, int8_t sym[WBE16_FRAME_SYMS])
{
    uint8_t st[17] = {0}, lg[68] = {0}, ch[WBE16_FRAME_BITS / 8] = {0};
    for (int i = 0; i < WBE16_CRIT_BITS; i++) putbit(st, wbe16_order[i], getbit(voice, i));
    unsigned c = crc8(st) ^ sig;
    for (int i = 0; i < 8; i++) putbit(st, WBE16_SC + i, (int)(c >> (7 - i) & 1u));
    c = crc10(st);
    for (int i = 0; i < 10; i++) putbit(st, WBE16_SC + 8 + i, (int)(c >> (9 - i) & 1u));
    conv_encode(st, lg);
    for (int i = 0; i < NUNC; i++) putbit(lg, L_UNC + i, getbit(voice, WBE16_CRIT_BITS + i));
    for (int i = 0; i < 4; i++) ch[i] = (uint8_t)(WBE16_SYNC_WORD >> (24 - 8 * i));
    for (int i = 0; i < 544; i++) {
        unsigned m = wbe16_map[i], c = m & 0x7FFF;
        if ((unsigned)getbit(lg, i) ^ m >> 15) ch[c >> 3] |= (uint8_t)(0x80 >> (c & 7));
    }
    for (int i = 0; i < WBE16_FRAME_SYMS; i++) {
        int neg = getbit(ch, 2 * i), outer = getbit(ch, 2 * i + 1) ^ (neg & getbit(wbe16_set, i));
        int m = outer ? 3 : 1;
        sym[i] = (int8_t)(neg ? -m : m);
    }
}

/* ---------- decode ---------- */
COLD static uint32_t isqrt32(uint32_t v)
{
    uint32_t r = 0, b = 1u << 30;
    while (b > v) b >>= 2;
    for (; b; b >>= 2) { if (v >= r + b) { v -= r + b; r = (r >> 1) + b; } else r >>= 1; }
    return r;
}

/* parity of the constants below, folded by the compiler */
#define PAR(v) ((((v) >> 6) ^ ((v) >> 5) ^ ((v) >> 4) ^ ((v) >> 3) ^ ((v) >> 2) ^ ((v) >> 1) ^ (v)) & 1)
#define LAB(i) (PAR(2 * (i) & 0x79) * 2 + PAR(2 * (i) & 0x5B))
/* Butterfly i: from states i, i+32 to 2i, 2i+1. Both generators have their end taps set, so the
 * four branch metrics are +-bm. bm is +-(l0+l1) or +-(l0-l1) by the label. */
#define BFLY(i, dd) do { \
        int bm = LAB(i) == 0 || LAB(i) == 3 ? sum : dif, p = a[i], q = a[(i) + 32], u0, u1, v0, v1; \
        if (LAB(i) < 2) { u0 = p + bm; u1 = q - bm; v0 = p - bm; v1 = q + bm; } \
        else { u0 = p - bm; u1 = q + bm; v0 = p + bm; v1 = q - bm; } \
        if (u1 > u0) { u0 = u1; dd |= 1u << (2 * (i) & 31); } \
        if (v1 > v0) { v0 = v1; dd |= 2u << (2 * (i) & 31); } \
        b[2 * (i)] = (int16_t)u0; b[2 * (i) + 1] = (int16_t)v0; } while (0)
#define BFLY4(i, dd) BFLY(i, dd); BFLY(i + 1, dd); BFLY(i + 2, dd); BFLY(i + 3, dd)

/* previous state on the survivor path */
static inline unsigned back(const wbe16_vit_t *w, int t, unsigned s)
{
    return s >> 1 | (w->dec[t][s >> 5] >> (s & 31) & 1u) << 5;
}

/* metric of the branch into state s from the predecessor with top bit hi */
static inline int branch(const int8_t *l, unsigned s, unsigned hi)
{
    const unsigned r = s | hi << 6;
    return (par7(r & 0x79) ? -l[0] : l[0]) + (par7(r & 0x5B) ? -l[1] : l[1]);
}

static inline int32_t slice(int32_t x)                    /* nearest level, WBE16_UNIT scale */
{
    if (x >= 0) return x >= 2 * WBE16_UNIT ? 3 * WBE16_UNIT : WBE16_UNIT;
    return x < -2 * WBE16_UNIT ? -3 * WBE16_UNIT : -WBE16_UNIT;
}

/* LLRs, on-air order: [2i] = sign bit, [2i+1] = coded bit (sign^magnitude) on a set symbol,
 * magnitude bit on a Gray symbol. Positive = bit 0, never 0. */
static inline int llr_of(const int8_t *llr, int j)
{
    unsigned m = wbe16_map[j]; int v = llr[m & 0x7FFF];
    return m >> 15 ? -v : v;
}

/* Forward pass over l[266] (0 where punctured). Keeps the decisions, and if asked the
 * path metrics every 6 stages for soft_critical(). Second use, with s = the states of the best path: dl[t] becomes
 * the margin at which that path won stage t, and nothing is stored. */
WARM static void viterbi(wbe16_vit_t *w, const int8_t *l, const uint8_t *s, int16_t *dl, int keep)
{
    int16_t *a = w->pm[0], *b = w->pm[1];
    for (int i = 0; i < 64; i++) a[i] = -7000;
    a[0] = 0;
    for (int t = 0; t < NSTAGE; t++) {
        const int sum = l[2 * t] + l[2 * t + 1], dif = l[2 * t] - l[2 * t + 1];
        uint32_t d0 = 0, d1 = 0;
        if (s) {
            const unsigned x = s[t + 1], hi = s[t] >> 5;
            dl[t] = (int16_t)(a[s[t]] + branch(l + 2 * t, x, hi) - a[s[t] ^ 32] - branch(l + 2 * t, x, hi ^ 1));
        }
        BFLY4(0, d0); BFLY4(4, d0); BFLY4(8, d0); BFLY4(12, d0);
        BFLY4(16, d1); BFLY4(20, d1); BFLY4(24, d1); BFLY4(28, d1);
        if (!s) {
            w->dec[t][0] = d0; w->dec[t][1] = d1;
            if (keep && t % 6 == 5) memcpy(w->ck[t / 6], b, sizeof w->ck[0]);
        }
        int16_t *x = a; a = b; b = x;
    }
}

/* re-encode, count disagreeing channel bits */
WARM static int recode(const uint8_t *st, const int8_t *cl, uint8_t *re)
{
    int ce = 0;
    conv_encode(st, re);
    for (int j = 0; j < NCODED; j++) ce += (cl[j] < 0) != getbit(re, j);
    return ce;
}

/* CRC-aided list search over the paths that leave the best one once (or twice, apart).
 * Returns the rank of the first path that passes, 0 if none. sig: the signalling chunk the
 * path must carry. */
COLD static int list_search(wbe16_vit_t *w, const int8_t *l, uint8_t *st, unsigned sig)
{
    uint8_t s[NSTAGE + 1]; int16_t dl[NSTAGE];
    struct { int16_t c; int16_t t1, t2; } q[WBE16_LIST]; int n = 0;
    uint8_t mg[NSTAGE];
    s[NSTAGE] = 0;
    for (int t = NSTAGE - 1; t >= 0; t--) s[t] = (uint8_t)back(w, t, s[t + 1]);
    viterbi(w, l, s, dl, 0);
#define PUT(cost, x1, x2) do { int c_ = (cost), k_ = n < WBE16_LIST ? n++ : WBE16_LIST - 1; \
        if (k_ == WBE16_LIST - 1 && n == WBE16_LIST && q[k_].c <= c_ && full) break; \
        while (k_ > 0 && q[k_ - 1].c > c_) { q[k_] = q[k_ - 1]; k_--; } \
        q[k_].c = (int16_t)c_; q[k_].t1 = (int16_t)(x1); q[k_].t2 = (int16_t)(x2); full = n == WBE16_LIST; } while (0)
    int full = 0;
    for (int t = 6; t < NSTAGE; t++) if (dl[t] < WBE16_LIST_MAX) PUT(dl[t], t, -1);
    const int n1 = n;
    int16_t one[WBE16_LIST], c1[WBE16_LIST];
    for (int i = 0; i < n1; i++) {                        /* where each detour comes back */
        int t = q[i].t1, u; unsigned y = s[t] ^ 32u;
        for (u = t; u > 0 && y != s[u]; ) { u--; y = back(w, u, y); }
        one[i] = (int16_t)t; c1[i] = q[i].c; mg[t] = (uint8_t)u;
    }
    for (int i = 0; i < n1; i++) for (int j = 0; j < n1; j++)
        if (one[j] < mg[one[i]] && c1[i] + c1[j] < WBE16_LIST_MAX) PUT(c1[i] + c1[j], one[i], one[j]);
#undef PUT
    for (int i = 0; i < n; i++) {
        int t1 = q[i].t1, t2 = q[i].t2; unsigned y = 0;
        memset(st, 0, 17);
        for (int t = NSTAGE - 1; t >= 0; t--) {
            if (y & 1u) st[t >> 3] |= (uint8_t)(0x80 >> (t & 7));
            y = back(w, t, y);
            if (t == t1 || t == t2) y ^= 32u;
        }
        if (crc_holds(st) && st_sig(st) == sig) return i + 1;
    }
    return 0;
}

/* Max-log a-posteriori values of the info bits: backward pass, joined with the stored forward
 * metrics every 6 stages, where the state holds the last six bits. out in stage order. */
COLD static void soft_critical(wbe16_vit_t *w, const int8_t *l, int8_t *out /*NINFO*/)
{
    int16_t *n = w->pm[0], *b = w->pm[1];
    for (int i = 0; i < 64; i++) n[i] = -7000;
    n[0] = 0;
    for (int t = NSTAGE - 1; t >= 5; t--) {
        if (t % 6 == 5) {                                 /* n is the metric after stage t */
            const int16_t *a = w->ck[t / 6]; int32_t v[64]; int m = 64;
            for (int i = 0; i < 64; i++) v[i] = a[i] + n[i];
            for (int k = 0; k < 6; k++, m >>= 1) {        /* bit k of the state is info bit t-k */
                int32_t m0 = -100000, m1 = -100000;
                for (int i = 0; i < m; i += 2) {
                    const int32_t x = v[i], y = v[i + 1];
                    if (x > m0) m0 = x;
                    if (y > m1) m1 = y;
                    v[i >> 1] = x > y ? x : y;
                }
                if (t - k < NINFO) out[t - k] = (int8_t)clamp32((m0 - m1) * WBE16_CRIT_NUM >> WBE16_CRIT_SH, 127);
            }
        }
        const int sum = l[2 * t] + l[2 * t + 1], dif = l[2 * t] - l[2 * t + 1];
#define BB(i) do { int bm = LAB(i) == 0 || LAB(i) == 3 ? sum : dif, x = n[2 * (i)], y = n[2 * (i) + 1], u0, u1, v0, v1; \
        if (LAB(i) >= 2) bm = -bm; \
        u0 = x + bm; u1 = y - bm; v0 = x - bm; v1 = y + bm; \
        b[i] = (int16_t)(u0 > u1 ? u0 : u1); b[(i) + 32] = (int16_t)(v0 > v1 ? v0 : v1); } while (0)
#define BB4(i) BB(i); BB(i + 1); BB(i + 2); BB(i + 3)
        BB4(0); BB4(4); BB4(8); BB4(12); BB4(16); BB4(20); BB4(24); BB4(28);
        int16_t *x = n; n = b; b = x;
    }
}

/* Stage 1: critical field. want: the signalling chunk this frame should carry, -1 if unknown.
 * soft: fill soft[] on failure too.
 * Returns crc_ok; allow[] gets the levels still possible per symbol (bit t = level 2t-3) once
 * the coded bits are known. */
WARM static int decode_critical(wbe16_frame_t *o, const int8_t *llr, uint8_t *allow, wbe16_vit_t *w, int want, int soft)
{
    const int list = want >= 0;
    if (want <= WBE16_NOLIST) want = WBE16_NOLIST - want;
    uint8_t st[17] = {0}, re[25];
    int8_t cl[NCODED], l[2 * NSTAGE] = {0};
    int errs = 0, ce; unsigned s = 0;
    for (int i = 0; i < 32; i++) errs += (int)(WBE16_SYNC_WORD >> (31 - i) & 1u) != getbit(o->chan, i);
    o->sync_errs = (uint8_t)errs;
    for (int j = 0; j < NCODED; j++) { cl[j] = (int8_t)llr_of(llr, j); l[wbe16_punct[j]] = cl[j]; }
    viterbi(w, l, 0, 0, soft);
    for (int t = NSTAGE - 1; t >= 0; t--) {               /* the tail drives the state to 0 */
        if (s & 1u) st[t >> 3] |= (uint8_t)(0x80 >> (t & 7));
        s = back(w, t, s);
    }
    ce = recode(st, cl, re);
    o->crc_raw = (uint8_t)crc_holds(st);
    o->rank = 0;
    o->crc_ok = o->crc_raw && ce <= (want < 0 || st_sig(st) == (unsigned)want ? WBE16_MAX_CODED_ERRS : WBE16_MAX_ERRS_NEWSIG);
    /* before the click resolver has run, a list search on a bad frame seldom finds anything */
    if (!o->crc_ok && list && WBE16_LIST_ON && (soft || ce <= 20)) {
        uint8_t st2[17];
        const int r = list_search(w, l, st2, (unsigned)want);
        if (r) {
            const int c2 = recode(st2, cl, re);
            if (c2 <= WBE16_MAX_CODED_ERRS) { o->crc_ok = 1; o->rank = (uint8_t)r; ce = c2; memcpy(st, st2, 17); }
        }
    }
    o->coded_errs = (uint8_t)ce;
    /* factor 0.8 measured: Gray bit errors per wrong coded bit */
    o->ber_e4 = (uint16_t)(ce * 8000 / NCODED);
    memset(o->voice, 0, sizeof o->voice);
    for (int i = 0; i < WBE16_CRIT_BITS; i++) if (getbit(st, wbe16_order[i])) o->voice[i >> 3] |= (uint8_t)(0x80 >> (i & 7));
    o->sig = (uint8_t)st_sig(st); o->sig_ok = o->crc_ok;
    if (o->crc_ok) {
        for (int i = 0; i < WBE16_CRIT_BITS; i++) o->soft[i] = getbit(o->voice, i) ? -127 : 127;
        for (int j = 0; j < NCODED; j++) {
            unsigned m = wbe16_map[j], b = (unsigned)getbit(re, j) ^ m >> 15;
            allow[(m & 0x7FFF) >> 1] = b ? 0xA : 0x5;    /* 1: {-1,+3}   0: {-3,+1} */
        }
    } else if (soft) {
        int8_t sf[NINFO];
        soft_critical(w, l, sf);
        for (int i = 0; i < WBE16_CRIT_BITS; i++) {
            /* measured on failed frames: max-log values are about twice too sure there */
            static const uint8_t kx[9] = { 0, 10, 21, 28, 37, 48, 62, 90, 127 }, ky[9] = { 0, 2, 5, 8, 11, 16, 24, 42, 75 };
            int v = sf[wbe16_order[i]], n = 0, u = v < 0 ? -v : v;
            while (n < 7 && u >= kx[n + 1]) n++;
            u = ky[n] + (u - kx[n]) * (ky[n + 1] - ky[n]) / (kx[n + 1] - kx[n]);
            v = v < 0 ? -u : u;
            if (v == 0) v = getbit(o->voice, i) ? -1 : 1;
            o->soft[i] = (int8_t)v;
        }
    }
    return o->crc_ok;
}

/* Stage 2: the unprotected bits, from whatever LLRs are there now. */
WARM static void decode_rest(wbe16_frame_t *o, const int8_t *llr)
{
    for (int i = 0; i < NUNC; i++) {                      /* voice[] beyond the critical bits is zero here */
        int l = llr_of(llr, L_UNC + i), k = WBE16_CRIT_BITS + i;
        o->soft[k] = (int8_t)l;
        if (l < 0) o->voice[k >> 3] |= (uint8_t)(0x80 >> (k & 7));
    }
}

/* residual energy, capped, >>6: one symbol unit squared = 16384 */
#define RES_CAP 1500
static inline int32_t cap2(int32_t e) { e = clamp32(e, RES_CAP); return e * e >> 6; }
#define HW 4                                              /* half window of the local noise estimate */

static inline void wl_sat(int32_t *l, int32_t wgt, int neg)   /* scale, saturate, keep the hard decision's sign */
{
    *l = clamp32(*l * wgt >> 11, 63);
    if (neg) { if (*l >= 0) *l = -1; } else if (*l <= 0) *l = 1;
}

/* LLRs of one symbol-by-symbol (memoryless) detector; the demodulator below does better. */
COLD void wbe16_frame_decode(const int16_t sx[WBE16_FRAME_SYMS], wbe16_frame_t *o, wbe16_dec_work_t *w)
{
    uint32_t tot = 0; int32_t win = 0;
#define RES2(i) (((i) < 0 || (i) >= WBE16_FRAME_SYMS) ? 0 : cap2(sx[i] - slice(sx[i])))
    for (int i = 0; i < HW; i++) win += RES2(i);
    for (int i = 0; i < WBE16_FRAME_SYMS; i++) {
        int32_t x = clamp32(sx[i], 8191), ax = iabs32(x);
        tot += (uint32_t)RES2(i);
        win += RES2(i + HW) - RES2(i - HW - 1);
        putbit(o->chan, 2 * i, x < 0);
        putbit(o->chan, 2 * i + 1, ax >= 2 * WBE16_UNIT);
        int32_t wgt = WBE16_LOCAL_WEIGHT ? (int32_t)(9 * 16384 * 8) / (win + 9 * 600) : 64;   /* <= 218 */
        int32_t ls = x, lm = 2 * WBE16_UNIT - ax;
        if (getbit(wbe16_set, i)) {                         /* distance difference between the subsets */
            lm = lm > 0 ? (ax < WBE16_UNIT ? ax : lm) : (ax > 3 * WBE16_UNIT ? WBE16_UNIT : -lm);
            int c = (x < 0) ^ (ax >= 2 * WBE16_UNIT);
            if (c) lm = -lm;
            wl_sat(&lm, wgt, c);
        } else wl_sat(&lm, wgt, ax >= 2 * WBE16_UNIT);
        wl_sat(&ls, wgt, x < 0);
        w->llr[2 * i] = (int8_t)ls; w->llr[2 * i + 1] = (int8_t)lm;
    }
#undef RES2
    o->evm = (uint16_t)isqrt32((tot / WBE16_FRAME_SYMS) << 6);
    if (decode_critical(o, w->llr, w->allow, &w->v, -1, 1)) {
        for (int i = WBE16_SYNC_SYMS; i < WBE16_FRAME_SYMS; i++) {
            if (!getbit(wbe16_set, i)) continue;
            int32_t x = clamp32(sx[i], 8191), l = x + (w->allow[i] == 0xA ? -WBE16_UNIT : WBE16_UNIT);
            l = clamp32(l >> 4, 127);
            if (l == 0) l = x < 0 ? -1 : 1;
            w->llr[2 * i] = (int8_t)l;
        }
    }
    decode_rest(o, w->llr);
}

/* ---------- demodulator ---------- */
#define SYMSTEP 109227                  /* 5/3 sample, Q16 (0.3 ppm high) */
#define TB  7                           /* taps before the sampling instant */
#define GUARD 20                        /* samples kept before symbol 0 */
#define AFTER 495                       /* samples needed after floor(pos) */

COLD void wbe16_demod_init(wbe16_demod_t *d, int bank, int adaptive_eq)
{
    memset(d, 0, sizeof *d);
    d->bank = (uint8_t)bank; d->eq_on = (uint8_t)(adaptive_eq != 0);
    d->eq[WBE16_NEQ / 2] = 16384;
    d->pos = GUARD << 16;
}

/* Work account, estimated CPU cycles. A push of n samples pays for its share of WBE16_LOAD_MAX, and
 * a waiting frame that would overdraw the account is left for the next push. A single frame full of
 * clicks gets fewer searches. */
#ifndef WBE16_LOAD_MAX
#define WBE16_LOAD_MAX 1900000
#endif
#define FULL(d) ((d)->n > WBE16_BUF - WBE16_FRAME_SAMPLES)   /* no room for the next push */
/* what a part needs at least */
#ifndef WBE16_LOAD_FRONT
#define WBE16_LOAD_FRONT 700000           /* demodulation, first decoding */
#define WBE16_LOAD_LAST 400000            /* second detection */
#define WBE16_LOAD_MID 600000             /* click search with all levels open */
#define WBE16_LOAD_BACK 700000            /* decoding again, second detection */
#endif
#define WBE16_LOAD_TRY 1700000            /* two attempts on a new signal */

WARM int wbe16_demod_push(wbe16_demod_t *d, const int16_t *s, int n)
{
    int room = WBE16_BUF - d->n;
    if (n > room) n = room;
    memcpy(d->buf + d->n, s, (size_t)n * sizeof *s);
    d->n += n;
    d->load -= n * (WBE16_LOAD_MAX / WBE16_FRAME_SAMPLES);
    if (d->load < 0) d->load = 0;
    return n;
}

WARM static void drop(wbe16_demod_t *d, int k)
{
    k &= ~1;                                              /* keeps the copy word aligned */
    if (k <= 0) return;
    memmove(d->buf, d->buf + k, (size_t)(d->n - k) * sizeof d->buf[0]);
    d->n -= k; d->base += (uint32_t)k; d->pos -= (int32_t)k << 16;
}

/* matched/equalising interpolation at Q16 time t, result in Q4 counts */
static inline int32_t interp(const wbe16_demod_t *d, int32_t t)
{
    t += 2048;
    const int16_t *x = d->buf + (t >> 16) - TB;
    const int16_t *h = wbe16_bank[d->bank][t >> 12 & 15];
    int32_t a = 0;
    for (int k = 0; k < WBE16_NTAP; k++) a += (int32_t)h[k] * x[k];
    return a >> 10;
}

static inline int sync_sign(int i) { return (WBE16_SYNC_WORD >> (31 - 2 * i) & 1u) ? -1 : 1; }

/* ---- noise-predictive sequence detector ----
 * FM discriminator noise has a spectrum rising as f^2, so after the matched filter
 * neighbouring symbols carry strongly negatively correlated noise (rho1 about -0.56).
 * A 4-state Viterbi search with a per-survivor linear noise predictor uses that. */
#define NP 4
static const int16_t np_p[NP] = { -3645, -2580, -1638, -737 };   /* Q12: -.89 -.63 -.40 -.18 */

static inline int lev(int s) { return 2 * s - 3; }               /* 0..3 -> -3..3 */

/* Clicks: when noise carries the phase once round the origin the discriminator emits an
 * impulse of exactly one cycle = 6 symbol units (levels are 1/6 cycle per unit), landing in
 * one symbol or split over two. The search may explain a residual as such a click:
 *   whole click: subtract +-6 at a cost WBE16_CLICK;
 *   split click: take any share here at cost WBE16_CLICK2 and expect the rest in the next symbol.
 * States 0..3: last level; 4..7: same with the second half of a click pending. */
#ifndef WBE16_CLICK
#define WBE16_CLICK  10000                /* unit^2 = 4096 */
#endif
#ifndef WBE16_CLICK2
#define WBE16_CLICK2 12000
#endif
#ifndef CYC
#define CYC (6 * WBE16_UNIT)
#endif
#ifndef WBE16_CAP1
#define WBE16_CAP1 1000                   /* LLR ceilings, unit^2 = 256 */
#define WBE16_CAP2 200
#endif
#define MINF (1 << 28)
#ifndef WBE16_PRUNE
#define WBE16_PRUNE 7000                 /* survivors this much worse than the best are dropped */
#endif

/* noise history of a survivor: h0 = last two values (newest low), h1 = the two before */
static inline int32_t predict(uint32_t h0, uint32_t h1)
{
    return (np_p[0] * (int16_t)h0 + np_p[1] * ((int32_t)h0 >> 16)
          + np_p[2] * (int16_t)h1 + np_p[3] * ((int32_t)h1 >> 16)) >> 12;
}
/* |v| stays below 37000 here: |x| <= 10239, level 3072, prediction 17203, pending 5990 */
static inline int32_t sq(int32_t v) { return v * v >> 8; }

typedef struct { int32_t m; uint32_t h0, h1; } surv_t;

WARM WBE16_HOT static void seq_first(wbe16_demod_t *d)
{
    surv_t st[2][4], *a = st[0], *b = st[1];
    int idx[4] = { 0, 1, 2, 3 }, na = 4;                  /* live survivors */
    memset(st, 0, sizeof st);
    for (int i = 0; i < WBE16_FRAME_SYMS; i++) {
        int32_t base[4], am[4], nn[4], m[4], mn = MINF; unsigned tb = 0;
        const int32_t x = d->x[i]; int al = d->s->allow[i];
        for (int j = 0; j < na; j++) {
            const surv_t *q = &a[idx[j]];
            am[j] = q->m; base[j] = x - predict(q->h0, q->h1);
        }
        for (int t = 0; t < 4; t++, al >>= 1) {
            m[t] = MINF;
            if (!(al & 1)) continue;
            const int32_t lv = lev(t) * WBE16_UNIT;
            int32_t m0 = MINF; int b0 = 0, k0 = 0;
            for (int j = 0; j < na; j++) {
                int32_t v = base[j] - lv, u = iabs32(v), c;
                /* no residual this large survives without a click */
                if (u <= 4 * WBE16_UNIT) { c = am[j] + sq(u); if (c < m0) { m0 = c; b0 = j; k0 = 0; } }
                if (u > 3 * WBE16_UNIT) {
                    c = am[j] + WBE16_CLICK + sq(u - CYC);
                    if (c < m0) { m0 = c; b0 = j; k0 = v > 0 ? CYC : -CYC; }
                }
            }
            if (m0 >= MINF) {                             /* everything was beyond the limit */
                m0 = am[0] + sq(4 * WBE16_UNIT); b0 = 0; k0 = 0;
            }
            m[t] = m0; nn[t] = x - lv - k0;
            if (m0 < mn) mn = m0;
            tb |= (unsigned)idx[b0] << (2 * t);
        }
        d->s->tb[i] = (uint8_t)tb;
        /* build only the survivors that will be used */
        const int32_t lim = mn + WBE16_PRUNE; int k = 0;
        for (int s = 0; s < 4; s++) {
            if (m[s] > lim) continue;
            const surv_t *q = &a[tb >> (2 * s) & 3]; surv_t *r = &b[s];
            r->m = m[s] - mn;
            r->h1 = q->h1 << 16 | q->h0 >> 16;
            r->h0 = q->h0 << 16 | (uint16_t)clamp32(nn[s], 8191);
            idx[k++] = s;
        }
        na = k;
        surv_t *y = a; a = b; b = y;
    }
    int s = idx[0];
    for (int j = 1; j < na; j++) if (a[idx[j]].m < a[s].m) s = idx[j];
    for (int i = WBE16_FRAME_SYMS - 1; i >= 0; i--) { d->dec[i] = (int8_t)lev(s); s = d->s->tb[i] >> (2 * s) & 3; }
    /* innovations along the chosen path, clicks removed; clk[i]=1 where one was used */
    uint32_t h0 = 0, h1 = 0;
    for (int i = 0; i < WBE16_FRAME_SYMS; i++) {
        int32_t e = d->x[i] - d->dec[i] * WBE16_UNIT, v = e - predict(h0, h1), n = e;
        d->clk[i] = 0;
        if (iabs32(v) > 3 * WBE16_UNIT) {
            int32_t k = v > 0 ? CYC : -CYC;
            if (WBE16_CLICK + sq(v - k) < sq(v)) { n = e - k; v -= k; d->clk[i] = 1; }
        }
        h1 = h1 << 16 | h0 >> 16; h0 = h0 << 16 | (uint16_t)clamp32(n, 8191);
        d->s->inn[i] = (int16_t)clamp32(v, 16383);
    }
}

/* Soft output: cheapest competing path among the short error events "symbol i off by e"
 * and "symbols i, i+1 off by e, -e" (the dominant one with this noise). With w the whitening
 * filter (1, -p): E1 = sum w^2, E2 the same for w(k)-w(k-1), c1 = sum w(k) inn(i+k), and the
 * pair correlation is c1(i) - c1(i+1). Metric change e^2 E - 2 e c, Q8.
 *   stage 1: only what the critical field needs, the coded bits of the set symbols
 *   stage 2: sign bits of the set symbols, both bits of the Gray symbols */
#define E1 607                                            /* (4096^2+3645^2+2580^2+1638^2+737^2) / 65536, terms floored */
#define E2 309

static inline int in_set(uint8_t al, int lv) { return lv >= -3 && lv <= 3 && (al >> ((lv + 3) >> 1) & 1); }

WARM WBE16_HOT static void seq_soft(wbe16_demod_t *d, wbe16_frame_t *o)
{
    const int8_t *dec = d->dec; const int16_t *q = d->s->inn;
    int8_t *llr = d->llr;
    int32_t *en = d->s->u.r.z;                                   /* z is not needed any more */
    int32_t win = 0, c2p = 0, dp = 9, c1; uint32_t tot = 0;
    memset(d->s->inn + WBE16_FRAME_SYMS, 0, sizeof(int16_t) * (NP + 1));
    for (int i = 0; i < WBE16_FRAME_SYMS; i++) { en[i] = cap2(q[i]); tot += (uint32_t)en[i]; }
    o->evm = (uint16_t)isqrt32((tot / WBE16_FRAME_SYMS) << 6);
    for (int i = 0; i < WBE16_FRAME_SYMS; i += 4) {         /* hard decisions, 4 symbols a byte */
        unsigned v = 0;
        for (int k = i; k < i + 4; k++) {
            int t = dec[k];
            if (k < WBE16_SYNC_SYMS) t = slice(d->x[k]) >> 10;   /* known to the search: report the slicer */
            v = v << 2 | (unsigned)(t < 0) << 1 | (unsigned)(t == 3 || t == -3);
        }
        o->chan[i >> 2] = (uint8_t)v;
    }
#define CORR(i) (4096 * (q[i] >> 2) + 3645 * (q[(i) + 1] >> 2) + 2580 * (q[(i) + 2] >> 2) \
                 + 1638 * (q[(i) + 3] >> 2) + 737 * (q[(i) + 4] >> 2))
    for (int i = WBE16_SYNC_SYMS - HW - 1; i < WBE16_SYNC_SYMS + HW; i++) win += en[i];
    c1 = CORR(WBE16_SYNC_SYMS);
    for (int i = WBE16_SYNC_SYMS; i < WBE16_FRAME_SYMS; i++) {
        const int32_t c1n = i + 1 < WBE16_FRAME_SYMS ? CORR(i + 1) : 0;
        const int32_t cs = c1 >> 12, c2 = (c1 - c1n) >> 12, dn = dec[i];
        const int32_t dx = i + 1 < WBE16_FRAME_SYMS ? dec[i + 1] : 9;
        c1 = c1n;
        win += (i + HW < WBE16_FRAME_SYMS ? en[i + HW] : 0) - en[i - HW - 1];
        if (getbit(wbe16_set, i)) {
            const int neg = dn < 0, outer = dn == 3 || dn == -3;
            /* off by +-2: all levels are open; a hidden click (off by 6) caps the outer ones */
            int32_t bm = d->clk[i] ? WBE16_CAP2 : outer ? WBE16_CAP1 : 8191;
            for (int e = -2; e <= 2; e += 4) {
                if (dn + e > 3 || dn + e < -3) continue;
                const int32_t e2c = 2 * e;
                int32_t v = 4 * E1 - e2c * cs;
                if (v < bm) bm = v;
                if (dx - e <= 3 && dx - e >= -3 && (v = 4 * E2 - e2c * c2) < bm) bm = v;
                if (dp - e <= 3 && dp - e >= -3 && (v = 4 * E2 + e2c * c2p) < bm) bm = v;
            }
            /* weight by the local innovation energy (1 unit^2 = 16384) */
            const int32_t wgt = WBE16_LOCAL_WEIGHT ? (int32_t)(9 * 16384 * 8) / (win + 9 * WBE16_NFLOOR) : 128;
            bm = bm * wgt >> WBE16_LSH; bm = bm > 127 ? 127 : bm < 1 ? 1 : bm;
            llr[2 * i + 1] = (int8_t)(outer ^ neg ? -bm : bm);
        }
        c2p = c2; dp = dn;
    }
}

/* ---- half-symbol click resolver ----
 * Works on the residual at two samples a symbol, whitened. A click there is a known pulse of
 * exactly one cycle, sharper than a symbol, so "+3 hit by a click" and "-3" no longer look the
 * same. For each pair of neighbouring symbols it compares all still possible level changes, each
 * with no click or one click (9 places, 2 signs), corrects the decisions where another
 * explanation is better, and derives the soft values from the metric distances. */
#ifndef WBE16_RPEN
#define WBE16_RPEN 5                      /* cost of a click, in noise variances */
#endif
#ifndef WBE16_RNF
#define WBE16_RNF 26                      /* floor of the noise estimate, unit^2 Q8 */
#endif
#ifndef WBE16_RTH
#define WBE16_RTH 8                       /* energy that makes a place worth a click search */
#endif
#ifndef WBE16_RPASS
#define WBE16_RPASS 4
#endif
#ifndef WBE16_RHOPELESS
#define WBE16_RHOPELESS 550               /* noise level (deep fade) from which on nothing is searched */
#endif
#define EP0 16                                            /* ep[] index of half-sample 0 */

/* residual energy, correlations and noise level around symbols k0..k1 */
RES WBE16_HOT static void res_scan(wbe16_demod_t *d, int k0, int k1)
{
    if (k0 < WBE16_SYNC_SYMS - 1) k0 = WBE16_SYNC_SYMS - 1;
    if (k1 > WBE16_FRAME_SYMS - 1) k1 = WBE16_FRAME_SYMS - 1;
    int32_t loc = 0, qe = 0;
    int32_t e2[32];                                       /* energies Q8 (< 2^18) of the last half-samples, a ring */
#define E2Q(n) e2[(n) & 31]
#define FILL(n) (E2Q(n) = ((int32_t)d->s->ep[EP0 + (n)] >> 3) * (d->s->ep[EP0 + (n)] >> 3) >> 6)
#define LIM4(v) ((v) > 1024 ? 1024 : (v))
    for (int n = 2 * k0 - 10; n < 2 * k0 + 8; n++) { const int32_t v = FILL(n); loc += LIM4(v); if (n >= 2 * k0 - 5 && n < 2 * k0 + 4) qe += v; }
    for (int k = k0; k <= k1; k++) {
        const int16_t *e = d->s->ep + EP0 + 2 * k + WBE16_GL;
        int32_t v, g = 0;
        for (int i = 0; i < 2; i++) {                     /* loc: 2k-8..2k+9, qe: 2k-3..2k+5 */
            v = FILL(2 * k + 8 + i); loc += LIM4(v); v = E2Q(2 * k - 10 + i); loc -= LIM4(v);
            qe += E2Q(2 * k + 4 + i) - E2Q(2 * k - 5 + i);
        }
        for (int i = 0; i < WBE16_GN; i++) g += wbe16_tg[i] * e[i];
        d->s->u.r.z[k] = g >> 13;
        v = (loc * 57 >> 10) + WBE16_RNF;                   /* 57/1024 = 1/18 */
        d->s->u.r.rl[k] = (int16_t)v;
        if (qe > WBE16_RTH * v && v < WBE16_RHOPELESS) d->s->tb[k] |= 1; else d->s->tb[k] &= (uint8_t)~1u;
    }
}

RES static void res_add(wbe16_demod_t *d, int k, int e)         /* symbol k changes by e */
{
    d->s->cck = -9;
    int16_t *p = d->s->ep + EP0 + 2 * k + WBE16_GL;
    for (int i = 0; i < WBE16_GN; i++) p[i] = (int16_t)clamp32(p[i] - (e * wbe16_tg[i] >> 1), 32767);
}
/* clk[k]: 0, or 1 + j + 16 (sign < 0) */
RES static void res_click(int16_t *ep, int k, int c, int dir) /* dir 1: put it into the model, -1: take it out */
{
    const int j = (c & 15) - 1; const int16_t *t = wbe16_tc[j & 1];
    int16_t *p = ep + 2 * k - 1 + (j >> 1) + WBE16_CL;
    if (c & 16) dir = -dir;
    for (int i = 0; i < WBE16_CN; i++) p[i] = (int16_t)clamp32(p[i] - dir * 4 * t[i], 32767);
}

typedef struct { int32_t best, cur, keep, flip[2][2]; int e0, e1, c, ck; } win_t;

/* All explanations of symbols k, k+1. flip[q][0]: sign of symbol k+q differs; flip[q][1]: its
 * coded bit (set symbol) or magnitude bit (Gray) differs. soft = 0: only best is wanted. */
RES static void res_window(wbe16_demod_t *d, int k, win_t *o, int soft)
{
    const int32_t L = d->s->u.r.rl[k], pen = WBE16_RPEN * L;
    int32_t g0 = d->s->u.r.z[k], g1 = k + 1 < WBE16_FRAME_SYMS ? d->s->u.r.z[k + 1] : 0, neg[9], pos[9], qn = MINF, qp = MINF;
    int16_t tmp[40]; const int16_t *ep = d->s->ep + EP0; int susp = d->s->tb[k] & 1, ck = -1, cn = 0, cp = 0;
    o->cur = 0;
    d->load += d->s->allow[k < 17 ? 17 : k] == 15 && d->s->allow[k < 18 ? 18 : k - 1] == 15 ? 4700 : 3300;
    if (k > 0 && d->clk[k - 1]) ck = k - 1;
    if (k + 1 < WBE16_FRAME_SYMS && d->clk[k + 1] && ck < 0) ck = k + 1;
    if (d->clk[k]) ck = k;
    if (ck >= 0) {                                        /* judge without the click placed here before */
        const int j = (d->clk[ck] & 15) - 1;
        const int16_t *t = wbe16_tc[j & 1], *e; int32_t v = 0;
        memcpy(tmp, ep + 2 * k - 12, sizeof tmp);
        res_click(tmp + 12 - 2 * k, ck, d->clk[ck], -1);
        ep = tmp + 12 - 2 * k; susp = 1;
        e = ep + 2 * ck - 1 + (j >> 1) + WBE16_CL;
        for (int i = 0; i < WBE16_CN; i++) v += t[i] * e[i];
        v >>= 10;
        o->cur = wbe16_ec[j] + (d->clk[ck] & 16 ? 2 * v : -2 * v) + pen;
        g0 = g1 = 0;
        for (int i = 0; i < WBE16_GN; i++) { g0 += wbe16_tg[i] * ep[2 * k + WBE16_GL + i]; g1 += wbe16_tg[i] * ep[2 * k + 2 + WBE16_GL + i]; }
        g0 >>= 13; g1 >>= 13;
    }
    int32_t *cc = d->s->cc; int j0 = 0;
    if (susp) {                                           /* places 4..8 of the window before are 0..4 here */
        if (ck < 0 && d->s->cck == k - 1) { for (int j = 0; j < 5; j++) cc[j] = cc[j + 4]; j0 = 5; }
        d->s->cck = ck < 0 ? k : -9;
    }
    if (susp) for (int j = 0; j < 9; j++) {               /* cost of a click alone, both signs */
        if (j >= j0) {
            const int16_t *t = wbe16_tc[j & 1], *e = ep + 2 * k - 1 + (j >> 1) + WBE16_CL;
            cc[j] = 2 * ((t[0] * e[0] + t[1] * e[1] + t[2] * e[2] + t[3] * e[3] + t[4] * e[4] + t[5] * e[5]
                   + t[6] * e[6] + t[7] * e[7] + t[8] * e[8] + t[9] * e[9] + t[10] * e[10] + t[11] * e[11]) >> 10);
        }
        const int32_t v = cc[j];
        pos[j] = pen + wbe16_ec[j] - v; neg[j] = pen + wbe16_ec[j] + v;
        if (pos[j] < qp) { qp = pos[j]; cp = 1 + j; }
        if (neg[j] < qn) { qn = neg[j]; cn = 17 + j; }
    }
    const int d0 = d->dec[k], d1 = k + 1 < WBE16_FRAME_SYMS ? d->dec[k + 1] : 3;
    const int a0 = k < WBE16_SYNC_SYMS ? 0 : d->s->allow[k], a1 = k + 1 < WBE16_FRAME_SYMS ? d->s->allow[k + 1] : 0;
    const int s0 = getbit(wbe16_set, k), s1 = k + 1 < WBE16_FRAME_SYMS ? getbit(wbe16_set, k + 1) : 0;
    /* no level change */
    o->ck = ck; o->e0 = o->e1 = o->c = 0; o->keep = 0;
    if (qp < 0) { o->keep = qp; o->c = cp; }
    if (qn < o->keep) { o->keep = qn; o->c = cn; }
    o->best = o->keep;
    o->flip[0][0] = o->flip[0][1] = o->flip[1][0] = o->flip[1][1] = MINF;
    /* the levels each symbol can still take, itself first: change, and which bits differ */
    int8_t c0[4], c1[4]; uint8_t f0[4], f1[4]; int n0 = 1, n1 = 1;
    c0[0] = c1[0] = 0; f0[0] = f1[0] = 0;
#define ALT(dn, al, st, c, f, n) for (int t = -3; t <= 3; t += 2) if (t != (dn) && (al) >> ((t + 3) >> 1) & 1) { \
        c[n] = (int8_t)(t - (dn)); \
        f[n] = (uint8_t)(((t ^ (dn)) < 0) | ((st) ? ((t - (dn)) & 2) != 0 : iabs32(t) != iabs32(dn)) << 1); n++; }
    ALT(d0, a0, s0, c0, f0, n0)
    ALT(d1, a1, s1, c1, f1, n1)
#undef ALT
    for (int i = 0; i < n0; i++) {
        const int e0 = c0[i];
        const int32_t b0 = e0 * (e0 * WBE16_EG0 - 2 * g0), x0 = 2 * (e0 * WBE16_EG1 - g1);
        for (int q1 = !i; q1 < n1; q1++) {
            const int e1 = c1[q1], es = e0 + e1;
            int32_t J = b0 + e1 * (e1 * WBE16_EG0 + x0); int c = 0;
            if (susp && es <= 8 && es >= -8) {            /* a click is worth 6: 10 or 12 cannot hide one */
                const int p = es < 0 || (!es && qp < qn); const int32_t *q = p ? pos : neg;
                const int16_t *x = wbe16_xe[p ? (e0 >> 1) * 7 + (e1 >> 1) + 24 : 24 - (e0 >> 1) * 7 - (e1 >> 1)];
                int32_t top = soft ? 70 * L : o->best;    /* beyond this it changes nothing */
                if (J < top) top = J;
                if ((p ? qp : qn) + 2 * x[9] < top - J) {
                    int32_t m = 0;
#define CLK(j) do { const int32_t w = q[j] + 2 * x[j]; if (w < m) { m = w; c = 1 + j; } } while (0)
                    CLK(0); CLK(1); CLK(2); CLK(3); CLK(4); CLK(5); CLK(6); CLK(7); CLK(8);
#undef CLK
                    J += m;
                    if (c && !p) c += 16;
                }
            }
            if (J < o->best) { o->best = J; o->e0 = e0; o->e1 = e1; o->c = c; }
            if (!soft) continue;
            if (f0[i] & 1 && J < o->flip[0][0]) o->flip[0][0] = J;
            if (f0[i] & 2 && J < o->flip[0][1]) o->flip[0][1] = J;
            if (f1[q1] & 1 && J < o->flip[1][0]) o->flip[1][0] = J;
            if (f1[q1] & 2 && J < o->flip[1][1]) o->flip[1][1] = J;
        }
    }
}

static inline int res_plain(const wbe16_demod_t *d, int k)  /* window k holds nothing about clicks */
{
    return !(d->s->tb[k] & 1) && !d->clk[k] && !d->clk[k - 1] && (k + 1 >= WBE16_FRAME_SYMS || !d->clk[k + 1]);
}

/* Without clicks the neighbours count separately: distance of each other level of symbol k, each
 * neighbour joining in where that helps. lside/rside: windows k-1 and k are plain. */
RES WBE16_HOT static void res_soft_plain(const wbe16_demod_t *d, int k, int lside, int rside, int32_t *fs, int32_t *fm)
{
    const int d0 = d->dec[k], a0 = d->s->allow[k], s0 = getbit(wbe16_set, k);
    const int32_t g0 = 2 * d->s->u.r.z[k];
    *fs = *fm = MINF;
    for (int t0 = -3; t0 <= 3; t0 += 2) {
        const int e0 = t0 - d0;
        if (!e0 || !(a0 >> ((t0 + 3) >> 1) & 1)) continue;
        const int32_t x = 2 * e0 * WBE16_EG1; int32_t J = e0 * (e0 * WBE16_EG0 - g0), add = 0;
        for (int q = lside ? k - 1 : k + 1; q <= (rside ? k + 1 : k - 1); q += 2) {
            if (q >= WBE16_FRAME_SYMS || q < WBE16_SYNC_SYMS) continue;
            const int aq = d->s->allow[q] << 4 >> ((d->dec[q] + 3) >> 1);   /* bit 4: its own level */
            const int32_t gq = x - 2 * d->s->u.r.z[q], u = iabs32(gq);
            if (u <= 2 * WBE16_EG0) continue;               /* m steps of 2 the right way give 2m (2m EG0 - u) */
            int32_t best = 0;
            for (int m = 1; m <= 3 && 2 * m * WBE16_EG0 < u; m++)
                if (aq >> (gq > 0 ? 4 - m : 4 + m) & 1) { const int32_t v = 2 * m * (2 * m * WBE16_EG0 - u); if (v < best) best = v; }
            add += best;
        }
        J += add;
        if ((t0 ^ d0) < 0 && J < *fs) *fs = J;
        if ((s0 ? e0 & 2 : iabs32(t0) != iabs32(d0)) && J < *fm) *fm = J;
    }
}

/* Calibration: metric distance and noise level to 12 ln((1-P)/P), bilinear in a measured table
 * (tools/fit_soft.py). */
static int soft_map(int type, int32_t v, int j, int32_t fl)
{
    int i = WBE16_SR - 2;
    if (v >= wbe16_sr[WBE16_SR - 1]) v = wbe16_sr[WBE16_SR - 1];
    else if (v < 60) i = v * 43 >> 9;                     /* the first knots are 12 apart */
    else for (i = 5; v >= wbe16_sr[i + 1]; ) i++;
    const int32_t fv = (v - wbe16_sr[i]) * wbe16_si[i] >> 10;
    const int8_t *a = wbe16_soft[type][j], *b = wbe16_soft[type][j + 1];
    const int32_t p = a[i] * 64 + (a[i + 1] - a[i]) * fv, q = b[i] * 64 + (b[i + 1] - b[i]) * fv, r = (p * 64 + (q - p) * fl + 2048) >> 12;
    return r > 127 ? 127 : r < 1 ? 1 : (int)r;
}

WARM WBE16_HOT static void res_start(wbe16_demod_t *d)
{
    const int16_t *half = d->half;                        /* samples midway between the symbols, same scale as x */
    int16_t *r = d->s->u.r.tmp;                          /* residual before whitening */
    const int8_t *dec = d->dec;
#define DEC(k) ((k) < 0 ? 0 : (k) < WBE16_FRAME_SYMS ? dec[k] : 3 * sync_sign((k) - WBE16_FRAME_SYMS))
    for (int k = 0; k < WBE16_FRAME_SYMS; k++) {
        r[2 * k] = (int16_t)(d->x[k] - dec[k] * WBE16_UNIT);
        r[2 * k + 1] = (int16_t)(half[k] - wbe16_rc[0] * (DEC(k) + DEC(k + 1)) - wbe16_rc[1] * (DEC(k - 1) + DEC(k + 2))
                                 - wbe16_rc[2] * (DEC(k - 2) + DEC(k + 3)) - wbe16_rc[3] * (DEC(k - 3) + DEC(k + 4)));
    }
    memset(d->s->ep, 0, sizeof d->s->ep);
    for (int n = 8; n < 2 * WBE16_FRAME_SYMS; n++) {
        int32_t v = 0;
        for (int i = 0; i < WBE16_NW; i++) v += wbe16_white[i] * r[n - i];
        d->s->ep[EP0 + n] = (int16_t)clamp32(v >> 12, 32767);
    }
    d->s->cck = -9;
}

/* Uses x, half, dec and allow, corrects dec,
 * writes both LLRs of every payload symbol. again: carry on from the last call, dec was changed
 * where bit 2 of tb is set. */
RES static void resolve(wbe16_demod_t *d, int open, int again)
{
    /* room for the soft values; and for the rest of the frame, if that cannot wait */
    const int32_t lim = WBE16_LOAD_MAX - 250000 - (open && FULL(d) ? WBE16_LOAD_BACK : 0);
    d->load += 140000;
    if (!again) {
        res_start(d);
        memset(d->clk, 0, sizeof d->clk);
        memset(d->s->tb, 2, sizeof d->s->tb);             /* bit 0: suspicious, bit 1: to be looked at */
        res_scan(d, 0, WBE16_FRAME_SYMS);
        d->load += 90000;
    } else {
        for (int k = WBE16_SYNC_SYMS; k < WBE16_FRAME_SYMS; k++)
            if (d->s->tb[k] & 4 || d->clk[k])
                for (int q = k - 4; q <= k + 4; q++) if (q >= WBE16_SYNC_SYMS - 1 && q < WBE16_FRAME_SYMS) d->s->tb[q] |= 2;
        for (int k = 0; k < WBE16_FRAME_SYMS; k++) d->s->tb[k] &= 3;
        res_scan(d, 0, WBE16_FRAME_SYMS);
    }
    /* Each round looks at every window marked, then carries out the changes that beat all
     * overlapping ones and marks their surroundings again. */
    win_t w; wbe16_move_t *mv = d->s->u.r.mv;
    for (int pass = 0; pass < (open ? WBE16_RPASS - 2 : WBE16_RPASS); pass++) {
        int n = 0;
        for (int k = WBE16_SYNC_SYMS - 1; k < WBE16_FRAME_SYMS; k++) {
            if (!(d->s->tb[k] & 2)) continue;
            if (d->load > lim || d->cheap) break;
            d->s->tb[k] &= (uint8_t)~2u;
            if (res_plain(d, k)) {                        /* can any level change pay? smallest are +-2, open, or +-4 */
                const int32_t g0 = d->s->u.r.z[k], g1 = k + 1 < WBE16_FRAME_SYMS ? d->s->u.r.z[k + 1] : 0;
                if (iabs32(g0) < WBE16_EG0 && iabs32(g1) < WBE16_EG0 && iabs32(g0 - g1) < 2 * (WBE16_EG0 - WBE16_EG1)) continue;
            }
            res_window(d, k, &w, 0);
            const int32_t gain = w.cur - w.best;
            if (gain <= d->s->u.r.rl[k] >> 1 || n >= WBE16_RMOVES) continue;
            mv[n].gain = gain; mv[n].k = (int16_t)k; mv[n].ck = (int16_t)w.ck; mv[n].e0 = (int8_t)w.e0; mv[n].e1 = (int8_t)w.e1; mv[n++].c = (uint8_t)w.c;
        }
        if (!n) break;
        for (int i = 0; i < n; i++) {
            const wbe16_move_t *m = &mv[i]; const int k = m->k; int j;
            for (j = i - 1; j >= 0 && mv[j].k >= k - 3 && mv[j].gain < m->gain; j--) { }
            if (j >= 0 && mv[j].k >= k - 3) { d->s->tb[k] |= 2; continue; }
            for (j = i + 1; j < n && mv[j].k <= k + 3 && mv[j].gain <= m->gain; j++) { }
            if (j < n && mv[j].k <= k + 3) { d->s->tb[k] |= 2; continue; }
            if (m->ck >= 0 && d->clk[m->ck]) { res_click(d->s->ep + EP0, m->ck, d->clk[m->ck], -1); d->clk[m->ck] = 0; }
            if (m->e0) { res_add(d, k, m->e0); d->dec[k] = (int8_t)(d->dec[k] + m->e0); }
            if (m->e1) { res_add(d, k + 1, m->e1); d->dec[k + 1] = (int8_t)(d->dec[k + 1] + m->e1); }
            if (m->c) { d->clk[k] = m->c; res_click(d->s->ep + EP0, k, m->c, 1); }
            d->s->cck = -9;
            res_scan(d, k - 8, k + 8);
            for (int q = k - 4; q <= k + 4; q++) if (q >= WBE16_SYNC_SYMS - 1 && q < WBE16_FRAME_SYMS) d->s->tb[q] |= 2;
        }
    }
    /* soft values */
    int16_t *lb = d->s->u.r.tmp;                         /* two per symbol */
    for (int i = 0; i < 2 * WBE16_FRAME_SYMS; i++) lb[i] = 32767;
    int lplain = res_plain(d, WBE16_SYNC_SYMS - 1);
    int32_t ilast = 0, il = 1;
    for (int k = WBE16_SYNC_SYMS - 1; k < WBE16_FRAME_SYMS; k++) {
        const int plain = res_plain(d, k) || d->load > lim + 250000 || d->cheap;
        if (d->s->u.r.rl[k] != il) { il = d->s->u.r.rl[k]; ilast = (6 << 12) / il; }   /* 12 * (distance / 2) / variance */
#define LOWER(p, x) do { int32_t v_ = (x); if (v_ < MINF / 2) { v_ = v_ < 0 ? 0 : v_ > 1 << 20 ? 1 << 20 : v_; \
            v_ = v_ * ilast >> 12; if (v_ < (p)) (p) = (int16_t)v_; } } while (0)
        if (!plain) {
            res_window(d, k, &w, 1);
            for (int q = 0; q < 2 && k + q < WBE16_FRAME_SYMS; q++)
                for (int z = 0; z < 2; z++) if (w.flip[q][z] < MINF) LOWER(lb[2 * (k + q) + z], w.flip[q][z] - w.keep);
        }
        if (k >= WBE16_SYNC_SYMS && (plain || lplain)) {
            int32_t fs, fm;
            res_soft_plain(d, k, lplain, plain, &fs, &fm);
            LOWER(lb[2 * k], fs); LOWER(lb[2 * k + 1], fm);
        }
        lplain = plain;
    }
    int32_t sum = 0, n = 0; int lj = 0;                   /* wider noise level, +-8 symbols */
    for (int k = WBE16_SYNC_SYMS; k < WBE16_SYNC_SYMS + 8; k++) { sum += d->s->u.r.rl[k]; n++; }
    for (int k = WBE16_SYNC_SYMS; k < WBE16_FRAME_SYMS; k++) {
        const int dn = d->dec[k], neg = dn < 0, outer = dn == 3 || dn == -3, set = getbit(wbe16_set, k);
        if (k + 8 < WBE16_FRAME_SYMS) { sum += d->s->u.r.rl[k + 8]; n++; }
        if (k - 9 >= WBE16_SYNC_SYMS) { sum -= d->s->u.r.rl[k - 9]; n--; }
        const int32_t lw = n == 17 ? sum * 241 >> 12 : sum / n;
        int32_t fl;                                       /* its place between the table's knots */
        while (lj < WBE16_SL - 2 && lw >= wbe16_sl[lj + 1]) lj++;
        while (lj > 0 && lw < wbe16_sl[lj]) lj--;
        fl = (lw - wbe16_sl[lj]) * wbe16_sk[lj] >> 10; fl = fl < 0 ? 0 : fl > 64 ? 64 : fl;
        int s = lb[2 * k], m = lb[2 * k + 1];
#ifdef WBE16_RAWSOFT
        extern void wbe16_rawout(int, int, int, int, int, int, int); wbe16_rawout(open, k, set, dn, s, m, lw);
#endif
        /* tables: 0 set sign, 1 Gray magnitude and inner sign, 2 Gray outer sign; +3 with all
         * levels open, where 6 is the coded bit */
        s = soft_map(open * 3 + (set ? 0 : outer ? 2 : 1), s, lj, fl);
        m = set ? open ? soft_map(6, m, lj, fl) : 127 : soft_map(open * 3 + 1, m, lj, fl);
        d->llr[2 * k] = (int8_t)(neg ? -s : s);
        d->llr[2 * k + 1] = (int8_t)(outer ^ (set & neg) ? -m : m);
    }
}

/* One pass of level and offset fitting on given or sliced decisions. Corrects a and b, and
 * with apply set also x in place. */
WARM WBE16_HOT static void fit(wbe16_demod_t *d, const int8_t *dec, int32_t *a, int32_t *b, int apply)
{
    int32_t sx = 0, sd = 0, sxd = 0, sdd = 0, n = 0; int16_t *x = d->x;
    for (int i = 0; i < WBE16_FRAME_SYMS; i++) {
        const int32_t v = x[i]; int32_t dd, e;
        if (v > 4 * WBE16_UNIT || v < -4 * WBE16_UNIT) continue;      /* click or fade */
        dd = dec ? dec[i] : i < WBE16_SYNC_SYMS ? 3 * sync_sign(i) : slice(v) >> 10;
        e = v - dd * WBE16_UNIT;
        if (e > 2 * WBE16_UNIT || e < -2 * WBE16_UNIT) continue;
        sx += e; sd += dd; sxd += e * dd; sdd += dd * dd; n++;
    }
    if (sdd < 200 || n < 100) return;
    const int32_t eo = sx / n, eg = clamp32((sxd - eo * sd) / sdd, 512);
    *b += (eo * (*a >> 2)) >> 8;
    *a += (eg * (*a >> 2)) >> 8;
    if (*a < 16) *a = 16;
    if (!apply) return;
    const int32_t g = (WBE16_UNIT << 14) / (WBE16_UNIT + eg);
    for (int i = 0; i < WBE16_FRAME_SYMS; i++) x[i] = (int16_t)clamp32((x[i] - eo) * g >> 14, 10239);
    d->s->fo[d->s->nfit] = (int16_t)eo; d->s->fg[d->s->nfit++] = (int16_t)g;
}

/* Baseline wander from AC coupling in the audio path: follow the mean slicer residual over
 * a window and take it off. Discriminator noise has next to no energy down there. */
COLD WBE16_HOT static void baseline(wbe16_demod_t *d)
{
    const int hw = d->base_hw;
    int32_t sum = 0, n = 0; int32_t *r = d->s->u.r.z;            /* z is not needed any more */
    for (int i = 0; i < WBE16_FRAME_SYMS; i++) {
        int32_t dd = i < WBE16_SYNC_SYMS ? 3 * sync_sign(i) * WBE16_UNIT : slice(d->x[i]);
        r[i] = clamp32(d->x[i] - dd, WBE16_UNIT);
    }
    for (int i = 0; i < hw; i++) { sum += r[i]; n++; }
    for (int i = 0; i < WBE16_FRAME_SYMS; i++) {
        if (i + hw < WBE16_FRAME_SYMS) { sum += r[i + hw]; n++; }
        if (i - hw - 1 >= 0) { sum -= r[i - hw - 1]; n--; }
        const int32_t c = sum / n;
        d->x[i] = (int16_t)clamp32(d->x[i] - c, 10239);
        d->half[i] = (int16_t)(d->half[i] + c);           /* remembered for the half samples */
    }
}

/* normalise z by a, b into zn, equalise into x */
WARM WBE16_HOT static void equalise(const wbe16_demod_t *d, int32_t a, int32_t b, int16_t *z, int16_t *x)
{
    const int32_t g = (int32_t)((WBE16_UNIT << 16) / a), lim = 10 * a;   /* a in Q4 counts per unit */
    const int32_t *c = d->eq;
    for (int i = 0; i < WBE16_ZLEN; i++) z[i] = (int16_t)(clamp32(d->s->u.r.z[i] - b, lim) * g >> 16);
    if (!d->eq_on) { memcpy(x, z + WBE16_NEQ / 2, sizeof d->x); return; }
    const int32_t c0 = c[0], c1 = c[1], c2 = c[2], c3 = c[3], c4 = c[4], c5 = c[5], c6 = c[6];
    for (int i = 0; i < WBE16_FRAME_SYMS; i++, z++) {
        int32_t v = 8192 + c0 * z[0] + c1 * z[1] + c2 * z[2] + c3 * z[3] + c4 * z[4] + c5 * z[5] + c6 * z[6];
        x[i] = (int16_t)clamp32(v >> 14, 10239);
    }
}

/* the samples half a symbol later, through the same corrections as x */
WARM WBE16_HOT static void half_samples(wbe16_demod_t *d, int32_t t0, int32_t a, int32_t b)
{
    int32_t t = t0 - (WBE16_NEQ / 2) * SYMSTEP + SYMSTEP / 2; int16_t *y = d->s->u.r.tmp, *h = d->half;
    for (int i = 0; i < WBE16_ZLEN; i++, t += SYMSTEP) d->s->u.r.z[i] = interp(d, t);
    equalise(d, a, b, d->s->ep, y);                          /* ep is free here */
    for (int k = 0; k < d->s->nfit; k++)
        for (int i = 0; i < WBE16_FRAME_SYMS; i++) y[i] = (int16_t)clamp32((y[i] - d->s->fo[k]) * d->s->fg[k] >> 14, 10239);
    for (int i = 0; i < WBE16_FRAME_SYMS; i++) {
        const int c = h[i] + (i + 1 < WBE16_FRAME_SYMS ? h[i + 1] : h[i]);
        h[i] = (int16_t)clamp32(y[i] - (c >> 1), 10239);
    }
}

WARM static void open_levels(wbe16_demod_t *d)
{
    for (int i = 0; i < WBE16_FRAME_SYMS; i++) d->s->allow[i] = i >= WBE16_SYNC_SYMS ? 15 : sync_sign(i) > 0 ? 8 : 1;
}

/* First half: demodulates and decodes the frame whose symbol 0 is near t0, starting from
 * amp/off estimates. Refines amp and off. */
WARM WBE16_HOT static void run_frame(wbe16_demod_t *d, int32_t t0, int32_t *amp, int32_t *off, int passes, int want, wbe16_frame_t *f)
{
    int32_t t = t0 - (WBE16_NEQ / 2) * SYMSTEP, a = *amp < 16 ? 16 : *amp, b = *off; const int32_t ai = a, bi = b;
    d->load += d->base_hw ? 690000 : 620000;
    for (int i = 0; i < WBE16_ZLEN; i++, t += SYMSTEP) d->s->u.r.z[i] = interp(d, t);
    equalise(d, a, b, d->s->zn, d->x);
    d->s->nfit = 0;
    for (int pass = 0; pass < passes; pass++) fit(d, 0, &a, &b, 1);
    memset(d->half, 0, sizeof d->half);
    if (d->base_hw) { baseline(d); baseline(d); }
    open_levels(d);
    seq_first(d);
    seq_soft(d, f);
    d->want = (int16_t)want; d->again = 0;
    d->ok = (uint8_t)decode_critical(f, d->llr, d->s->allow, &d->s->u.v, want, 0);
    if (!d->ok && f->coded_errs <= 20) d->load += 170000;
    if (d->ok || want != WBE16_PROBE) {
        half_samples(d, t0, ai, bi);
        d->load += 85000;
    }
    *amp = a; *off = b;
}

/* Middle part, only if the critical field failed: clear up clicks with all levels open. */
WARM static void run_middle(wbe16_demod_t *d)
{
    open_levels(d);
    d->load += 120000;
    resolve(d, 1, 0);
    d->again = 1;
}

/* Last part: critical field again if it failed, then the detection with the coded bits known. */
WARM static void run_back(wbe16_demod_t *d, int32_t *amp, int32_t *off, wbe16_frame_t *f)
{
    int ok = d->ok;
    if (d->again) {
        ok = decode_critical(f, d->llr, d->s->allow, &d->s->u.v, d->cheap && d->want >= 0 ? WBE16_NOLIST - d->want : d->want, 1);
        d->load += ok && !f->rank ? 130000 : d->cheap ? 220000 : 340000;
    }
#ifdef WBE16_RAWSOFT                                       /* calibration data for the open tables, every frame */
    else if (ok) {
        int8_t dk[288]; uint8_t al[288]; memcpy(dk, d->dec, 288); memcpy(al, d->s->allow, 288);
        memset(d->s->allow + 16, 15, 272); resolve(d, 1, 0); memcpy(d->dec, dk, 288); memcpy(d->s->allow, al, 288);
    }
#endif
    if (ok) {
        for (int i = WBE16_SYNC_SYMS; i < WBE16_FRAME_SYMS; i++) {   /* to the nearest level still possible */
            const int al = d->s->allow[i], was = d->dec[i];
            if (al >> ((was + 3) >> 1) & 1) continue;
            d->dec[i] = al == 0xA ? (d->x[i] > WBE16_UNIT ? 3 : -1) : (d->x[i] < -WBE16_UNIT ? -3 : 1);
            if (d->again) { res_add(d, i, d->dec[i] - was); d->s->tb[i] |= 4; }
        }
        resolve(d, 0, d->again);
    }
    if (ok || d->want != WBE16_PROBE) decode_rest(f, d->llr);
    fit(d, d->dec, amp, off, 0);
    d->load += 80000;                                     /* with the timing loop and the rest of the poll */
}

/* decision-directed early-late timing error, Q16 samples, on every second symbol */
WARM WBE16_HOT static int32_t timing_error(const wbe16_demod_t *d, int32_t t0, int32_t a)
{
    int32_t acc = 0, n = 0, t = t0;
    int32_t lim = 8 * a;
    for (int i = 0; i < WBE16_FRAME_SYMS; i += 2, t += 2 * SYMSTEP) {
        int32_t e = clamp32(interp(d, t + 49152) - interp(d, t - 49152), lim);
        int32_t dd = d->dec[i];
        acc += dd * e >> 4; n += dd * dd;
    }
    if (n < 100 || a < 16) return 0;
    /* slope: see README; e/(a*n) = WBE16_TSLOPE per sample of error */
    int32_t r = acc / n;                                  /* counts */
    return clamp32((r * 4096 / (a >> 4 ? a >> 4 : 1)) * 10, 30000);
}

/* Block LMS on the innovation power (or on the plain error without the sequence detector). */
WARM static void adapt_eq(wbe16_demod_t *d)
{
    int32_t acc[WBE16_NEQ] = {0};
    /* whiten the regressor in place, last sample first; the first 4 are left alone */
    int16_t *z = d->s->zn;
    for (int i = WBE16_ZLEN - 1; i >= NP; i--) {
        int32_t v = z[i] * 4096 - np_p[0] * z[i - 1] - np_p[1] * z[i - 2] - np_p[2] * z[i - 3] - np_p[3] * z[i - 4];
        z[i] = (int16_t)clamp32(v >> 12, 8191);
    }
    for (int i = NP; i < WBE16_FRAME_SYMS; i++) {
        const int16_t *y = d->s->zn + i;
        const int32_t e = -clamp32(d->s->inn[i], 1024) >> 2;
        acc[0] += e * y[0]; acc[1] += e * y[1]; acc[2] += e * y[2];
        acc[4] += e * y[4]; acc[5] += e * y[5]; acc[6] += e * y[6];
    }
    /* the centre tap stays 1: the level loop owns it. Slow leak towards 0. */
    for (int k = 0; k < WBE16_NEQ; k++) {
        if (k == WBE16_NEQ / 2) continue;
        int32_t m = acc[k] / (16 * WBE16_FRAME_SYMS);       /* unit^2 = 16384 */
        d->eq[k] = clamp32(d->eq[k] + m / WBE16_EQ_DIV - d->eq[k] / 512, 8192);
    }
}

typedef wbe16_cand_t cand_t;

/* Correlates the raw samples with the sync template for the 480 start positions
 * from s0 on, keeps the best nc. */
COLD static void search(wbe16_demod_t *d, int s0, cand_t *c, int nc)
{
    enum { N = WBE16_FRAME_SAMPLES + WBE16_NTPL };
    int16_t *y = d->s->u.r.tmp;                          /* scaled copy, below 1024 */
    const int16_t *b = d->buf + s0 - 1;
    int32_t mx = 1; int sh = 0;
    for (int i = 0; i < N; i++) { int32_t v = iabs32(b[i]); if (v > mx) mx = v; }
    while (mx >> sh > 1023) sh++;
    for (int i = 0; i < N; i++) y[i] = (int16_t)(b[i] >> sh);
    int32_t s1 = 0, s2 = 0;
    for (int k = 0; k < WBE16_NTPL; k++) { s1 += y[k]; s2 += y[k] * y[k]; }
    for (int i = 0; i < nc; i++) c[i].score = 0;
    for (int p = 0; p < WBE16_FRAME_SAMPLES; p += 4, y += 4) {
        int32_t r[4], r0 = 0, r1 = 0, r2 = 0, r3 = 0, y0 = y[0], y1 = y[1], y2 = y[2], y3;
        for (int k = 0; k < WBE16_NTPL; k += 4) {           /* four lags, one load a sample */
            int32_t w = wbe16_tpl[k]; y3 = y[k + 3];
            r0 += w * y0; r1 += w * y1; r2 += w * y2; r3 += w * y3;
            w = wbe16_tpl[k + 1]; y0 = y[k + 4];
            r0 += w * y1; r1 += w * y2; r2 += w * y3; r3 += w * y0;
            w = wbe16_tpl[k + 2]; y1 = y[k + 5];
            r0 += w * y2; r1 += w * y3; r2 += w * y0; r3 += w * y1;
            w = wbe16_tpl[k + 3]; y2 = y[k + 6];
            r0 += w * y3; r1 += w * y0; r2 += w * y1; r3 += w * y2;
        }
        r[0] = r0; r[1] = r1; r[2] = r2; r[3] = r3;
        for (int h = 0; h < 4; h++) {
            const int32_t v = r[h] >> 7;                  /* <= 28*100*1024/128 = 22400 */
            /* score = v^2 / (energy/256): 0..~2380. Compare without dividing first. */
            if (v > 0) {
                const int32_t en = ((s2 - (s1 * 585 >> 14) * s1) >> 8) + 1;   /* 585/2^14 = 1/28 */
                if (v * v >= WBE16_ASC * en) {
                    const int32_t sc = v * v / en, pos = (int32_t)(s0 + p + h) << 16;
                    int j = -1;                           /* same peak as one we hold? */
                    for (int i = 0; i < nc; i++) if (c[i].score && iabs32(c[i].pos - pos) < (3 << 16)) j = i;
                    if (j < 0) { j = 0; for (int i = 1; i < nc; i++) if (c[i].score < c[j].score) j = i; }
                    if (sc > c[j].score) { c[j].score = sc; c[j].pos = pos; }
                }
            }
            const int32_t o = y[h], n = y[h + WBE16_NTPL];
            s1 += n - o; s2 += n * n - o * o;
        }
    }
}

/* level, offset and fine timing of a candidate from its 16 known symbols */
COLD static int refine(const wbe16_demod_t *d, cand_t *c)
{
    int32_t best = -1, bp = c->pos;
    for (int o = -6; o <= 6; o++) {
        int32_t t = c->pos + o * 8192, s = 0, m = 0;
        for (int i = 0; i < WBE16_SYNC_SYMS; i++, t += SYMSTEP) {
            int32_t y = interp(d, t);
            s += sync_sign(i) > 0 ? y : -y; m += y;
        }
        if (s > best) { best = s; bp = c->pos + o * 8192; c->amp = s / (3 * WBE16_SYNC_SYMS); c->off = m / WBE16_SYNC_SYMS; }
    }
    c->pos = bp;
    /* cheap test before the expensive decode: enough of the 16 must look like outer symbols */
    int bad = 0; int32_t t = bp;
    for (int i = 0; i < WBE16_SYNC_SYMS; i++, t += SYMSTEP) {
        int32_t y = interp(d, t) - c->off;
        if (sync_sign(i) < 0) y = -y;
        bad += (y < 2 * c->amp) + (y < 0);
    }
    return bad;
}

static void learn(wbe16_demod_t *d, const wbe16_frame_t *f)
{
    d->sig[d->phase] = f->sig; d->sigage[d->phase] = 4;   /* good for 4 superframes, 1.9 s */
}

/* Looks for a signal: 1 and its first frame, or 0. */
COLD static int acquire(wbe16_demod_t *d, wbe16_frame_t *f)
{
    int32_t te;
    for (;;) {
        enum { S0 = GUARD };
        cand_t *c = d->cand;
        const int full = FULL(d);
        if (!d->looked) {                                 /* early, so that search and decoding fall into different pushes */
            if (d->n < S0 + WBE16_FRAME_SAMPLES + WBE16_NTPL) return 0;
            search(d, S0, c, WBE16_NC);
            d->looked = 1; d->load += 100000;
        }
        if (d->n < S0 + WBE16_FRAME_SAMPLES + 2 + AFTER) return 0;
        const int busy = d->load > WBE16_LOAD_MAX - WBE16_LOAD_TRY;
        if (busy && !full) return 0;
        d->looked = 0;                                    /* no room in the buffer nor time: pass this stretch over */
        for (int pass = 0, tries = busy ? 0 : WBE16_TRIES; pass < WBE16_NC && tries > 0; pass++) {
            int j = 0;
            for (int i = 1; i < WBE16_NC; i++) if (c[i].score > c[j].score) j = i;
            if (!c[j].score) break;
            c[j].score = 0;
            d->load += 45000;
            if (refine(d, &c[j]) > WBE16_ACQ_SYNC || c[j].amp < 8) continue;
            int32_t a = c[j].amp, b = c[j].off;
            run_frame(d, c[j].pos, &a, &b, WBE16_APASS, WBE16_PROBE, f); if (d->ok) run_back(d, &a, &b, f); else fit(d, d->dec, &a, &b, 0); tries--;
            if (!f->crc_ok && tries > 0) {                /* again with the better level and timing */
                c[j].pos += timing_error(d, c[j].pos, a);
                run_frame(d, c[j].pos, &a, &b, 2, WBE16_PROBE, f); if (d->ok) run_back(d, &a, &b, f); else fit(d, d->dec, &a, &b, 0); tries--;
            }
            /* stricter than in lock: noise is tried again and again here, and what passes the CRC by
             * chance has 26 or more wrong bits of these 232 (measured) */
            if (!f->crc_ok || f->coded_errs + f->sync_errs > WBE16_ACQ_SUM) continue;
            f->sample_pos = d->base + (uint32_t)(c[j].pos >> 16);
            d->locked = 1; d->bad = 0; d->phase = 0;
            memset(d->sigage, 0, sizeof d->sigage); learn(d, f);
            d->amp = a; d->off = b; d->rate = 0;
            te = timing_error(d, c[j].pos, a);
            d->pos = c[j].pos + te / 2 + (WBE16_FRAME_SAMPLES << 16);
            drop(d, (d->pos >> 16) - GUARD);
            d->load += 60000;
            return 1;
        }
        drop(d, WBE16_FRAME_SAMPLES);
        d->pos = S0 << 16;
    }
}

/* The frame in work was put aside after its first (pend 1) or middle part (2), and the scratch is
 * gone. Bring back what the next part needs. */
COLD static void resume(wbe16_demod_t *d, wbe16_frame_t *f)
{
    memcpy(f->chan, d->chan, sizeof d->chan);
    f->evm = d->evm;
    if (d->pend == 2) {
        open_levels(d);
        res_start(d);
        d->load += 130000;
        memset(d->s->tb, 0, sizeof d->s->tb);
        for (int k = WBE16_SYNC_SYMS - 1; k < WBE16_FRAME_SYMS; k++) if (d->clk[k]) res_click(d->s->ep + EP0, k, d->clk[k], 1);
    } else if (d->ok) {
        open_levels(d);
        decode_critical(f, d->llr, d->s->allow, &d->s->u.v, d->want, 0);
        d->load += d->rank ? 290000 : 130000;
    }
    d->noeq = 1;                                          /* what adapt_eq() learns from is lost */
}

/* Put the frame aside if its next part, of the given cost, does not fit into this call. */
WARM static int aside(wbe16_demod_t *d, const wbe16_frame_t *f, int part, int32_t cost)
{
    if (d->load + cost <= WBE16_LOAD_MAX || FULL(d)) return 0;
    if (d->pend != part) { memcpy(d->chan, f->chan, sizeof d->chan); d->evm = f->evm; d->rank = f->rank; }
    d->pend = (uint8_t)part;
    return 1;
}

WARM int wbe16_demod_poll(wbe16_demod_t *d, wbe16_scratch_t *scratch, wbe16_frame_t *f)
{
    int32_t te;
    d->s = scratch;
    if (!d->locked) return acquire(d, f);
    if (d->n < (d->pos >> 16) + AFTER) return 0;
    /* A frame is done in two parts, or three if its critical field fails at first. Each waits for the
     * next push if the work account has no room for it. */
    int part = d->pend;
    if (!part) {
        if (d->load > WBE16_LOAD_MAX - WBE16_LOAD_FRONT && !FULL(d)) return 0;
        const int late = (d->n - (d->pos >> 16) - AFTER) / WBE16_FRAME_SAMPLES;
        d->cheap = (uint8_t)(late >= 2);            /* late: do without the extras to catch up */
        d->pa = d->amp; d->po = d->off;
        /* the slow superframe repeats every 8 frames, so the chunk is usually known beforehand */
        d->phase = (d->phase + 1) & 7;
        const int want = d->sigage[d->phase] ? d->sig[d->phase] : -1;
        if (d->sigage[d->phase]) d->sigage[d->phase]--;
        d->noeq = 0;
        run_frame(d, d->pos, &d->pa, &d->po, 2, want, f);
    } else {
        if (d->load > WBE16_LOAD_MAX - (part == 2 ? WBE16_LOAD_BACK : d->ok ? WBE16_LOAD_LAST : WBE16_LOAD_MID) && !FULL(d)) return 0;
        resume(d, f);
    }
    if (part < 2 && !d->ok) {
        if (!part && aside(d, f, 1, WBE16_LOAD_MID)) return 0;
        run_middle(d);
        if (aside(d, f, 2, WBE16_LOAD_BACK)) return 0;
    } else if (!part && aside(d, f, 1, WBE16_LOAD_LAST)) return 0;
    int32_t a = d->pa, b = d->po;
    run_back(d, &a, &b, f);
    d->pend = 0;
    f->sample_pos = d->base + (uint32_t)(d->pos >> 16);
    te = 0;
    if (f->crc_ok) {
        learn(d, f);
        te = timing_error(d, d->pos, a);
        d->amp += (a - d->amp) / 4; d->off += (b - d->off) / 4;
        d->rate = clamp32(d->rate + te / 64, 6554);       /* +-0.1 sample/frame = +-208 ppm */
        if (d->eq_on && !d->again && !d->noeq) adapt_eq(d);           /* a repaired frame teaches little, and its zn may be gone */
        d->bad = 0;
    } else if (++d->bad >= WBE16_BAD_LIMIT) {
        d->locked = 0;
    }
    d->pos += (WBE16_FRAME_SAMPLES << 16) + te / 4 + d->rate;
    drop(d, (d->pos >> 16) - GUARD);
    if (!d->locked) d->pos = GUARD << 16;
    return 1;
}
