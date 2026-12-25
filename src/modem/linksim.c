/* SPDX-License-Identifier: GPL-3.0-or-later OR LicenseRef-WBE16-Commercial
 * Copyright (C) 2026 Cristian Termure (YO3TCO) <yo3tco@gmail.com>. See NOTICE and COMMERCIAL.md */
/* linksim: WBE16 link simulator (host only, floating point channel).
 * See README.md for every definition used here. */
#define _GNU_SOURCE
#include "wbe16_modem.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define FS 48000.0
#define FSF 48000.0f
/* ---------------- random numbers ---------------- */
static uint64_t rs[2] = { 0x9E3779B97F4A7C15ull, 0xD1B54A32D192ED03ull };
static inline uint64_t rnd(void)
{   /* xoroshiro128+ */
    uint64_t a = rs[0], b = rs[1], r = a + b; b ^= a;
    rs[0] = ((a << 24) | (a >> 40)) ^ b ^ (b << 16); rs[1] = (b << 37) | (b >> 27);
    return r;
}
static inline double uni(void) { return (double)(rnd() >> 11) * 0x1p-53; }
static void seed(uint64_t s) { for (int i = 0; i < 2; i++) { s += 0x9E3779B97F4A7C15ull; uint64_t z = s; z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull; z = (z ^ (z >> 27)) * 0x94D049BB133111EBull; rs[i] = z ^ (z >> 31); } for (int i = 0; i < 20; i++) rnd(); }
static inline void gauss2(float *a, float *b)
{
    double u, v, s;
    do { u = 2 * uni() - 1; v = 2 * uni() - 1; s = u * u + v * v; } while (s >= 1 || s == 0);
    s = sqrt(-2 * log(s) / s); *a = (float)(u * s); *b = (float)(v * s);
}
/* ---------------- filters ---------------- */
typedef struct { int n, p; float *h, *z; } fir_t;       /* linear phase, double-length delay line */
static void fir_init(fir_t *f, int n) { f->n = n; f->p = 0; f->h = calloc((size_t)n, 4); f->z = calloc((size_t)(2 * n), 4); }
static inline void fir_in(fir_t *f, float x) { f->p = f->p ? f->p - 1 : f->n - 1; f->z[f->p] = f->z[f->p + f->n] = x; }
static inline float fir_out(const fir_t *f)
{
    const float *z = f->z + f->p, *h = f->h; float s[8] = {0}; int i = 0;
    for (; i + 8 <= f->n; i += 8) for (int k = 0; k < 8; k++) s[k] += h[i + k] * z[i + k];
    float r = 0; for (int k = 0; k < 8; k++) r += s[k];
    for (; i < f->n; i++) r += h[i] * z[i];
    return r;
}
static double bessi0(double x) { double s = 1, t = 1; for (int k = 1; k < 40; k++) { t *= (x / 2 / k) * (x / 2 / k); s += t; } return s; }
/* windowed sinc, -6 dB at fc, Kaiser beta */
static void lowpass(fir_t *f, int n, double fc, double beta)
{
    fir_init(f, n); double sum = 0;
    for (int i = 0; i < n; i++) {
        double t = i - (n - 1) / 2.0, x = 2 * fc / FS * t, w = 2.0 * i / (n - 1) - 1;
        double v = (fabs(x) < 1e-12 ? 1 : sin(M_PI * x) / (M_PI * x)) * bessi0(beta * sqrt(1 - w * w)) / bessi0(beta);
        f->h[i] = (float)v; sum += v;
    }
    for (int i = 0; i < n; i++) f->h[i] /= (float)sum;
}
typedef struct { double b0, b1, b2, a1, a2, z1, z2; } biq_t;
static double biq(biq_t *q, double x) { double y = q->b0 * x + q->z1; q->z1 = q->b1 * x - q->a1 * y + q->z2; q->z2 = q->b2 * x - q->a2 * y; return y; }
static int butter(biq_t *q, int order, double fc)
{   /* even order, -3 dB at fc */
    double k = tan(M_PI * fc / FS);
    for (int i = 0; i < order / 2; i++) {
        double Q = 1 / (2 * cos(M_PI * (2 * i + 1) / (2 * order))), n = 1 / (1 + k / Q + k * k);
        q[i] = (biq_t){ k * k * n, 2 * k * k * n, k * k * n, 2 * (k * k - 1) * n, (1 - k / Q + k * k) * n, 0, 0 };
    }
    return order / 2;
}
static double rrc(double t, double a)
{
    if (a < 1e-6) return fabs(t) < 1e-9 ? 1 : sin(M_PI * t) / (M_PI * t);
    if (fabs(t) < 1e-9) return 1 - a + 4 * a / M_PI;
    if (fabs(fabs(4 * a * t) - 1) < 1e-7) return a / sqrt(2) * ((1 + 2 / M_PI) * sin(M_PI / 4 / a) + (1 - 2 / M_PI) * cos(M_PI / 4 / a));
    return (sin(M_PI * t * (1 - a)) + 4 * a * t * cos(M_PI * t * (1 + a))) / (M_PI * t * (1 - 16 * a * a * t * t));
}
/* ---------------- options ---------------- */
static double o_cn = 1e9, o_ebn0 = 1e9, o_fd = 0, o_cfo = 0, o_ppm = 0, o_ifbw = 11000, o_rxlp = 0, o_rxhp = 0, o_ber = -1, o_alpha = 0.5, o_dev = 2400, o_level = 6000;
static int o_order = 4, o_bank = -1, o_eq = 1, o_shape = 0, o_csv = 0, o_iftaps = 129, o_ac = 0;
static uint64_t o_seed = 1;
static const char *o_iq, *o_d8, *o_sym, *o_q, *o_det, *o_soft;

/* which symbols carry coded bit = sign^magnitude: see wbe16_set in the generated tables */
#include "wbe16_tables.h"

static void usage(void)
{
    fputs("usage: linksim IN.bin OUT.bin [options]      (OUT.bin.flags: 0 lost, 1 clean, 2 good but errors seen in the last second)\n"
          "       linksim --random N OUT.bin [options]  (N random frames instead of IN.bin)\n"
          "  --cn DB          carrier/noise in 12.5 kHz (mean C under fading); default no noise\n"
          "  --ebn0 DB        same thing per channel bit: C/N = Eb/N0 - 1.146 dB\n"
          "  --fading walk|vehicle|HZ   flat Rayleigh, Doppler 1.2 / 24.2 Hz (3 / 60 km/h at 435 MHz)\n"
          "  --cfo HZ  --ppm P          carrier offset; transmitter symbol clock error\n"
          "  --ifbw HZ        channel filter width between -6 dB points (11000)\n"
          "  --rxlp HZ [--rxlp-order N] Butterworth audio low-pass even N (4)\n"
          "  --rxhp HZ        first-order high-pass on the audio (AC coupling)\n"
          "  --ac N           demodulator baseline tracker, half window N symbols (0 = off; 16 suits AC coupling)\n"
          "  --bank rrc|flat|2650 --no-eq   demodulator filter bank (auto) / fixed equaliser\n"
          "  --alpha A --dev HZ --level COUNTS  transmit roll-off, outer deviation, ADC counts at 2400 Hz\n"
          "  --ber P          no RF: flip each channel bit with probability P\n"
          "  --ber-logical     with --ber: flip each coded / voice / signalling bit with probability P instead\n"
          "  --seed N --csv   --iq F --dump8k F --dumpsym F --quality F(csv per frame)\n"
          "  --soft F         453 signed bytes a frame: >0 is 0, <0 is 1, P(wrong)=1/(1+exp(|v|/12)); lost frames 0\n", stderr);
    exit(2);
}
typedef struct { uint8_t (*v)[57]; long n; } frames_t;


int main(int argc, char **argv)
{
    const char *in = NULL, *outn = NULL; long nrand = 0;
    for (int i = 1; i < argc; i++) {
        char *a = argv[i];
#define ARG(s) (!strcmp(a, s) && (i + 1 < argc || (usage(), 0)))
        if (ARG("--random")) nrand = atol(argv[++i]);
        else if (ARG("--cn")) o_cn = atof(argv[++i]);
        else if (ARG("--ebn0")) o_ebn0 = atof(argv[++i]);
        else if (ARG("--fading")) { a = argv[++i]; o_fd = !strcmp(a, "walk") ? 435e6 * (3 / 3.6) / 299792458 : !strcmp(a, "vehicle") ? 435e6 * (60 / 3.6) / 299792458 : atof(a); }
        else if (ARG("--cfo")) o_cfo = atof(argv[++i]);
        else if (ARG("--ppm")) o_ppm = atof(argv[++i]);
        else if (ARG("--ifbw")) o_ifbw = atof(argv[++i]);
        else if (ARG("--rxlp")) o_rxlp = atof(argv[++i]);
        else if (ARG("--rxlp-order")) o_order = atoi(argv[++i]);
        else if (ARG("--rxhp")) o_rxhp = atof(argv[++i]);
        else if (ARG("--bank")) { a = argv[++i]; o_bank = !strcmp(a, "rrc") ? 0 : !strcmp(a, "flat") ? 1 : 2; }
        else if (!strcmp(a, "--no-eq")) o_eq = 0;
        else if (ARG("--ac")) o_ac = atoi(argv[++i]);
        else if (ARG("--alpha")) o_alpha = atof(argv[++i]);
        else if (ARG("--dev")) o_dev = atof(argv[++i]);
        else if (ARG("--level")) o_level = atof(argv[++i]);
        else if (ARG("--ber")) o_ber = atof(argv[++i]);
        else if (!strcmp(a, "--ber-logical")) o_shape = 1;
        else if (ARG("--seed")) o_seed = strtoull(argv[++i], 0, 0);
        else if (!strcmp(a, "--csv")) o_csv = 1;
        else if (ARG("--iq")) o_iq = argv[++i];
        else if (ARG("--dump8k")) o_d8 = argv[++i];
        else if (ARG("--dumpsym")) o_sym = argv[++i];
        else if (ARG("--quality")) o_q = argv[++i];
        else if (ARG("--soft")) o_soft = argv[++i];
        else if (ARG("--detail")) o_det = argv[++i];
        else if (a[0] == '-' && a[1]) usage();
        else if (!in && !nrand) in = a;
        else if (!outn) outn = a;
        else usage();
    }
    if (!outn || (o_order & 1) || o_order < 2 || o_order > 8) usage();
    seed(o_seed);
    if (o_ebn0 < 1e8) o_cn = o_ebn0 - 10 * log10(12500.0 / 9600.0);

    /* frames in */
    frames_t fr = {0};
    if (nrand) {
        fr.n = nrand; fr.v = malloc((size_t)nrand * 57);
        for (long i = 0; i < nrand * 57; i++) ((uint8_t *)fr.v)[i] = (uint8_t)(rnd() >> 40);
        for (long i = 0; i < nrand; i++) fr.v[i][56] &= 0xF8;
    } else {
        FILE *f = fopen(in, "rb"); if (!f) { perror(in); return 1; }
        fseek(f, 0, SEEK_END); long sz = ftell(f); rewind(f);
        if (sz % 57 || !sz) { fprintf(stderr, "%s: size %ld is not a multiple of 57\n", in, sz); return 1; }
        fr.n = sz / 57; fr.v = malloc((size_t)sz);
        if (fread(fr.v, 57, (size_t)fr.n, f) != (size_t)fr.n) return 1;
        fclose(f);
    }
    long N = fr.n;
    int8_t (*sym)[288] = malloc((size_t)N * 288);
    uint8_t *sig = malloc((size_t)N);
    for (long i = 0; i < N; i++) { sig[i] = wbe16_slow_chunk(5, 0xABCDEF, (unsigned)i); wbe16_frame_encode(fr.v[i], sig[i], sym[i]); }
    if (o_sym) { FILE *f = fopen(o_sym, "wb"); fwrite(sym, 288, (size_t)N, f); fclose(f); }

    uint8_t (*ov)[57] = calloc((size_t)N, 57); uint8_t *fl = calloc((size_t)N, 1), *seen = calloc((size_t)N, 1);
    int8_t (*sv)[WBE16_VOICE_BITS] = calloc((size_t)N, WBE16_VOICE_BITS); long nlist = 0;
    FILE *fq = o_q ? fopen(o_q, "w") : NULL;
    if (fq) fputs("frame,crc_ok,crc_raw,coded_errs,sync_errs,evm,ber_est,raw_errs,crit_wrong\n", fq);
    long nerr = 0, nbits = 0, esign = 0, emag = 0, ngot = 0, critbad = 0, undet = 0, undet_raw = 0, crcbad = 0, dup = 0, sigbad = 0, sigund = 0, extra = 0, first = -1;
    long uerr[3] = {0}, gerr[3] = {0}, ngood = 0; double cov = 0;
    static wbe16_demod_t dm; static wbe16_scratch_t scr; long doubt = -1; static wbe16_dec_work_t wk; wbe16_frame_t f;

/* voice bits 109..308 on set symbols, 309..380 Gray magnitude, 381..452 Gray sign */
#define CLS(b) ((b) < 309 ? 0 : (b) < 381 ? 1 : 2)
#define ACCOUNT(ix) do { const long J_ = (ix), I = J_; \
        if (I < 0 || I >= N) { extra++; break; } \
        if (seen[I]) { dup++; if (fl[I]) break; } \
        else { ngot++; seen[I] = 1; } if (first < 0) first = I; \
        int e = 0, es = 0; for (int s = 16; s < 288; s++) { int v = sym[I][s]; int bs = v < 0, bm = v == 3 || v == -3; \
            int rs_ = f.chan[s >> 2] >> (7 - 2 * (s & 3)) & 1, rm = f.chan[s >> 2] >> (6 - 2 * (s & 3)) & 1; es += rs_ != bs; e += rm != bm; } \
        esign += es; emag += e; e += es; nerr += e; nbits += 544; \
        int cw = memcmp(f.voice, fr.v[I], 13) || ((f.voice[13] ^ fr.v[I][13]) & 0xF8); \
        critbad += !f.crc_ok || cw; crcbad += !f.crc_ok; undet += f.crc_ok && cw; undet_raw += f.crc_raw && cw; \
        for (int b = 109; b < 453; b++) { int w_ = ((f.voice[b >> 3] ^ fr.v[I][b >> 3]) >> (7 - (b & 7))) & 1; uerr[CLS(b)] += w_; if (f.crc_ok) gerr[CLS(b)] += w_; } \
        ngood += f.crc_ok; \
        if (!f.sig_ok) sigbad++; else sigund += f.sig != sig[I]; \
        memcpy(ov[I], f.voice, 57); memcpy(sv[I], f.soft, WBE16_VOICE_BITS); nlist += f.crc_ok && f.rank; \
        fl[I] = f.crc_ok; if (!f.crc_ok || f.coded_errs) doubt = I; if (f.crc_ok && doubt >= 0 && I - doubt < 16) fl[I] = 2; \
        if (fq) fprintf(fq, "%ld,%d,%d,%d,%d,%d,%d,%d,%d\n", I, f.crc_ok, f.crc_raw, f.coded_errs, f.sync_errs, f.evm, f.ber_e4, e, cw != 0); } while (0)

    if (o_ber >= 0) {
        for (long i = 0; i < N; i++) {
            int16_t sx[288];
            for (int s = 0; s < 288; s++) {
                int v = sym[i][s], neg = v < 0, out = v == 3 || v == -3;
                int fs = uni() < o_ber, fm = uni() < o_ber;
                /* set symbols carry c = sign^magnitude: flip c and u instead of the two dibit bits */
                if (o_shape && s >= 16 && (wbe16_set[s >> 3] >> (7 - (s & 7)) & 1)) fm ^= fs;
                neg ^= fs; out ^= fm;
                sx[s] = (int16_t)((neg ? -1 : 1) * (out ? 3 : 1) * WBE16_UNIT);
            }
            wbe16_frame_decode(sx, &f, &wk);
            ACCOUNT(i);
        }
        goto report;
    }

    /* ---------- RF path ---------- */
    int bank = o_bank >= 0 ? o_bank : (o_rxlp > 0 && o_rxlp < 3200 ? WBE16_BANK_2650 : WBE16_BANK_FLAT);
    wbe16_demod_init(&dm, bank, o_eq); dm.base_hw = (uint8_t)o_ac;
    enum { OV = 64, SPAN = 8 };
    float *ht = malloc(sizeof(float) * (2 * SPAN * OV + 2));
    for (int i = 0; i <= 2 * SPAN * OV + 1; i++) { double t = (double)i / OV - SPAN; ht[i] = (float)rrc(t, o_alpha); }
    double fs_sym = 4800.0 * (1 + o_ppm * 1e-6), st = fs_sym / FS;      /* symbols per sample */
    long total = WBE16_PREAMBLE_SYMS + N * 288 + 64;                       /* symbols sent */
    fir_t fi, fq2, fa; lowpass(&fi, o_iftaps, o_ifbw / 2, 5.0); lowpass(&fq2, o_iftaps, o_ifbw / 2, 5.0);
    lowpass(&fa, 97, 3900, 5.0);                                         /* decimation filter, -6 dB at 3.9 kHz */
    biq_t bq[4]; int nbq = o_rxlp > 0 ? butter(bq, o_order, o_rxlp) : 0;
    double hpz = 0, hpa = o_rxhp > 0 ? exp(-2 * M_PI * o_rxhp / FS) : 0;
    double sig2 = o_cn < 1e8 ? FS / (12500.0 * pow(10, o_cn / 10)) : 0;   /* complex noise power, carrier power 1 */
    float sn = (float)sqrt(sig2 / 2);
    /* Rayleigh: 32 plane waves with random arrival angles and phases, refreshed at 1 kHz, interpolated */
    double fph[32], fdw[32]; for (int k = 0; k < 32; k++) { fph[k] = 2 * M_PI * uni(); fdw[k] = 2 * M_PI * o_fd * cos(2 * M_PI * (k + uni()) / 32) / FS; }
    double g0r = 1, g0i = 0, g1r = 1, g1i = 0;
#define FADE(T, R, I) do { R = I = 0; for (int k = 0; k < 32; k++) { double p = fph[k] + fdw[k] * (T); R += cos(p); I += sin(p); } R /= sqrt(32); I /= sqrt(32); } while (0)
    if (o_fd > 0) FADE(0.0, g1r, g1i);
    double off = uni();                                                  /* random start phase, symbols */
    double ph = 0, wc = 2 * M_PI * o_cfo / FS, ph2 = 0; float pr = 1, pi_ = 0;
    /* delay from transmit symbol instant to 8 kHz sample index */
    double dly = (o_iftaps - 1) / 2 + 48;       /* 48 kHz samples; phase[n]-phase[n-1] is exactly m(n) */
    if (nbq) { double w = 2 * M_PI * 50 / FS, p0 = 0; /* low-frequency group delay of the Butterworth */
        for (int s = 0; s < 2; s++) { double om = w * (1 + s), pp = 0; for (int i = 0; i < nbq; i++) {
            double cr = cos(om), ci = -sin(om), c2 = cos(2 * om), s2 = -sin(2 * om);
            pp += atan2(bq[i].b1 * ci + bq[i].b2 * s2, bq[i].b0 + bq[i].b1 * cr + bq[i].b2 * c2) - atan2(bq[i].a1 * ci + bq[i].a2 * s2, 1 + bq[i].a1 * cr + bq[i].a2 * c2); }
            if (s) dly += (p0 - pp) / w; else p0 = pp; } }
    FILE *fiq = o_iq ? fopen(o_iq, "wb") : NULL, *fd8 = o_d8 ? fopen(o_d8, "wb") : NULL;
    int16_t blk[256]; int nb = 0; long n8 = 0; double tmean = 0, tsq = 0; long tn = 0;
    double pw = 0, tpos; long ns = (long)((double)(total + 8) / st) + 2000 + 6 * 2880;
    int8_t cur[2 * SPAN]; memset(cur, 0, sizeof cur); long loaded = -1;  /* index of newest symbol */
#define SYMAT(i) ((i) < 0 ? 0 : (i) < WBE16_PREAMBLE_SYMS ? (((i) & 1) ? -3 : 3) : (i) < WBE16_PREAMBLE_SYMS + N * 288 ? ((int8_t *)sym)[(i) - WBE16_PREAMBLE_SYMS] : (i) < total ? (((i) & 1) ? -3 : 3) : 0)
    for (long n = 0; n < ns; n++) {
        tpos = (double)n * st + off - SPAN;                              /* time in symbols */
        long top = (long)floor(tpos) + SPAN;
        while (loaded < top) { loaded++; memmove(cur, cur + 1, 2 * SPAN - 1); cur[2 * SPAN - 1] = (int8_t)SYMAT(loaded); }
        double fr_ = tpos - floor(tpos);                                 /* cur[k] is symbol floor+SPAN-(15-k) */
        float m = 0;
        for (int k = 0; k < 2 * SPAN; k++) {
            float u = (float)((fr_ + (2 * SPAN - 1 - k)) * OV); int j = (int)u; float r = u - (float)j;
            m += cur[k] * (ht[j] + r * (ht[j + 1] - ht[j]));
        }
        ph += 2 * M_PI * (o_dev / 3) * m / FS; if (ph > M_PI) ph -= 2 * M_PI; else if (ph < -M_PI) ph += 2 * M_PI;
        ph2 += wc; if (ph2 > M_PI) ph2 -= 2 * M_PI; else if (ph2 < -M_PI) ph2 += 2 * M_PI;
        float co = cosf((float)(ph + ph2)), si = sinf((float)(ph + ph2));
        if (o_fd > 0) {
            int j = (int)(n % 48);
            if (!j) { g0r = g1r; g0i = g1i; FADE((double)(n + 48), g1r, g1i); }
            float a = (float)j / 48, gr = (float)(g0r + a * (g1r - g0r)), gi = (float)(g0i + a * (g1i - g0i)), t = co * gr - si * gi;
            si = co * gi + si * gr; co = t;
            pw += co * co + si * si;
        }
        if (fiq) { float v[2] = { co, si }; fwrite(v, 4, 2, fiq); }
        if (sn > 0) { float a, b; gauss2(&a, &b); co += sn * a; si += sn * b; }
        fir_in(&fi, co); fir_in(&fq2, si);
        float r = fir_out(&fi), q = fir_out(&fq2);
        float dr = r * pr + q * pi_, di = q * pr - r * pi_; pr = r; pi_ = q;
        double y = (dr == 0 && di == 0) ? 0 : atan2f(di, dr) * FS / (2 * M_PI);   /* Hz */
        for (int i = 0; i < nbq; i++) y = biq(&bq[i], y);
        if (o_rxhp > 0) { hpz = hpa * hpz + (1 - hpa) * y; y -= hpz; }
        fir_in(&fa, (float)y);
        if (n % 6) continue;
        double c = rint(fir_out(&fa) * o_level / 2400.0); c = c > 32767 ? 32767 : c < -32768 ? -32768 : c;
        blk[nb++] = (int16_t)c; n8++;
        if (nb < 256 && n + 6 < ns) continue;
        if (fd8) fwrite(blk, 2, (size_t)nb, fd8);
        for (int p = 0; p < nb; ) {
            p += wbe16_demod_push(&dm, blk + p, nb - p);
            while ((memset(&scr, 0xA5, sizeof scr), wbe16_demod_poll(&dm, &scr, &f))) {
                /* 48k index of symbol k: (k - off + SPAN)/st + dly */
                double t48 = f.sample_pos * 6.0 - dly, k = t48 * st + off - SPAN;
                double x = (k - WBE16_PREAMBLE_SYMS) / 288; long fi_ = lrint(x);
                if (f.crc_ok) { double e = (x - (double)fi_) * 480; tmean += e; tsq += e * e; tn++; }
                ACCOUNT(fi_);
            }
        }
        nb = 0;
    }
    if (fiq) fclose(fiq);
    if (fd8) { fclose(fd8); fprintf(stderr, "dump8k: symbol k of frame data (k=0 first sync) at 8k index (%d + k - %.9f + %d)/%.12f/6 + %.6f\n", WBE16_PREAMBLE_SYMS, off, SPAN, st, dly / 6); }
    if (o_fd > 0) cov = pw / (double)ns;
    if (tn && !o_csv) { tmean /= (double)tn; printf("timing: mean %.2f, sd %.2f samples (floor of position, so mean about -0.5)\n", tmean, sqrt(fmax(tsq / (double)tn - tmean * tmean, 1e-9))); }

report:;
    long lost = N - ngot, critfail = critbad - undet + lost;
    double raw = nbits ? (double)nerr / (double)nbits : 0;
    if (o_soft) { FILE *fs = fopen(o_soft, "wb"); if (!fs) { perror(o_soft); return 1; } fwrite(sv, WBE16_VOICE_BITS, (size_t)N, fs); fclose(fs); }
    FILE *fo = fopen(outn, "wb"); if (!fo) { perror(outn); return 1; } fwrite(ov, 57, (size_t)N, fo); fclose(fo);
    char *fn = malloc(strlen(outn) + 8); sprintf(fn, "%s.flags", outn); fo = fopen(fn, "wb"); fwrite(fl, 1, (size_t)N, fo); fclose(fo);
    if (fq) fclose(fq);
    static const double csz[3] = { 200, 72, 72 };
    double ub[3], gb[3]; for (int i = 0; i < 3; i++) { ub[i] = ngot ? (double)uerr[i] / (csz[i] * (double)ngot) : 0; gb[i] = ngood ? (double)gerr[i] / (csz[i] * (double)ngood) : 0; }
    if (o_csv) {
        /* frames,lost,rawBER,signBER,magBER,critFER,undet,undet_crc_only,unprotected BER by class x3 (good frames only),sig_fail,sig_wrong,meanpower */
        printf("%ld,%ld,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.3f\n", N, lost, raw,
               nbits ? 2.0 * (double)esign / (double)nbits : 0, nbits ? 2.0 * (double)emag / (double)nbits : 0,
               (double)(critfail + undet) / (double)N, (double)undet / (double)N, (double)undet_raw / (double)N,
               gb[0], gb[1], gb[2], (double)(sigbad + lost) / (double)N, (double)sigund / (double)N, cov);
    } else {
        printf("frames %ld, demodulated %ld, never found %ld (first found: %ld), duplicates %ld, outside %ld\n", N, ngot, lost, first, dup, extra);
        if (o_ber < 0) printf("C/N(12.5k) %.2f dB, Eb/N0 %.2f dB, Doppler %.1f Hz%s\n", o_cn, o_cn + 10 * log10(12500.0 / 9600), o_fd, o_fd > 0 ? "" : " (none)");
        if (o_fd > 0) printf("measured mean carrier power %.3f (1 expected)\n", cov);
        printf("raw BER (demodulated frames, 544 payload bits)  %.3e  (sign bits %.3e, magnitude bits %.3e)\n", raw, nbits ? 2.0 * (double)esign / (double)nbits : 0, nbits ? 2.0 * (double)emag / (double)nbits : 0);
        printf("critical field FER (bad + lost + undetected) %.3e  (%ld)\n", (double)(critfail + undet) / (double)N, critfail + undet);
        printf("undetected: %ld of %ld frames = %.2e;  with the CRC alone it would be %ld\n", undet, N, (double)undet / (double)N, undet_raw);
        printf("unprotected voice bit BER, bits 109-308 / 309-380 / 381-452: %.3e %.3e %.3e\n", ub[0], ub[1], ub[2]);
        printf("  same, counting only frames with crc_ok:                 %.3e %.3e %.3e\n", gb[0], gb[1], gb[2]);
        printf("frames rescued by the list decoder: %ld\n", nlist);
    }
    return 0;
}
