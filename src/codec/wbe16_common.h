/* SPDX-License-Identifier: GPL-3.0-or-later OR LicenseRef-WBE16-Commercial
 * Copyright (C) 2026 Cristian Termure (YO3TCO) <yo3tco@gmail.com>. See NOTICE and COMMERCIAL.md */
/* WBE16 (WideBand Evolution Codec 16), integer implementation: what encoder (wbe16_tx.c) and decoder
 * (wbe16_rx.c) have in common. Each of the two files can be loaded alone, so all of this is static and is
 * compiled into both; the tables (tab_fix.c) exist once, in flash.
 *
 * Number formats (Qn: n fractional bits)
 *   signals (bands, excitation, synthesis) int32 Q10, held within +-2^28 (18 dB above full scale)
 *   LPC coefficients int32 Q21, LSF int32 Q15 radians, gains gp Q14, gc Q16, logarithms log2 in Q16
 *   search vectors: int16, scaled so that their energy stays under 2^30 (products then never overflow, Cauchy)
 * Everything the decoder must repeat bit for bit in the encoder (LSF decoding, adaptive codebook, gain prediction,
 * excitation) is one function used by both. */
#ifndef WBE16_COMMON_H
#define WBE16_COMMON_H
#include <stddef.h>
#include <string.h>
#include "wbe16.h"
#include "wbe16_fmt.h"
#include "vk.h"
#include "tab_fix.h"

#define NI __attribute__((noinline, unused))
#define UNUSED __attribute__((unused))
#ifdef WBE16_COLD_SECTION
#define COLD __attribute__((noinline, unused, section(WBE16_COLD_SECTION)))	/* may stay in flash when the rest runs from RAM */
#else
#define COLD NI
#endif
#ifndef HOT
#define HOT NI		/* e.g. section(".ramfunc") on the radio */
#endif
typedef int16_t i16;
typedef int32_t i32;
typedef int64_t i64;
typedef uint32_t u32;
typedef uint64_t u64;

#define LPO 10
#define SUB 40
#define WIN 240
#define LA 40		/* look-ahead */
#define PRE 40		/* past samples of each band the windows and filters reach */
#define EXH 160
#define SQ 10		/* signals */
#define AQ 21		/* LPC coefficients */
#define PI15 102944	/* pi, Q15 */
#define SMAX (1 << 28)
#define L2(x) ((i32)((x) * 65536.0))	/* a constant for the log domain, folded by the compiler */
#define FRAC(x, q) ((i32)((x) * (double)(1ll << (q)) + ((x) < 0 ? -.5 : .5)))
#define ROUND(x, s) (((x) + (1 << ((s) - 1))) >> (s))

typedef struct { i32 lsfa[N_A], interp, lsfr[N_R], lag[12], gain[12], code[12], hbl[3], hbg[3][2]; } par_t;
#define FIELDS ((int)(sizeof(par_t) / 4))

/* ---------- scalar arithmetic ---------- */
static inline i32 mulshr(i32 a, i32 b, int s) { return (i32)(vk_mul64(a, b) >> s); }
static inline i32 clampi(i32 v, i32 lo, i32 hi) { return v < lo ? lo : v > hi ? hi : v; }
static inline i32 iabs(i32 v) { return v < 0 ? -v : v; }
static inline i32 sgnshl(i32 v, int s) { return (i32)((u32)v << s); }
static inline i32 sat64(i64 v, i32 lim) { return v > lim ? lim : v < -lim ? -lim : (i32)v; }

/* log2 of v > 0, Q16 (error under 1e-4); v = 0 counts as 1 */
static NI i32 lg2(u32 v)
{
	int n = ck_clz32(v | !v);
	u32 m = (v | !v) << n;			/* 1.0 at bit 31 */
	i32 i = (m >> 25) & 63, f = (m >> 10) & 0x7FFF;

	return ((31 - n) << 16) + LOG2T[i] + (((LOG2T[i + 1] - LOG2T[i]) * f + 0x4000) >> 15);
}
static UNUSED i32 lg2l(u64 v)
{
	u32 h = (u32)(v >> 32);
	int n;

	if (!h) return lg2((u32)v);
	n = 32 - ck_clz32(h);
	return lg2((u32)(v >> n)) + (n << 16);
}
/* 2^(l / 65536) in Q30, 1 <= result < 2 for the fraction; *e takes the integer part */
static UNUSED i32 exp2m(i32 l, int *e)
{
	i32 i = (l >> 10) & 63, f = l & 1023;

	*e = l >> 16;
	return EXP2T[i] + mulshr(EXP2T[i + 1] - EXP2T[i], f, 10);
}
/* 2^(l / 65536) as an integer, saturated below 2^30 */
static NI i32 ex2(i32 l)
{
	int e;
	i32 m;

	if (l >= 30 << 16) return (1 << 30) - 1;
	if (l < -(1 << 16)) return 0;
	m = exp2m(l, &e);
	return e >= 0 ? (i32)(((u32)m + (1u << (29 - e))) >> (30 - e)) : (m >= 1 << 30 ? 1 : 0);
}
/* n / d in Q31 for 0 <= n < d, d >= 2^16: two steps of 16 / 15 bits */
static UNUSED i32 divq31(u32 n, u32 d)
{
	int s = ck_clz32(d);
	u32 dh, dl, q1, q0, r, p;

	d <<= s;
	n <<= s;
	dh = d >> 16;
	dl = d & 0xFFFF;
	q1 = n / dh;			/* n : 0 / d, digits base 2^16 */
	r = n - q1 * dh;
	p = q1 * dl;
	while (q1 > 0xFFFF || (r <= 0xFFFF && p > r << 16)) {
		q1--;
		r += dh;
		p -= dl;
		if (r > 0xFFFF) break;
	}
	n = (r << 16) - p;
	q0 = n / dh;
	r = n - q0 * dh;
	p = q0 * dl;
	while (q0 > 0xFFFF || (r <= 0xFFFF && p > r << 16)) {
		q0--;
		r += dh;
		p -= dl;
		if (r > 0xFFFF) break;
	}
	return (i32)(((q1 << 16) | q0) >> 1);
}
static HOT void copy32(i32 *d, const i32 *s, int n)
{
	for (; n >= 4; n -= 4, s += 4, d += 4) {
		i32 a = s[0], b = s[1], c = s[2], e = s[3];

		d[0] = a;
		d[1] = b;
		d[2] = c;
		d[3] = e;
	}
	while (n-- > 0) *d++ = *s++;
}

/* sum of (x[i] >> 4)^2: no overflow for any |x| <= 2^31, n <= 240, a multiple of 4 */
static HOT i64 nrg4(const i32 *x, int n) { return vk_nrg4(x, n); }
static UNUSED i32 maxabs(const i32 *x, int n)
{
	u32 m = 0;

	for (int i = 0; i < n; i++) m |= (u32)(x[i] ^ (x[i] >> 31));
	return (i32)m;			/* the or of all magnitudes: same top bit as the largest */
}
/* y = x >> s (s < 0: left); the callers' s makes it fit 16 bits. n a multiple of 4 */
static HOT void to16(const i32 *x, i16 *y, int n, int s)
{
	if (s < 0) {
		for (int i = 0; i < n; i++) y[i] = (i16)sgnshl(x[i], -s);
		return;
	}
	for (; n > 0; n -= 4, x += 4, y += 4) {
		i32 a = x[0], b = x[1], c = x[2], d = x[3];

		y[0] = (i16)(a >> s);
		y[1] = (i16)(b >> s);
		y[2] = (i16)(c >> s);
		y[3] = (i16)(d >> s);
	}
}
/* int16 copy of x with energy in [2^(b-2), 2^b); returns the right shift used (at least lo) */
static UNUSED int norm16(const i32 *x, i16 *y, int n, int b, int lo)
{
	int s = ((lg2l((u64)nrg4(x, n)) + 0xFFFF) >> 16) + 8 - b;	/* energy of x: up to 2^(..) */

	s = (s + 1) >> 1;
	if (s < lo) s = lo;
	to16(x, y, n, s);
	return s;
}

/* ---------- filters ---------- */
/* 1 / A(z), order 10 or 6; y has m past samples below it, output limited to +-2^28 */
static HOT void synth(const i32 *a, const i32 *x, i32 *y, int n)
{
	for (; n > 0; n--, y++) *y = vk_syn10(a, y, *x++);
}
static HOT void synth6(const i32 *a, const i32 *x, i32 *y, int n)
{
	for (; n > 0; n--, y++) *y = vk_syn6(a, y, *x++);
}
/* A(z); x has 10 past samples below it */
static HOT void resid(const i32 *a, const i32 *x, i32 *y, int n)
{
	for (; n > 0; n--, x++) *y++ = vk_res10(a, x, *x);
}
static UNUSED void bwx(const i32 *a, const i32 *g, i32 *b)
{
	b[0] = a[0];
	for (int i = 1; i <= LPO; i++) b[i] = mulshr(a[i], g[i], 31);
}

/* ---------- LSF ---------- */
/* cos(pi u / 65536) in Q30, 0 <= u <= 65536 */
static UNUSED i32 cosu(i32 u)
{
	i32 i = (u + 128) >> 8, d = u - (i << 8), c = COS[i], s = i <= 128 ? COS[128 - i] : COS[i - 128];
	i32 t = d * 51472;		/* d pi / 65536 in Q30 */

	return c - mulshr(s, t, 30) - (mulshr(mulshr(t, t, 30), c, 31));
}
static inline i32 lsfu(i32 l) { return clampi(mulshr(l, 1367130551, 31), 0, 65536); }	/* Q15 rad to pi / 65536 */
/* LSF (Q15 rad) to LPC (Q21), order m = 10 or 6 */
static NI void lsf2a(const i32 *l, i32 *a, int m)
{
	int h = m >> 1;
	i32 f[2][6];

	for (int s = 0; s < 2; s++) {
		i32 *F = f[s], b;

		F[0] = 1 << AQ;
		b = -cosu(lsfu(l[s]));				/* Q30, times 2 is in the shifts */
		F[1] = ROUND(b, 30 - AQ - 1);
		for (int i = 2; i <= h; i++) {
			b = -cosu(lsfu(l[2 * (i - 1) + s]));
			F[i] = mulshr(b, F[i - 1], 29) + 2 * F[i - 2];
			for (int j = i - 1; j > 1; j--) F[j] += mulshr(b, F[j - 1], 29) + F[j - 2];
			F[1] += ROUND(b, 30 - AQ - 1);
		}
	}
	for (int i = h; i > 0; i--) {
		f[0][i] += f[0][i - 1];
		f[1][i] -= f[1][i - 1];
	}
	a[0] = 1 << AQ;
	for (int i = 1; i <= h; i++) {
		a[i] = (f[0][i] + f[1][i]) >> 1;
		a[m + 1 - i] = (f[0][i] - f[1][i]) >> 1;
	}
}
static COLD void lsf_fix(i32 *l, int m, i32 gap)
{
	i32 g9 = gap * 9 / 10;

	for (int k = 0; k < 4; k++) {
		int ok = 1;

		if (l[0] < gap) l[0] = gap;
		for (int i = 1; i < m; i++) {
			if (l[i] < l[i - 1] + gap) {
				i32 c = (l[i] + l[i - 1]) >> 1;

				l[i - 1] = c - (gap >> 1);
				l[i] = c + ((gap + 1) >> 1);
				ok = 0;
			}
		}
		if (l[m - 1] > PI15 - gap) l[m - 1] = PI15 - gap;
		if (ok) break;
	}
	if (l[0] < gap) l[0] = gap;
	for (int i = 1; i < m; i++) if (l[i] < l[i - 1] + g9) l[i] = l[i - 1] + g9;
}
static COLD void add_cb(i32 *q, const i16 *v, int n, int s)
{
	for (int i = 0; i < n; i++) q[i] += (i32)v[i] * (1 << s);
}
/* the residual vectors of an index set, Q18 */
static COLD void lsf_sum(const par_t *p, i32 *a, i32 *r)
{
	memset(a, 0, LPO * sizeof *a);
	memset(r, 0, 20 * sizeof *r);
#define X(k, bits) add_cb(a, CB_A##k + p->lsfa[k] * LPO, LPO, 18 - Q_A##k);
	FMT_A(X)
#undef X
#define X(k, bits) add_cb(r, CB_R##k + p->lsfr[k] * 20, 20, 18 - Q_R##k);
	FMT_R(X)
#undef X
}
/* the three LSF sets of a superframe from those (Q18) and the interpolator (Q14), Q15 */
static COLD void lsf_val(const i32 *a, const i32 *r, const i32 *w, const i32 *prev, i32 l[3][LPO])
{
	for (int i = 0; i < LPO; i++) l[2][i] = LSF_MEAN[i] + mulshr(prev[i] - LSF_MEAN[i], LSF_PRED[i], 15) + ROUND(a[i], 3);
	lsf_fix(l[2], LPO, FRAC(.03, 15));
	for (int f = 0; f < 2; f++) {
		for (int i = 0; i < LPO; i++)
			l[f][i] = l[2][i] + mulshr(prev[i] - l[2][i], w[f], 14) + ROUND(r[f * LPO + i], 3);
		lsf_fix(l[f], LPO, FRAC(.03, 15));
	}
}
static UNUSED void lsf_dec(const par_t *p, const i32 *prev, i32 l[3][LPO])
{
	i32 a[LPO], r[20], w[2] = { INTERP[p->interp * 2], INTERP[p->interp * 2 + 1] };

	lsf_sum(p, a, r);
	lsf_val(a, r, w, prev, l);
}
/* subframe k (0-3) between two LSF sets: weights 3/4, 1/2, 1/4, 0 of the old one */
static UNUSED void lsf_mix(const i32 *o, const i32 *n, i32 *l, int m, int k)
{
	for (int i = 0; i < m; i++) l[i] = ((3 - k) * o[i] + (k + 1) * n[i] + 2) >> 2;
}

/* ---------- bits ---------- */
typedef struct { uint8_t f, step, hi, lo; uint16_t mask; } ord_t;
static const ord_t ORDER[] = {
#define X(fld, step, mask, hi, lo) { (uint8_t)(offsetof(par_t, fld) / 4), step, hi, lo, mask },
	FMT_ORDER(X)
#undef X
};
/* the widths must add up to the frame */
#define PC4(m) (((m) & 1) + ((m) >> 1 & 1) + ((m) >> 2 & 1) + ((m) >> 3 & 1))
#define X(fld, step, mask, hi, lo) + (PC4(mask) + PC4((mask) >> 4) + PC4((mask) >> 8)) * ((hi) - (lo))
typedef char chk_bits[(0 FMT_ORDER(X)) == WBE16_BITS && WBE16_BYTES == (WBE16_BITS + 7) / 8 ? 1 : -1];
#undef X
/* walks the stream in its order. sl 0 and soft 0: writes (rd 0) or reads the fields; else files the soft values of the
 * bits under sl[field][bit], the critical ones as certain */
static COLD void serial(par_t *p, uint8_t *b, int rd, const int8_t *soft, i16 (*sl)[17])
{
	int pos = 0;

	if (!sl) {
		if (rd) memset(p, 0, sizeof *p);
		else memset(b, 0, WBE16_BYTES);
	}
	for (const ord_t *o = ORDER; o < ORDER + sizeof ORDER / sizeof *ORDER; o++) {
		int f = o->f;

		for (u32 m = o->mask; m; m >>= 1, f += o->step) {
			i32 *v = (i32 *)p + f;

			if (m & 1) for (int n = o->hi - 1; n >= o->lo; n--, pos++) {
				int bit = 0x80 >> (pos & 7);

				if (sl) sl[f][n] = pos >= WBE16_CRITICAL_BITS ? soft[pos] : *v >> n & 1 ? -240 : 240;
				else if (!rd) b[pos >> 3] |= (uint8_t)(*v >> n & 1 ? bit : 0);
				else if (b[pos >> 3] & bit) *v |= 1 << n;
			}
		}
	}
}

/* ---------- excitation, common to both sides ---------- */
/* lag in thirds. 8 bits: 19 1/3 .. 84 2/3 by thirds, then 85..143 */
static UNUSED i32 lag8_dec(i32 i) { return i < 197 ? 58 + i : (i - 197 + 85) * 3; }
static UNUSED i32 lag8_enc(i32 l3) { return l3 <= 254 ? l3 - 58 : clampi((l3 + 1) / 3, 85, 143) - 85 + 197; }
static UNUSED i32 lagd_base(i32 prev) { return clampi(prev - 16, 58, 429 - 31); }

/* Adaptive codebook vector, written in place at exc[0..39] (a lag under 40 reads its own start) */
static HOT void acb(i32 *exc, i32 l3)
{
	int T = (l3 + 1) / 3, fr = l3 - 3 * T;

	if (!fr) {
		for (int n = 0; n < SUB; n++) exc[n] = exc[n - T];
		return;
	}
	{
		const i32 *c = IP[fr < 0], *e = exc - T + (fr < 0 ? -9 : -10);

		for (int n = 0; n < SUB; n++) exc[n] = vk_fir20(c, e++);
	}
}
/* pulse tracks: three of 8 places, one of 16 */
static const int8_t TP[4][16] = { { 0, 5, 10, 15, 20, 25, 30, 35 }, { 1, 6, 11, 16, 21, 26, 31, 36 }, { 2, 7, 12, 17, 22, 27, 32, 37 },
	{ 3, 8, 13, 18, 23, 28, 33, 38, 4, 9, 14, 19, 24, 29, 34, 39 } };
static const int8_t TSH[4] = { 10, 7, 4, 0 }, TBITS[4] = { 3, 3, 3, 4 };	/* place fields of the 17-bit code; signs above */
static UNUSED void sharp(i16 *v, int T, i32 b) { for (int n = T; n < SUB; n++) v[n] = (i16)(v[n] + ((b * v[n - T] + 8192) >> 14)); }
/* four signed pulses with pitch sharpening, Q13 (magnitude under 2.5); b Q14 */
static UNUSED void code_vec(int c, i16 *v, int T, i32 b)
{
	memset(v, 0, SUB * sizeof *v);
	for (int k = 0; k < 4; k++)
		v[TP[k][c >> TSH[k] & ((1 << TBITS[k]) - 1)]] = c >> (16 - k) & 1 ? -8192 : 8192;
	sharp(v, T, b);
}
/* predicted fixed codebook gain, log2 Q16; ec: energy of the code vector, Q26 */
static UNUSED i32 gpred(const i32 *U, i32 ec)
{
	i32 p = GMEAN_L + mulshr(U[0], FRAC(.68, 15), 15) + mulshr(U[1], FRAC(.58, 15), 15) +
		mulshr(U[2], FRAC(.34, 15), 15) + mulshr(U[3], FRAC(.19, 15), 15);

	return p - ((lg2((u32)ec) - (26 << 16) - L2(5.321928095)) >> 1);	/* log2(40) */
}
static UNUSED void upush(i32 *U, i32 u) { U[3] = U[2]; U[2] = U[1]; U[1] = U[0]; U[0] = u; }
#define GC_MAX (12000 << 16)
/* fixed codebook gain Q16 from the prediction and the gain factor, Q13 */
static UNUSED i32 gc_of(i32 lg0, i32 gm)
{
	i64 g = ((i64)ex2(lg0 + (16 << 16)) * gm) >> 13;

	return g > GC_MAX ? GC_MAX : (i32)g;
}
/* exc = gp v + gc c, limited to 16-bit full scale; v in place */
static HOT void excite(i32 *exc, const i16 *c, i32 gp, i32 gc)
{
	i32 g = gp << 14;		/* Q28 */

	for (int n = 0; n < SUB; n++) {
		i32 e = ck_mulhi(exc[n] * 16, g);

		if (c[n]) e += mulshr(gc, c[n], 19);
		exc[n] = clampi(e, -(32768 << SQ), 32767 << SQ);
	}
}
static inline i32 sharpen(i32 gpq) { return gpq > FRAC(.8, 14) ? FRAC(.8, 14) : gpq; }

#endif
