/* SPDX-License-Identifier: GPL-3.0-or-later OR LicenseRef-WBE16-Commercial
 * Copyright (C) 2026 Cristian Termure (YO3TCO) <yo3tco@gmail.com>. See NOTICE and COMMERCIAL.md */
/* WBE16 decoder with its refinement network. See wbe16_common.h */
#include "wbe16_common.h"
#include "wbe16_guard.h"
/* refinement network for both bands: short-time spectra (window of 240 samples every 120, transform of 256), a small
 * recurrent network (dense tanh, GRU, sigmoid gains of 0..2.5: 129 for the bins below 4 kHz, 16 for bands of 8 bins above),
 * overlap-add. The gains for a step come one step later, when the next one has been seen */
#ifndef WBE16_NET_H
#define WBE16_NET_H "net_fix.h"
#endif
#include WBE16_NET_H
#define NN 256		/* transform */
#define NWI 240		/* window */
#define NH 120		/* step */
#define NHOP 4		/* steps a frame */
#define NF 129
#define NB 16		/* bands of the high band: bins 8 k .. 8 k + 7, the last one also 128 */
#define NFT (NF + NB + 3)	/* features, padded */
#define NMK (NF + NB + 1)	/* gains, padded */

typedef i16 __attribute__((may_alias)) i16a;	/* the spectra lie in memory that also holds 32-bit samples */
typedef struct {		/* of one band */
	i16 x[NH];			/* the last input samples */
	i16 ola[NH];			/* second half of the last window */
	i16 z[NN];			/* the last spectrum, waiting for its gains */
	i32 ex, eola, ez, k;		/* exponents */
} stft_t;
struct wbe16_dec {
	wbe16_guard gd;
#ifndef WBE16_NO_NET
	stft_t st[2];			/* low, high */
	i16 gru[NET_G];			/* Q15 */
#endif
	i32 lsf_old[LPO], lsfh[6];
	i32 ebuf[EXH];
	i32 U[4], ms[LPO], hx[6];
	i32 gpq, gcs, env, hg, lg[4], lost;
	i16 ql[32], qh[32];		/* synthesis filter memory, exponents */
	i32 eql, eqh;
	u32 seed;
	i32 lag3, hbl[3];		/* of the last good frame */
};
/* what the decoder synthesises from: table look-ups, or expected values when bits are doubtful */
typedef struct {
	i32 a[LPO], r[20], w[2];	/* LSF residuals Q18, interpolator Q14 */
	i32 gp[12], gm[12], um[12];	/* gains Q14, Q13, the latter's log2 Q16, limited */
	i32 lag[12];
	i32 hl[3][6], hg[3][4];		/* high band: LSF Q15, gains dB Q9 */
	i16 c[12][SUB];			/* pulses, Q13; filled for doubtful frames only */
} val_t;
typedef struct {
	i32 band[2][32 + NH + 480];	/* low, high; the spectra replace the samples, the refined samples the spectra */
	union {
		struct { union { i32 exc[EXH + 480]; i16 sl[FIELDS][17]; } x; val_t v; } s;
		struct {
			union {
				struct { i16 ft[NHOP][NFT]; i32 e[NHOP][NET_E]; } x;
				i32 a[NHOP][3 * NET_G];
				struct { i32 mask[NHOP][NMK]; i16 z[NN], ola[NH]; } m;
			} p;
			union { struct { i16 u[NHOP][NET_E], v[NHOP][NET_G]; } h; i32 z[NN]; } q;
		} n;
		struct { i16 df[512 + 4], sm[512 + 4]; } f;
	} q;
} work_t;
static work_t *WP;	/* the caller's work memory, set by each call */
#define W (*WP)
typedef char chk_state[sizeof(wbe16_dec) <= WBE16_DEC_STATE ? 1 : -1], chk_work[sizeof(work_t) <= WBE16_DEC_SCRATCH ? 1 : -1];

/* 1 / (1 + e^-v), v Q16, result Q15 */
static inline i32 sigm(i32 v)
{
	i32 a = iabs(v), i = a >> 11, t;
	const i16 *p = SIGT + (i > 255 ? 0 : i);

	if (__builtin_expect(i > 255, 0)) t = 32757;	/* from 8 up */
	else t = p[0] + (((p[1] - p[0]) * (a & 2047)) >> 11);
	return v < 0 ? 32768 - t : t;
}
static inline i32 tanhq(i32 v) { return 2 * sigm(2 * v) - 32768; }

/* n values to 16 bits with a common exponent, and back */
static HOT int pack16(const i32 *x, i16a *y, int n)
{
	int s = 17 - ck_clz32((u32)maxabs(x, n) | 1);
	i32 r;

	if (s < 0) s = 0;
	r = s ? 1 << (s - 1) : 0;
	for (int i = 0; i < n; i++) y[i] = (i16)ck_sat16((x[i] + r) >> s);
	return s;
}
static HOT void unpack16(const i16 *y, int s, i32 *x, int n) { for (int i = 0; i < n; i++) x[i] = y[i] * (1 << s); }

#ifndef WBE16_NO_NET
/* ---------- complex FFT of 128 points, in place, result / 128; z holds re, im pairs, |re|, |im| < 2^29 ---------- */
static inline i32 sinq(int k) { return k <= 128 ? COS[128 - k] : COS[k - 128]; }	/* sin(pi k / 256), 0 <= k <= 256 */
/* two radix-2 steps at a time; twiddles in Q30, so their high words are the quarters wanted */
static inline __attribute__((always_inline)) void fft_pass(i32 *z, const i32 *w, const int m)
{
	const int b2 = 2 * m;

	for (i32 *p = z; p < z + 256; p += 4 * b2) {
		i32 *p1 = p + b2, *p2 = p1 + b2, *p3 = p2 + b2;
		i32 tr = p1[0] >> 2, ti = p1[1] >> 2, br = p2[0] >> 2, bi = p2[1] >> 2, ur = p3[0] >> 2, ui = p3[1] >> 2;

		i32 u = p[0] >> 2, v = p[1] >> 2, ar = u + tr, ai = v + ti, dr = u - tr, di = v - ti, cr = br + ur, ci = bi + ui;

		p[0] = ar + cr;
		p[1] = ai + ci;
		p2[0] = ar - cr;
		p2[1] = ai - ci;
		br -= ur;
		bi -= ui;
		p1[0] = dr + bi;	/* - i (b) */
		p1[1] = di - br;
		p3[0] = dr - bi;
		p3[1] = di + br;
	}
	for (int j = 1; j < m; j++, w += 6)
		for (i32 *p = z + 2 * j; p < z + 256; p += 4 * b2) vk_bf4(p, w, b2);
}
static HOT void fft128(i32 *z)
{
	for (const uint8_t *s = NET_SWAP; s < NET_SWAP + sizeof NET_SWAP; s += 2) {	/* bit reversal */
		i32 *p = z + 2 * s[0], *q = z + 2 * s[1], a = p[0], b = p[1], c = q[0], d = q[1];

		p[0] = c;
		p[1] = d;
		q[0] = a;
		q[1] = b;
	}
	for (i32 *p = z; p < z + 256; p += 4) {
		i32 a = p[0] >> 1, b = p[1] >> 1, c = p[2] >> 1, d = p[3] >> 1;

		p[0] = a + c;
		p[1] = b + d;
		p[2] = a - c;
		p[3] = b - d;
	}
	fft_pass(z, NET_TW, 2);
	fft_pass(z, NET_TW + 6, 8);
	fft_pass(z, NET_TW + 48, 32);
}
/* X[k] and X[128 - k] of a real 256-point transform from those of the packed complex one, and back (inv): halves of
 * sum and difference, the latter turned by -i e^(-i pi k / 128), or by its conjugate */
static HOT void split(i32 *z, int inv)
{
	i32 a = z[0], b = z[1];

	if (!inv) {
		z[0] = a + b;		/* bins 0 and 128, both real, share the first place */
		z[1] = a - b;
	} else {
		z[0] = (a >> 1) + (b >> 1);
		z[1] = (a >> 1) - (b >> 1);
	}
	for (int k = 1; k <= 64; k++) {
		i32 *p = z + 2 * k, *q = z + 256 - 2 * k;
		i32 er = (p[0] >> 1) + (q[0] >> 1), ei = (p[1] >> 1) - (q[1] >> 1);
		i32 dr = (p[0] >> 1) - (q[0] >> 1), di = (p[1] >> 1) + (q[1] >> 1), c = COS[2 * k], s = sinq(2 * k), tr, ti;

		/* odd part: O = -i D; forward X = E + W O, W = c - i s; back Z = E + i conj(W) (D) */
		if (!inv) {
			vk_cmul(di, -dr, c, s, &tr, &ti);
			tr *= 4;
			ti *= 4;
		} else {
			vk_cmul(dr, -di, c, s, &ti, &tr);	/* conj(W) D = conj(W conj D); i times that */
			tr *= 4;
			ti *= 4;
		}
		p[0] = er + tr;
		p[1] = ei + ti;
		q[0] = er - tr;
		q[1] = ti - ei;
	}
}

/* ---------- network ---------- */
/* y[r] += sum of w[r][i] x[i], Q16, for `hops` vectors x (xs apart) and results y (ys apart): the hops take turns on each
 * pair of rows, so that weights in flash are fetched once. |x| <= 1024, ni <= 148, a multiple of 16 or 4 more. Two rows share the words:
 * with P = w1 2^28 + u0 (u0 = w0 + 8) one 32 x 32 -> 64 multiply-accumulate serves both, u0's sum in the low 28 bits.
 * The scales of the rows are sc 2^sh */
static HOT void dense(const i32 *w, const i16 *sc, int sh, const i16 *x, int xs, int ni, int no, i32 *y, int ys, int hops)
{
	i32 off[NHOP];

	for (int f = 0; f < hops; f++) {
		i32 s = 0;

		for (int i = 0; i < ni; i++) s += x[f * xs + i];
		off[f] = s * 8;
	}
	for (; no > 0; no -= 2, y += 2, sc += 2) {
		const i32 *next = w;
		const i16 *xf = x;
		i32 *yf = y;

		for (int f = 0; f < hops; f++, xf += xs, yf += ys) {
			i32 h, lo;
			u32 l;

			next = ni & 15 ? vk_row4t(w, xf, xf + ni, &h, &l) : vk_row4(w, xf, xf + ni, &h, &l);
			lo = (i32)(l << 4) >> 4;
			yf[0] += ck_mulhi((lo - off[f]) * 512, sc[0] << sh);
			yf[1] += ck_mulhi((i32)((((u32)h << 4 | l >> 28) + (lo < 0)) * 512), sc[1] << sh);
		}
		w = next;
	}
}

/* one step of the recurrent layer: a: bias and input part in, hs: the state */
static HOT void gru(i32 *a, i16 *hs, i16 *v)
{
	for (int i = 0; i < NET_G; i++) v[i] = (i16)((hs[i] + 32) >> 6);
	dense(NW_WH, NS_WH, SH_WH, v, 0, NET_G, 2 * NET_G, a, 0, 1);
	for (int i = 0; i < NET_G; i++) {
		a[i] = sigm(a[i]);					/* z */
		v[i] = (i16)((sigm(a[NET_G + i]) * hs[i] + (1 << 20)) >> 21);	/* r h, Q9 */
	}
	dense(NW_WH + NET_G * NET_G / 4, NS_WH + 2 * NET_G, SH_WH, v, 0, NET_G, NET_G, a + 2 * NET_G, 0, 1);
	for (int i = 0; i < NET_G; i++) {
		i32 c = tanhq(a[2 * NET_G + i]), h = hs[i];

		h = c + (((h - c) * (a[i] >> 1) + (1 << 13)) >> 14);
		h = clampi(h, -32767, 32767);
		hs[i] = (i16)h;
		v[i] = (i16)((h + 32) >> 6);
	}
}
/* four feature vectors (Q8) to four sets of gains, Q29 */
static COLD void net_masks(i16 *h)
{
	i32 (*a)[3 * NET_G] = W.q.n.p.a, (*e)[NET_E] = W.q.n.p.x.e, *m = W.q.n.p.m.mask[0];
	i16 (*u)[NET_E] = W.q.n.q.h.u, (*v)[NET_G] = W.q.n.q.h.v;

	for (int f = 0; f < NHOP; f++) copy32(e[f], NC_EB, NET_E);
	dense(NW_E, NS_E, SH_E, W.q.n.p.x.ft[0], NFT, NFT, NET_E, e[0], NET_E, NHOP);
	for (int f = 0; f < NHOP; f++) for (int i = 0; i < NET_E; i++) u[f][i] = (i16)((tanhq(e[f][i]) + 32) >> 6);
	for (int f = 0; f < NHOP; f++) copy32(a[f], NC_B, 3 * NET_G);
	dense(NW_WX, NS_WX, SH_WX, u[0], NET_E, NET_E, 3 * NET_G, a[0], 3 * NET_G, NHOP);
	for (int f = 0; f < NHOP; f++) gru(a[f], h, v[f]);
	for (int f = 0; f < NHOP; f++) copy32(m + f * NMK, NC_OB, NMK);
	dense(NW_O, NS_O, SH_O, v[0], NET_G, NET_G, NMK, m, NMK, NHOP);
	for (int i = 0; i < NHOP * NMK; i++) m[i] = sigm(m[i]) * 40960;	/* 2.5 in Q29 */
}
/* z *= the window (sin(pi i / 240), symmetric) times 4, after a shift left by l; odd samples times sg too */
static HOT void window(const i32 *x, i32 *z, int l, int sg)
{
	const i32 *w = NETWIN, *u = NETWIN + NH;

	for (int i = 0; i < NH; i += 2, w += 2, u -= 2) {
		i32 a = w[0], b = w[1] * sg, c = u[0], d = u[-1] * sg;

		z[i] = ck_mulhi(sgnshl(x[i], l), a);
		z[i + 1] = ck_mulhi(sgnshl(x[i + 1], l), b);
		z[NH + i] = ck_mulhi(sgnshl(x[NH + i], l), c);
		z[NH + i + 1] = ck_mulhi(sgnshl(x[NH + i + 1], l), d);
	}
}
/* log2(p + 100) as a feature: scaled as in training, Q8. p has the scale 2^2k */
static i16 feature(i64 p, int k, int b)
{
	i32 l = lg2l((u64)(p + (k < 0 ? 25 : (i64)100 << 2 * k))) - 2 * k * 65536;

	l = mulshr(l, NC_FS[b], 24) - NC_FO[b];		/* Q16 */
	return (i16)clampi((l + 128) >> 8, -1024, 1024);
}
/* spectrum of 240 samples x (Q10) in W's z, times 2^(10 + k - 7), and its features; returns k */
static HOT int spectrum(const i32 *x, i16 *ft, int high)
{
	i32 *z = W.q.n.q.z;
	int k = ck_clz32((u32)maxabs(x, NWI) | 1) - 4;		/* |x| 2^k under 2^28 */
	i64 p = 0;

	window(x, z, k + 2, 1);
	memset(z + NWI, 0, (NN - NWI) * sizeof *z);
	fft128(z);
	split(z, 0);
	for (int b = 0; b < NF; b++) {
		i32 re = b == 128 ? z[1] : z[2 * b], im = b == 0 || b == 128 ? 0 : z[2 * b + 1];

		re >>= 3;
		im >>= 3;
		p += vk_mul64(re, re) + vk_mul64(im, im);
		if (!high) *ft++ = feature(p, k, b);
		else if (b < 127 && (b & 7) == 7) *ft++ = feature(p, k, NF + (b >> 3));
		else if (b == 128) *ft++ = feature(p, k, NF + NB - 1);
		else continue;
		p = 0;
	}
	return k;
}
/* the spectrum s 2^es times the gains, back to windowed samples in W's z, Q10 */
static HOT void resynth(const i16a *s, int es, const i32 *mask, int k, int high)
{
	i32 *z = W.q.n.q.z;
	int l, r, h, sh = high ? 3 : 0;

	z[0] = ck_mulhi(s[0] * (1 << es), mask[0]);
	z[1] = ck_mulhi(s[1] * (1 << es), mask[127 >> sh]);
	if (!high) z[1] = ck_mulhi(s[1] * (1 << es), mask[128]);
	for (int b = 1; b < 128; b++) {
		i32 m = mask[b >> sh];

		z[2 * b] = ck_mulhi(s[2 * b] * (1 << es), m);
		z[2 * b + 1] = ck_mulhi(s[2 * b + 1] * (1 << es), m);
	}
	split(z, 1);
	for (int i = 1; i < NN; i += 2) z[i] = -z[i];		/* back through the forward transform: conjugate before and after */
	fft128(z);
	/* 1 / 8 of the mask's scale, 1 / 128 of the transform: 2^(10 - k) and 2^2 of the window's product. Pre-shift where there
	 * is room (|z| < 2^29) */
	k = 12 - k;
	l = k < 0 ? 0 : k > 2 ? 2 : k;
	r = k < 0 ? -k : 0;
	h = k > 2 ? k - 2 : 0;
	window(z, z, l, -1);
	if (r) for (int i = 0; i < NWI; i++) z[i] >>= r;
	if (h) {
		i32 lim = SMAX >> h;

		for (int i = 0; i < NWI; i++) z[i] = clampi(z[i], -lim, lim) * (1 << h);
	}
}
/* Both bands: 480 new samples each at band[] + 32 + NH in; 480 refined ones, 2 NH later, at band[] + 32 out. Memory: the
 * spectrum of step f takes the words 128 f .. 128 f + 127 of the band's buffer, which are all read by then (step f + 1
 * starts at 32 + 120 (f + 1)). On the way back the steps go from the last to the first, each writing its samples where
 * the spectra are done with */
static COLD void refine(wbe16_dec *d)
{
	int k[2][NHOP], es[2][NHOP];

	for (int c = 0; c < 2; c++) {
		stft_t *t = &d->st[c];
		i32 *x = W.band[c] + 32;

		unpack16(t->x, t->ex, x, NH);
		t->ex = pack16(x + 480, t->x, NH);
		for (int f = 0; f < NHOP; f++) {
			k[c][f] = spectrum(x + f * NH, W.q.n.p.x.ft[f] + c * NF, c);
			es[c][f] = pack16(W.q.n.q.z, (i16a *)(W.band[c] + 128 * f), NN);
		}
	}
	for (int f = 0; f < NHOP; f++) for (int i = NF + NB; i < NFT; i++) W.q.n.p.x.ft[f][i] = 0;
	net_masks(d->gru);
	for (int c = 0; c < 2; c++) {
		stft_t *t = &d->st[c];
		i32 *y = W.band[c] + 32 + 3 * NH, *z = W.q.n.q.z;
		i16 *old = W.q.n.p.m.z, *ola = W.q.n.p.m.ola;
		int eo = t->ez, ko = t->k, ea = t->eola;

		memcpy(old, t->z, sizeof t->z);
		memcpy(ola, t->ola, sizeof t->ola);
		memcpy(t->z, W.band[c] + 3 * 128, sizeof t->z);
		t->ez = es[c][3];
		t->k = k[c][3];
		for (int f = 3; f >= 0; f--, y -= NH) {
			const i32 *m = W.q.n.p.m.mask[f] + c * NF;

			if (f) resynth((i16a *)(W.band[c] + 128 * (f - 1)), es[c][f - 1], m, k[c][f - 1], c);
			else resynth(old, eo, m, ko, c);
			if (f == 3) t->eola = pack16(z + NH, t->ola, NH);
			else for (int i = 0; i < NH; i++) y[NH + i] += z[NH + i];
			copy32(y, z, NH);
		}
		y += NH;
		for (int i = 0; i < NH; i++) y[i] += ola[i] * (1 << ea);
	}
}

#endif
#define RND(d) ((d)->seed = (d)->seed * 1664525u + 1013904223u)
#define RND40_MUL 629287073u	/* forty steps at once */
#define RND40_ADD 2426187848u
COLD void wbe16_dec_init(wbe16_dec *d)
{
	memset(d, 0, sizeof *d);
	copy32(d->lsf_old, LSF_MEAN, LPO);
	for (int i = 0; i < 6; i++) d->lsfh[i] = PI15 * (i + 1) / 7;
	for (int i = 0; i < 4; i++) d->U[i] = -L2(1.66096405);	/* -10 dB */
	d->seed = 1;
	d->lag3 = 150;
	d->hg = -(40 << 16);
	wbe16_guard_init(&d->gd);
}

/* ---------- from bits to values ---------- */
#define FID(m) ((int)(offsetof(par_t, m) / 4))
/* Probabilities (Q28, their sum 2^28) of the values of an n-bit field that agree with its certain bits, which always lead:
 * *N of them from the returned one on, which lies within the value v as read. From the soft values of the bits, bit 0 first
 * (12 times the log-likelihood ratio, positive for 0), and the priors, Q10 */
static int probs(const i16 *L, int n, int v, const i16 *prior, i32 *P, int *Np)
{
	int N = 1;

	v &= (1 << n) - 1;
	while (n > 0 && iabs(L[n - 1]) >= 240) n--;
	v = v >> n << n;
	P[0] = 1 << 28;
	for (int k = 0; k < n; k++, N *= 2) {
		i32 one = sigm(L[k] * -5461) << 16;		/* chance of a 1, Q31 */

		for (int i = 0; i < N; i++) {
			i32 p = P[i], q = ck_mulhi(p * 2, one);

			P[i + N] = q;
			P[i] = p - q;
		}
	}
	if (prior && n) {
		i32 t = 0, r;
		int e;

		for (int i = 0; i < N; i++) t += P[i] = ck_mulhi(P[i], prior[v + i] << 16);	/* Q22; priors under 32 */
		r = exp2m((28 << 16) - lg2((u32)t | 1), &e);
		for (int i = 0; i < N; i++) P[i] = mulshr(P[i], r, 30 - e);
	}
	*Np = N;
	return v;
}
/* q += the expected vector of a codebook, shifted right by s after weighting in Q14 */
static void expct(const i16 *L, int n, int v, const i16 *prior, const i16 *cb, int d, int s, i32 *q)
{
	i32 P[128], t[20];
	int N;

	cb += probs(L, n, v, prior, P, &N) * d;
	memset(t, 0, sizeof t);
	if (N >= 8 && (d == 20 || d == 6)) {		/* eight at a time, column by column */
		for (int i = 0; i < N; i += 8, cb += 8 * d) {
			i16 p[8];
			i32 any = 0;

			for (int j = 0; j < 8; j++) any |= p[j] = (i16)(P[i + j] > FRAC(1e-4, 28) ? P[i + j] >> 14 : 0);
			if (!any) continue;
			if (d == 20) for (int k = 0; k < 20; k++) t[k] += vk_col20(cb + k, p);
			else for (int k = 0; k < 6; k++) t[k] += vk_col6(cb + k, p);
		}
	} else for (int i = 0; i < N; i++, cb += d) {
		i32 p = P[i] >> 14;

		if (P[i] > FRAC(1e-4, 28)) for (int k = 0; k < d; k += 2) {
			i32 a = p * cb[k], b = p * cb[k + 1];

			t[k] += a;
			t[k + 1] += b;
		}
	}
	for (int k = 0; k < d; k++) q[k] += s > 0 ? ROUND(t[k], s) : t[k] * (1 << -s);
}
static COLD void hard_values(const par_t *p, val_t *u)
{
	lsf_sum(p, u->a, u->r);
	for (int k = 0; k < 2; k++) u->w[k] = INTERP[p->interp * 2 + k];
	for (int i = 0; i < 12; i++) {
		int g = p->gain[i];

		u->lag[i] = i & 3 ? lagd_base(u->lag[i - 1]) + p->lag[i] : lag8_dec(p->lag[i]);
		u->gp[i] = GN_P[g];
		u->gm[i] = GN_M[g];
		u->um[i] = GN_U[g];
	}
	for (int f = 0; f < 3; f++) {
		for (int i = 0; i < 6; i++) u->hl[f][i] = CB_H[6 * p->hbl[f] + i] * 4;
		for (int k = 0; k < 4; k++) u->hg[f][k] = CB_G0[4 * p->hbg[f][0] + k] * 2 + CB_G1[4 * p->hbg[f][1] + k];
	}
}
/* expected values under the bits' reliabilities; the critical bits passed their CRC and count as certain */
static COLD void soft_values(const par_t *p, uint8_t *b, const int8_t *soft, val_t *u)
{
	i16 (*sl)[17] = W.q.s.x.sl;
	const i32 lim = FRAC(2.325349667, 16);

	serial((par_t *)p, b, 0, soft, sl);
	hard_values(p, u);
	memset(u->a, 0, sizeof u->a + sizeof u->r + sizeof u->w);
	memset(u->hl, 0, sizeof u->hl + sizeof u->hg);
	memset(u->c, 0, sizeof u->c);
#define EX(id, cb, bits, prior, d, sh, q) expct(sl[id], bits, ((const i32 *)p)[id], prior, cb, d, sh, q)
#define X(k, bits) EX(FID(lsfa) + k, CB_A##k, bits, 0, LPO, Q_A##k - 4, u->a);
	FMT_A(X)
#undef X
#define X(k, bits) EX(FID(lsfr) + k, CB_R##k, bits, 0, 20, Q_R##k - 4, u->r);
	FMT_R(X)
#undef X
	EX(FID(interp), INTERP, B_IN, PR_IN, 2, 14, u->w);
	for (int f = 0; f < 3; f++) {
		EX(FID(hbl) + f, CB_H, B_HL, PR_HL, 6, Q_H + 14 - 15, u->hl[f]);
		EX(FID(hbg) + 2 * f, CB_G0, B_G0, PR_G0, 4, 13, u->hg[f]);
		EX(FID(hbg) + 2 * f + 1, CB_G1, B_G1, PR_G1, 4, 14, u->hg[f]);
	}
	for (int i = 0; i < 12; i++) {
		i32 P[1 << B_GN], gp = 0;
		i64 lg = 0;
		int N, b0 = probs(sl[FID(gain) + i], B_GN, p->gain[i], PR_GN, P, &N);

		for (int k = 0; k < N; k++) if (P[k] > FRAC(1e-4, 28)) {
			gp += (P[k] >> 14) * GN_P[b0 + k];
			lg += vk_mul64(P[k], GN_L[b0 + k]);
		}
		u->gp[i] = ROUND(gp, 14);
		gp = (i32)(lg >> 28);
		u->gm[i] = ex2(gp + (13 << 16));
		u->um[i] = clampi(gp, -lim, lim);
		if (i & 3) {
			int m = 0;

			b0 = probs(sl[FID(lag) + i], B_DL, p->lag[i], PR_DL, P, &N);
			for (int k = 1; k < N; k++) if (P[k] > P[m]) m = k;
			u->lag[i] = lagd_base(u->lag[i - 1]) + b0 + m;
		} else {
			u->lag[i] = lag8_dec(p->lag[i]);
		}
		for (int t = 0; t < 4; t++) {
			i32 sg;

			probs(sl[FID(code) + i] + B_CODE - 1 - t, 1, 0, 0, P, &N);
			sg = (P[0] - P[1]) >> 14;		/* Q14 */
			probs(sl[FID(code) + i] + TSH[t], TBITS[t], 0, 0, P, &N);
			for (int j = 0; j < N; j++)
				if (P[j] > FRAC(1e-3, 28)) u->c[i][TP[t][j]] = (i16)((sg * (P[j] >> 14) + (1 << 14)) >> 15);
		}
	}
}

/* one 20 ms frame of the high band: pitch-modulated noise mixed with the folded low-band excitation */
static HOT void highband(wbe16_dec *d, const val_t *u, int f, int lost, i32 gps, const i32 *ex, i32 *hi)
{
	i32 lh[6], g[4], vo = gps > 1 << 14 ? 1 << 14 : gps, hm = mulshr(vo, FRAC(.35, 16), 15);	/* Q15 */
	i32 m0 = 4096 - mulshr(vo, FRAC(.6, 15), 17), mk = mulshr(vo, FRAC(.75, 16), 15);		/* Q12, Q15 */
	i32 nk = mulshr(32768 - hm, FRAC(1.7, 14), 15);						/* Q14 */

	copy32(lh, u->hl[f], 6);
	for (int k = 0; k < 4; k++) {
		if (lost) g[k] = d->lg[3] - 512 * (f * 4 + k + 1) - 12 * 512 * (d->lost - 1);
		else g[k] = u->hg[f][k];
	}
	if (!lost) copy32(d->lg, g, 4);
	for (int k = 0; k < 4; k++, hi += SUB, ex += SUB) {
		i32 l[6], a[7], x[SUB], o[6 + SUB], m, E, lgn, ga, gb, env;
		int e, s, sh = ck_clz32((u32)maxabs(ex, SUB) | 1) - 2;

		lsf_mix(d->lsfh, lh, l, 6, k);
		lsf2a(l, a, 6);
		/* ex to unit power, Q12 */
		m = exp2m((L2(5.321928095) + (12 << 16) - lg2l((u64)(nrg4(ex, SUB) + 4))) >> 1, &e);
		s = sh - 4 - e;
		env = d->env;
		for (int n = 0; n < SUB; n++) {
			i32 q = ck_mulhi(sgnshl(ex[n], sh), m) >> s, t;

			env += ck_mulhi((iabs(q) * 16 - env) * 2, FRAC(.3, 31));	/* Q16 */
			t = m0 + ck_mulhi(env * 2, mk << 12);
			t = ((i32)RND(d) >> 16) * t >> 15;
			x[n] = (((hm * q) >> 15) + ((nk * t) >> 14)) * 16;		/* Q16 */
		}
		d->env = env;
		copy32(o, d->hx, 6);
		synth6(a, x, o + 6, SUB);
		copy32(d->hx, o + SUB, 6);
		/* gain in dB Q9 to log2 Q16; 1 / rms of o */
		lgn = mulshr(g[k], FRAC(.166096405 * 128, 20), 20) + (g[k] < 3 * 512 ? L2(-1.736965594) : 0);
		lgn += L2(-.168122759) + ((L2(5.321928095) + (24 << 16) - lg2l((u64)(nrg4(o + 6, SUB) + 1))) >> 1);
		E = ((lgn > d->hg ? lgn : d->hg) >> 16) + 1;
		ga = ex2(d->hg - ((E - 30) * 65536));
		gb = ex2(lgn - ((E - 30) * 65536));
		E -= 6;
		for (int n = 0; n < SUB; n++) {
			i32 v = ck_mulhi(o[6 + n] * 4, n < 8 ? (ga >> 3) * (7 - n) + (gb >> 3) * (n + 1) : gb);

			hi[n] = E <= 0 ? v >> (E < -31 ? 31 : -E) : E > 28 ? 0 : clampi(v, -(SMAX >> E), SMAX >> E) * (1 << E);
		}
		d->hg = lgn;
	}
	copy32(d->lsfh, lh, 6);
}

/* df, sm: difference and sum of the bands, 31 past samples and 480 new ones; brought to 15 bits by a common shift */
static HOT void qmf_out(const i32 *df, const i32 *sm, i16 *out)
{
	i16 *x = W.q.f.df, *y = W.q.f.sm;
	int s = 17 - ck_clz32((u32)(maxabs(df, 511) | maxabs(sm, 511) | 1)), r;

	if (s < -6) s = -6;
	to16(df, x, 512, s);
	to16(sm, y, 512, s);
	r = SQ + 14 - s;		/* taps Q15, twice for the gain, samples Q(10 - s) */
	for (int n = 0; n < 480; n += 4, x += 4, y += 4, out += 8) {
		i32 a[4], b[4];

		ck_corr4(QMF_E16, x, 32, a);
		ck_corr4(QMF_O16, y, 32, b);
		for (int k = 0; k < 4; k++) {
			out[2 * k] = (i16)ck_sat16(((a[k] >> (r - 1)) + 1) >> 1);
			out[2 * k + 1] = (i16)ck_sat16(((b[k] >> (r - 1)) + 1) >> 1);
		}
	}
}

/* bits to the three bands' worth of parameters, excitation, both bands; low band at lo, high band at hi */
static COLD void bands(wbe16_dec *d, par_t *p, uint8_t *b, const int8_t *soft, int lost, i32 *lo, i32 *hi)
{
	i32 qo[4][LPO], *exc = W.q.s.x.exc + EXH, l3 = d->lag3;
	val_t *u = &W.q.s.v;

	copy32(qo[0], d->lsf_old, LPO);
	if (lost) {
		if (d->lost < 1000) d->lost++;
		for (int i = 0; i < LPO; i++)
			qo[1][i] = qo[2][i] = qo[3][i] = qo[0][i] + mulshr(LSF_MEAN[i] - qo[0][i], FRAC(.1, 31), 31);
		for (int f = 0; f < 3; f++) for (int i = 0; i < 6; i++) u->hl[f][i] = CB_H[6 * d->hbl[f] + i] * 4;
	} else {
		if (soft) soft_values(p, b, soft, u);
		else hard_values(p, u);
		lsf_val(u->a, u->r, u->w, d->lsf_old, qo + 1);
		copy32(d->hbl, p->hbl, 3);
	}
	copy32(W.q.s.x.exc, d->ebuf, EXH);
	copy32(d->lsf_old, qo[3], LPO);
	copy32(lo - LPO, d->ms, LPO);
	for (int f = 0; f < 3; f++) {
		i32 gps = 0;

		for (int sf = 0; sf < 4; sf++) {
			int i = f * 4 + sf, T;
			i32 l[LPO], a[LPO + 1], bt = sharpen(d->gpq), gp, gc, g;
			i16 c[SUB] __attribute__((aligned(4)));

			lsf_mix(qo[f], qo[f + 1], l, LPO, sf);
			lsf2a(l, a, LPO);
			if (!lost) l3 = u->lag[i];
			T = (l3 + 1) / 3;
			acb(exc, l3);
			if (lost) {
				i32 k = d->lost > 1 ? FRAC(.8, 15) : FRAC(.93, 15);

				gp = d->gpq > FRAC(.95, 14) ? FRAC(.95, 14) : d->gpq;
				gp = (gp * k) >> 15;
				gc = d->gcs = mulshr(d->gcs, k, 15);
				RND(d);
				code_vec((mulshr((i32)d->seed, 65535, 31) + 65536) & 131071, c, T, bt);
				g = d->U[0] - L2(.166096405);
				upush(d->U, g < -L2(2.325349667) ? -L2(2.325349667) : g);
			} else {
				code_vec(p->code[i], c, T, bt);
				gp = u->gp[i];
				gc = d->gcs = gc_of(gpred(d->U, ck_dot16a(c, c, SUB)), u->gm[i]);
				upush(d->U, u->um[i]);
				if (soft) {
					memcpy(c, u->c[i], sizeof c);
					sharp(c, T, bt);
				}
			}
			d->gpq = gp;
			gps += gp;
			excite(exc, c, gp, gc);
			synth(a, exc, lo + i * SUB, SUB);
			exc += SUB;
			/* seed as in the reference, which draws 40 unused values here */
			d->seed = d->seed * RND40_MUL + RND40_ADD;
		}
		highband(d, u, f, lost, gps >> 2, exc - 160, hi + f * 160);
	}
	copy32(d->ms, lo + 480 - LPO, LPO);
	copy32(d->ebuf, W.q.s.x.exc + 480, EXH);
	d->lag3 = l3;
	if (!lost) d->lost = 0;
}
COLD void wbe16_decode(wbe16_dec *d, const uint8_t in[WBE16_BYTES], const int8_t *soft, int status, int16_t out[WBE16_SAMPLES], void *scratch)
{
	i32 *lo, *hi;

	WP = scratch;
	lo = W.band[0] + 32 + NH;
	hi = W.band[1] + 32 + NH;
	{
		par_t p;
		uint8_t b[WBE16_BYTES];

		memcpy(b, in, sizeof b);
		serial(&p, b, 1, 0, 0);
		bands(d, &p, b, status == 2 ? soft : 0, status == 1, lo, hi);
	}
#ifndef WBE16_NO_NET
	refine(d);
	lo -= NH;
	hi -= NH;
#endif
	/* the synthesis filters run on difference and sum of the bands */
	unpack16(d->ql, d->eql, lo - 31, 31);
	unpack16(d->qh, d->eqh, hi - 31, 31);
	for (int n = 0; n < 480; n++) {
		i32 a = lo[n], h = hi[n];

		lo[n] = a - h;
		hi[n] = a + h;
	}
	d->eql = pack16(lo + 480 - 31, d->ql, 31);
	d->eqh = pack16(hi + 480 - 31, d->qh, 31);
	qmf_out(lo - 31, hi - 31, out);
	wbe16_guard_run(&d->gd, status, out, WBE16_SAMPLES);
}
uint32_t wbe16_dec_size(void) { return sizeof(wbe16_dec); }
uint32_t wbe16_dec_scratch(void) { return sizeof(work_t); }
