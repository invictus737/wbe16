/* SPDX-License-Identifier: GPL-3.0-or-later OR LicenseRef-WBE16-Commercial
 * Copyright (C) 2026 Cristian Termure (YO3TCO) <yo3tco@gmail.com>. See NOTICE and COMMERCIAL.md */
/* WBE16 encoder: See wbe16_common.h */
#include "wbe16_common.h"
struct wbe16_enc {
	i32 hpx[2], hpy[2];
	i16 qod[31], qev[31];		/* QMF memory */
	i32 lb[PRE + LA], hb[PRE + LA];	/* the ends of both bands */
	i32 wsp[160];			/* weighted speech */
	i32 lsf_old[LPO], lsf_un[LPO], lsfh_un[6];
	i32 ebuf[EXH];
	i32 U[4], ms[LPO], mw[LPO], me[LPO];
	i32 gpq, ol, high;
};
#ifndef VQ_MAX
#define VQ_MAX 4	/* paths kept per start */
#endif
#define VQ_ST 3		/* starts searched together */
typedef struct { i32 res[VQ_ST * VQ_MAX][20], nres[VQ_ST * VQ_MAX][20]; } vq_t;
/* a lag kept by the adaptive codebook search, with its vector (Q10) and the filtered one, int 2^ey */
typedef struct { i32 v[SUB], y[SUB]; i32 score, l3; int ey; } slot_t;
#define SLOTS 4		/* most lags kept, and one being tried */
typedef struct {
	i32 lb[PRE + 480 + LA], hb[PRE + 480 + LA];
	union {
		struct { i16 od[31 + 480 + 1], ev[31 + 480 + 1]; } q;
		struct { vq_t v; } l;
		struct { i32 w[160 + 480]; i16 n[320]; } p;
		struct { i16 ph[SUB][SUB]; i16 h2[SUB], h2r[SUB + 4]; i16 p23[8][16]; i32 dx[SUB]; int key, kp, eh2; slot_t s[SLOTS]; } s;
	} u;
	i32 A[12][LPO + 1], Aq[12][LPO + 1];
	i32 exc[EXH + 480];
} work_t;
static work_t *WP;	/* the caller's work memory, set by each call */
#define W (*WP)
typedef char chk_state[sizeof(wbe16_enc) <= WBE16_ENC_STATE ? 1 : -1], chk_work[sizeof(work_t) <= WBE16_ENC_SCRATCH ? 1 : -1];
#ifndef NL_HI
#define NL_HI 1	/* lags tried with pulses and gains */
#endif
#ifndef NL_LO
#define NL_LO 1
#endif
#ifndef NP_HI
#define NP_HI 8	/* pulse candidates per lag */
#endif
#ifndef NP_LO
#define NP_LO 4
#endif
#ifndef PAIRS_HI
#define PAIRS_HI 32	/* pulse pairs looked at, at most */
#endif
#ifndef PAIRS_LO
#define PAIRS_LO 16
#endif
#ifndef FR_HI
#define FR_HI 2	/* thirds round the best whole lag: 4, 2 (the better side) or 0 (a parabola) */
#endif
#ifndef FR_LO
#define FR_LO 0
#endif
#ifndef OL_HI
#define OL_HI 0	/* open-loop pitch at full rate */
#endif
#ifndef VQ_M_HI
#define VQ_M_HI 4	/* paths kept by the LSF quantiser */
#endif
#ifndef VQ_M_LO
#define VQ_M_LO 2
#endif
#ifndef VQ_S_HI
#define VQ_S_HI 1	/* interpolators tried */
#endif
#ifndef VQ_S_LO
#define VQ_S_LO 1
#endif
#ifndef FOCUS_HI
#define FOCUS_HI 128	/* share (of 256) of the way from the mean to the best pair a pulse pair must reach */
#endif
#ifndef FOCUS_LO
#define FOCUS_LO 150
#endif
#ifndef NP_MAX
#define NP_MAX 8
#endif
#ifndef WBE16_DEFAULT_HIGH
#define WBE16_DEFAULT_HIGH 1
#endif
#define AL4 __attribute__((aligned(4)))

COLD void wbe16_enc_init(wbe16_enc *e)
{
	memset(e, 0, sizeof *e);
	copy32(e->lsf_old, LSF_MEAN, LPO);
	copy32(e->lsf_un, LSF_MEAN, LPO);
	for (int i = 0; i < 6; i++) e->lsfh_un[i] = PI15 * (i + 1) / 7;
	for (int i = 0; i < 4; i++) e->U[i] = -L2(1.66096405);
	e->ol = 50;
	e->high = WBE16_DEFAULT_HIGH;
}
void wbe16_enc_complexity(wbe16_enc *e, int high) { e->high = high != 0; }

/* ---------- LPC analysis ---------- */
/* Autocorrelation of the windowed x[0..239], lag windowed and conditioned, r[0] near 2^29. floor: added power (Q0) */
static HOT void autoc(const i32 *x, i32 *r, int m, i32 white, i32 floor)
{
	i32 b[WIN], t[4];
	i16 y[WIN + 16] AL4;
	int s;

	for (int i = 0; i < WIN; i++) b[i] = ck_mulhi(x[i] * 2, ACW[i]);
	s = norm16(b, y, WIN, 29, -2);
	memset(y + WIN, 0, 16 * sizeof *y);
	for (int k = 0; k <= m; k += 4) {
		ck_corr4(y, y + k, WIN, t);
		for (int j = 0; j < 4 && k + j <= m; j++) r[k + j] = t[j];
	}
	/* power 1 is 2^20 in Q10 squared, 2^(20 - 2s) here */
	r[0] += mulshr(r[0], white, 31) + (s <= 10 ? floor << (20 - 2 * s) : floor >> (2 * s - 20)) + 1;
	s = ck_clz32((u32)r[0]) - 2;
	r[0] <<= s;
	for (int i = 1; i <= m; i++) r[i] = mulshr(r[i] * (1 << s), LAGW[i], 31);
}
static COLD void levinson(const i32 *r, i32 *a, int m)
{
	i32 e = r[0], t[LPO + 1];

	a[0] = 1 << AQ;
	for (int i = 1; i <= m; i++) {
		i64 s = (i64)r[i] * (1 << AQ);
		i32 k, n;

		for (int j = 1; j < i; j++) s += (i64)a[j] * r[i - j];
		n = sat64(s >> AQ, 0x3FFFFFFF);
		k = iabs(n) >= e ? 0x7FF00000 : divq31((u32)iabs(n), (u32)e);
		if (n > 0) k = -k;
		copy32(t, a, i);
		for (int j = 1; j < i; j++) a[j] = t[j] + mulshr(t[i - j], k, 31);
		a[i] = k >> (31 - AQ);
		e -= mulshr(mulshr(k, k, 31), e, 31);
		if (e < 1 << 16) e = 1 << 16;
	}
}
/* Chebyshev series at x = cos w (Q30), sum f[i] cos(i w) with f[0] halved; |f| under 2^26 */
static inline i32 cheb(const i32 *f, int n, i32 x)
{
	i32 b1 = 0, b2 = 0;

	for (int i = n; i > 0; i--) {
		i32 t = ck_sub32(ck_add32(ck_shl32(ck_mulhi(x, b1), 3), f[i]), b2);

		b2 = b1;
		b1 = t;
	}
	return ck_add32(ck_sub32(ck_shl32(ck_mulhi(x, b1), 2), b2), f[0] >> 1);
}
/* LPC to LSF (Q15 rad); 0 if not all roots were found */
static NI int a2lsf_grid(const i32 *a, i32 *lsf, int m, int GRID)
{
	int h = m / 2, n = 0, w = 0, g = 1;
	i32 f[2][6], u0 = 0, y0;

	{
		i32 p[6], q[6];

		p[0] = q[0] = 1 << AQ;
		for (int i = 1; i <= h; i++) {
			p[i] = a[i] + a[m + 1 - i] - p[i - 1];
			q[i] = a[i] - a[m + 1 - i] + q[i - 1];
		}
		for (int s = 0; s < 2; s++) {
			const i32 *z = s ? q : p;
			int k = ck_clz32((u32)maxabs(z, h + 1)) - 6;

			for (int i = 0; i <= h; i++) f[s][i] = k >= 0 ? z[h - i] * (1 << k) : z[h - i] >> -k;
		}
	}
	y0 = cheb(f[0], h, 1 << 30);
	while (g <= GRID && n < m) {
		i32 u1 = g * (65536 / GRID), y1 = cheb(f[w], h, COS[g * (256 / GRID)]);

		if ((y0 ^ y1) < 0 || !y0 || !y1) {
			i32 lo = u0, hi = u1, yl = y0, yh = y1;

			for (int k = GRID > 64 ? 4 : 5; k > 0; k--) {
				i32 mid = (lo + hi) >> 1, ym = cheb(f[w], h, cosu(mid));

				if ((ym ^ yl) < 0) { hi = mid; yh = ym; } else { lo = mid; yl = ym; }
			}
			yl = iabs(yl >> 1);
			yh = iabs(yh >> 1);
			if (yl + yh) lo += (i32)((hi - lo) * (yl >> 12) / ((yl >> 12) + (yh >> 12) + 1));
			lsf[n++] = mulshr(lo, PI15, 16);
			w ^= 1;
			u0 = lo;
			y0 = cheb(f[w], h, cosu(lo));
			if (u1 <= lo) g++;
			continue;
		}
		u0 = u1;
		y0 = y1;
		g++;
	}
	return n == m;
}
static int a2lsf(const i32 *a, i32 *lsf, int m) { return a2lsf_grid(a, lsf, m, 64) || a2lsf_grid(a, lsf, m, 256); }
/* perceptual weights: the closer two LSFs, the more they count. Scaled so that the largest is in [2^10, 2^11) */
static int lsf_w(const i32 *l, i32 *w, int m)
{
	i32 d = 0, inv[LPO + 1];
	int s;

	for (int i = 0; i <= m; i++) {
		i32 g = i == 0 ? l[0] : i == m ? PI15 - l[m - 1] : l[i] - l[i - 1];

		inv[i] = (1 << 30) / (g > FRAC(.02, 15) ? g : FRAC(.02, 15));	/* Q15 */
	}
	for (int i = 0; i < m; i++) {
		w[i] = inv[i] + inv[i + 1];
		d |= w[i];
	}
	s = 21 - ck_clz32((u32)d);
	for (int i = 0; i < m; i++) w[i] >>= s;
	return 15 - s;			/* its Q */
}

/* ---------- vector quantiser ---------- */
typedef struct { const i16 *v; int bits, q; } cb_t;
#define X(k, bits) { CB_A##k, bits, Q_A##k },
static const cb_t VA[N_A] = { FMT_A(X) };
#undef X
#define X(k, bits) { CB_R##k, bits, Q_R##k },
static const cb_t VR[N_R] = { FMT_R(X) };
#undef X
static const cb_t VH[1] = { { CB_H, B_HL, Q_H } };
#define VQ_NS 6		/* most stages */

typedef struct {
	int M, n, ng, sw, sl, sr;	/* paths kept, paths now, targets, shifts */
	int cnt[VQ_ST];
	i32 lim[VQ_ST], E[VQ_ST * VQ_MAX], D[VQ_ST][VQ_MAX];
	uint8_t P[VQ_ST][VQ_MAX], C[VQ_ST][VQ_MAX];
	i16 w16[20] AL4, wr[VQ_ST * VQ_MAX][20] AL4;	/* the paths of a target follow each other, then the next target's */
} vqs_t;
/* path p, code c, error e joins target g's list; returns the error to beat from now on */
static NI i32 vq_put(vqs_t *s, int g, int p, int c, i32 e)
{
	int k = s->cnt[g];
	i32 *D = s->D[g];

	if (k < s->M) s->cnt[g] = k + 1;
	else k--;
	while (k > 0 && D[k - 1] > e) {
		D[k] = D[k - 1];
		s->P[g][k] = s->P[g][k - 1];
		s->C[g][k] = s->C[g][k - 1];
		k--;
	}
	D[k] = e;
	s->P[g][k] = (uint8_t)p;
	s->C[g][k] = (uint8_t)c;
	return s->lim[g] = s->cnt[g] < s->M ? 0x3FFFFFFF : D[s->M - 1];
}
static inline __attribute__((always_inline)) void vq_scan(vqs_t *s, const i16 *v, int N, const int d)
{
	for (int c = 0; c < N; c++, v += d) {
		i32 ew = (d == 20 ? vk_ew20(v, s->w16) : d == 10 ? vk_ew10(v, s->w16) : vk_ew6(v, s->w16)) >> s->sw;
		const i16 *u = s->wr[0];
		const i32 *E = s->E;

		for (int g = 0; g < s->ng; g++) {
			i32 lim = s->lim[g] - ew;
			const i32 *Ee = E + s->n;
			int sl = s->sl, sr = s->sr;

			do {
				i32 t = d == 20 ? vk_dot20(u, v) : d == 10 ? vk_dot10(u, v) : vk_dot6(u, v);
				i32 e = *E++ - (sgnshl(t, sl) >> sr);

				u += 20;
				if (__builtin_expect(e < lim, 0)) lim = vq_put(s, g, (int)(s->n - (Ee - E) - 1), c, e + ew) - ew;
			} while (E != Ee);
		}
	}
}
static HOT void vq_scan20(vqs_t *s, const i16 *v, int N) { vq_scan(s, v, N, 20); }
static HOT void vq_scan10(vqs_t *s, const i16 *v, int N) { vq_scan(s, v, N, 10); }
static HOT void vq_scan6(vqs_t *s, const i16 *v, int N) { vq_scan(s, v, N, 6); }

/* Weighted multistage search, M best paths for each of ng targets at once: one pass over a codebook serves them all,
 * so it is read from flash once. Target g in W.u.l.v.res[g * VQ_MAX], Q16. e(v) = E + sum w v^2 - 2 sum (w r) v.
 * idx[g][stage]; returns the best target; a bias (0) is not needed as all targets have the same w */
static NI int vq(int ng, const i32 *w, int qw, int d, const cb_t *cb, int ns, int M, i32 idx[][VQ_NS])
{
	vq_t *V = &W.u.l.v;
	vqs_t S;
	uint8_t path[VQ_ST * VQ_MAX][VQ_NS];
	int n = 1, qe, best = 0;

	/* common scale of all errors: 2^qe a unit, the largest start under 2^27 */
	{
		i64 m = 1, e0[VQ_ST];
		int qm = 31;

		for (int g = 0; g < ng; g++) {
			i64 s = 0;

			for (int i = 0; i < d; i++) s += (i64)((w[i] * (V->res[g * VQ_MAX][i] >> 1)) >> 8) * (V->res[g * VQ_MAX][i] >> 1);
			e0[g] = s;		/* Q(qw + 22) */
			if (s > m) m = s;
		}
		for (int s = 0; s < ns; s++) if (cb[s].q < qm) qm = cb[s].q;
		qe = qw + 22 + 26 - (lg2l((u64)m) >> 16);
		if (qe > qw + 2 * qm - 15) qe = qw + 2 * qm - 15;
		for (int g = 0; g < ng; g++) {
			int s = qw + 22 - qe;

			S.E[g] = s >= 0 ? (i32)(e0[g] >> s) : (i32)e0[g] * (1 << -s);
		}
	}
	for (int i = 0; i < d; i++) S.w16[i] = (i16)w[i];
	S.ng = ng;
	S.M = M;
	memset(path, 0, sizeof path);
	for (int s = 0; s < ns; s++) {
		const i16 *v = cb[s].v;
		int N = 1 << cb[s].bits, sd;
		i32 mx = 0;

		/* w r as int16 with a sum of magnitudes under 2^16 */
		for (int g = 0; g < ng; g++) for (int p = 0; p < n; p++) {
			i32 a = 0;

			for (int i = 0; i < d; i++) a += iabs(w[i] * (V->res[g * VQ_MAX + p][i] >> 1)) >> 6;
			if (a > mx) mx = a;
		}
		sd = 6 + 16 - ck_clz32((u32)mx | 1);
		if (sd < 1) sd = 1;
		for (int g = 0; g < ng; g++) for (int p = 0; p < n; p++)
			for (int i = 0; i < d; i++)
				S.wr[g * n + p][i] = (i16)((w[i] * (V->res[g * VQ_MAX + p][i] >> 1)) >> sd);
		sd = qw + 15 - sd + cb[s].q - 1 - qe;	/* shift that takes 2 dot to the scale of E */
		S.sw = qw + 2 * cb[s].q - 15 - qe;
		S.sl = sd < 0 ? -sd : 0;
		S.sr = sd < 0 ? 0 : sd;
		S.n = n;
		for (int g = 0; g < ng; g++) {
			S.cnt[g] = 0;
			S.lim[g] = 0x3FFFFFFF;
		}
		if (d == 20) vq_scan20(&S, v, N);
		else if (d == 10) vq_scan10(&S, v, N);
		else vq_scan6(&S, v, N);
		for (int g = 0; g < ng; g++) {
			uint8_t np[VQ_MAX][VQ_NS];

			for (int k = 0; k < M; k++) {
				const i16 *u = cb[s].v + S.C[g][k] * d;
				const i32 *r = V->res[g * VQ_MAX + S.P[g][k]];
				int sh = cb[s].q - 16;

				for (int i = 0; i < d; i++)
					V->nres[g * VQ_MAX + k][i] = r[i] - (sh >= 0 ? u[i] >> sh : u[i] * (1 << -sh));
				memcpy(np[k], path[g * VQ_MAX + S.P[g][k]], VQ_NS);
				np[k][s] = S.C[g][k];
				S.E[g * M + k] = S.D[g][k];
			}
			memcpy(path[g * VQ_MAX], np, (u32)M * VQ_NS);
			for (int k = 0; k < M; k++) copy32(V->res[g * VQ_MAX + k], V->nres[g * VQ_MAX + k], d);
		}
		n = M;
	}
	for (int g = 0; g < ng; g++) {
		if (S.E[g * M] < S.E[best * M]) best = g;
		for (int s = 0; s < ns; s++) idx[g][s] = path[g * VQ_MAX][s];
	}
	return best;
}

/* joint quantiser of the three LSF sets */
static COLD void lsf_quant(wbe16_enc *e, i32 lsf[3][LPO], par_t *p, i32 lq[3][LPO])
{
	i32 w[20], idx[VQ_ST][VQ_NS], l[3][LPO], d1[1 << B_IN], ks[VQ_ST];
	int qw, q2, ng = e->high ? VQ_S_HI : VQ_S_LO, M = e->high ? VQ_M_HI : VQ_M_LO;

	for (int i = 0; i < LPO; i++)
		W.u.l.v.res[0][i] = (lsf[2][i] - LSF_MEAN[i] - mulshr(e->lsf_old[i] - LSF_MEAN[i], LSF_PRED[i], 15)) * 2;
	qw = lsf_w(lsf[2], w, LPO);
	vq(1, w, qw, LPO, VA, N_A, M, idx);
	for (int s = 0; s < N_A; s++) p->lsfa[s] = idx[0][s];
	memset(p->lsfr, 0, sizeof p->lsfr);
	p->interp = 0;
	lsf_dec(p, e->lsf_old, l);
	qw = lsf_w(lsf[0], w, LPO);
	q2 = lsf_w(lsf[1], w + LPO, LPO);
	/* one scale for both halves */
	for (int i = 0; i < LPO; i++) {
		if (q2 > qw) w[LPO + i] >>= q2 - qw;
		else w[i] >>= qw - q2;
	}
	if (q2 < qw) qw = q2;
	for (int k = 0; k < 1 << B_IN; k++) {
		i64 s = 0;

		for (int f = 0; f < 2; f++) for (int i = 0; i < LPO; i++) {
			i32 u = lsf[f][i] - l[2][i] - mulshr(e->lsf_old[i] - l[2][i], INTERP[2 * k + f], 14);

			s += (i64)(w[f * LPO + i] * (u >> 1)) * u;
		}
		d1[k] = (i32)(s >> 20 > 0x7FFFFFFF ? 0x7FFFFFFF : s >> 20);
	}
	for (int g = 0; g < ng; g++) {
		int k = 0;

		for (int j = 1; j < 1 << B_IN; j++) if (d1[j] < d1[k]) k = j;
		d1[k] = 0x7FFFFFFF;
		ks[g] = k;
		for (int f = 0; f < 2; f++) for (int i = 0; i < LPO; i++)
			W.u.l.v.res[g * VQ_MAX][f * LPO + i] =
				(lsf[f][i] - l[2][i] - mulshr(e->lsf_old[i] - l[2][i], INTERP[2 * k + f], 14)) * 2;
	}
	{
		int g = vq(ng, w, qw, 20, VR, N_R, M, idx);

		p->interp = ks[g];
		for (int s = 0; s < N_R; s++) p->lsfr[s] = idx[g][s];
	}
	lsf_dec(p, e->lsf_old, lq);
}

/* ---------- open-loop pitch ---------- */
/* log2 of the normalised correlation, very small where it is not positive */
#define NC_NONE (-(60 << 16))
static i32 nclog(i32 c, i32 en) { return c > 0 ? lg2((u32)c) - (lg2((u32)en + 1) >> 1) : NC_NONE; }
static HOT int ol_pitch(const i32 *w, int last, int high)
{
	i16 *x = W.u.p.n + 144;		/* 144 past samples, 160 new ones */
	i32 nc[144], best = NC_NONE - 1, b0 = NC_NONE, c4[4], en;
	int L = last;

	/* everything stays under 2^29 */
	norm16(w - 144, x - 144, 304, 29, -4);
	for (int k = 0; k < 144; k++) nc[k] = NC_NONE;
	if (high) {
		en = ck_dot16(x - 20, x - 20, 160);
		for (int k = 20; k < 144; k += 4) {
			ck_corr4(x, x - k - 3, 160, c4);
			for (int j = 0; j < 4; j++) {
				nc[k + j] = nclog(c4[3 - j], en);
				en += x[-k - j - 1] * x[-k - j - 1] - x[159 - k - j] * x[159 - k - j];
			}
		}
	} else {
		i16 z[152] AL4, *y = z + 72;	/* half rate */

		for (int i = -72; i < 80; i++)
			y[i] = (i16)((x[2 * i] * 2 + (i > -72 ? x[2 * i - 1] : 0) + x[2 * i + 1] + 2) >> 2);
		en = ck_dot16(y - 10, y - 10, 80);
		for (int k = 10; k < 72; k += 4) {
			ck_corr4(y, k + 3 < 72 ? y - k - 3 : y - 72, 80, c4);
			for (int j = 0; j < 4 && k + j < 72; j++) {
				nc[2 * (k + j)] = nclog(c4[(k + 3 < 72 ? 3 : 72 - k) - j], en);
				en += y[-k - j - 1 < -72 ? -72 : -k - j - 1] * y[-k - j - 1 < -72 ? -72 : -k - j - 1] -
					y[79 - k - j] * y[79 - k - j];
			}
		}
	}
	for (int k = 20; k <= 143; k++) {
		i32 v = nc[k];

		if (iabs(k - last) <= 6) v += L2(.163498732);	/* 1.12 */
		if (v > best) {
			best = v;
			L = k;
			b0 = nc[k];
		}
	}
	{	/* a submultiple nearly as good wins */
		int st = high ? 1 : 2;

		for (int d = 2; d <= 4; d++) {
			int c = (L / st + d / 2) / d * st;

			for (int k = c - st; k <= c + st; k += st) {
				if (k < 20 || nc[k] <= b0 - L2(.184424571)) continue;	/* .88 */
				L = k;
				b0 = nc[k];
			}
		}
	}
	if (!high) {			/* full rate round the result */
		int c = L;

		b0 = NC_NONE - 1;
		for (int k = c - 1; k <= c + 1; k++) {
			i32 v;

			if (k < 20 || k > 143) continue;
			v = nclog(ck_dot16(x, x - k, 160), ck_dot16(x - k, x - k, 160));
			if (v > b0) {
				b0 = v;
				L = k;
			}
		}
	}
	return L;
}

/* ---------- closed-loop search of one subframe ---------- */
/* convolution of v with h, first 40 samples; sum |h| < 2^16 */
static HOT void conv(const i16 *v, const i16 *hr, i32 *y)
{
	/* hr: h reversed, hr[39 - k] = h[k], then zeros up to hr[43]. y[n] = sum v[k] hr[39 - n + k] */
	for (int n = 0; n < SUB; n += 4) {
		i32 t[4];

		ck_corr4(v, hr + 36 - n, n + 4, t);
		y[n] = t[3];
		y[n + 1] = t[2];
		y[n + 2] = t[1];
		y[n + 3] = t[0];
	}
}
/* backward filtering: d[n] = sum k>=n x[k] h[k - n] */
static HOT void corrh(const i16 *x, const i16 *hr, i32 *d)
{
	/* = sum j x[n + j] h[j]; with x padded by zeros above 39 (the caller's array has 4) */
	i16 h[SUB + 4] AL4;

	for (int i = 0; i < SUB; i++) h[i] = hr[39 - i];
	for (int n = 0; n < SUB; n += 4) ck_corr4(h, x + n, SUB - n, d + n);
}
/* log2 of |c|^2 / en, signed by c: larger is better */
static i32 score(i64 c, i64 en)
{
	i32 s = 2 * lg2l((u64)(c < 0 ? -c : c)) - lg2l((u64)en);

	return c > 0 ? s : -(200 << 16) - s;
}
static HOT void mac_y(const i32 *y, const i16 *x, i64 *c, i64 *en)
{
	i64 s = 0;

	for (int n = 0; n < SUB; n += 4) {
		s += (i64)y[n] * x[n];
		s += (i64)y[n + 1] * x[n + 1];
		s += (i64)y[n + 2] * x[n + 2];
		s += (i64)y[n + 3] * x[n + 3];
	}
	*c = s;
	*en = nrg4(y, SUB) + 1;
}

typedef struct {
	i32 err, erre;		/* best error so far: err 2^erre */
	int gi, code;
	i32 l3, lg0;
	i32 bv[SUB];		/* adaptive codebook vector, Q10 */
	i16 y[LPO], z[LPO];	/* ends of the filtered vectors */
	int ey, ez;
} best_t;
typedef struct {
	i16 x[SUB + 4] AL4;	/* weighted target */
	i16 h[SUB] AL4, hr[SUB + 4] AL4;
	i32 xt[SUB];		/* Q10 */
	int ex, eh;		/* exponents: value = int 2^e */
	i32 bt;
	const i32 *U;
	int np, focus, pairs;
} ctx_t;

/* mantissa and exponent */
typedef struct { i32 m; int e; } fl;
static fl fnorm(i32 v, int e)
{
	fl r;
	int s = ck_norm32(v);

	r.m = sgnshl(v, s);
	r.e = e - s;
	return r;
}
static fl fmul(fl a, fl b) { return fnorm(ck_mulhi(a.m, b.m), a.e + b.e + 32); }

/* phi: correlations of h2 with itself, >> kp, the whole symmetric matrix */
static HOT void phi_mat(const i16 *h2, int kp)
{
	i32 rnd = kp ? 1 << (kp - 1) : 0;

	for (int k = 0; k < SUB; k++) {
		const i16 *a = h2, *b = h2 + k;
		i16 *o = &W.u.s.ph[SUB - 1 - k][SUB - 1], *q = &W.u.s.ph[SUB - 1][SUB - 1 - k];	/* down two diagonals */
		i32 cc = rnd;
		int n = SUB - k;

		for (; n >= 4; n -= 4, a += 4, b += 4, o -= 4 * (SUB + 1), q -= 4 * (SUB + 1))
			cc = vk_diag4(a, b, o - 3 * (SUB + 1), q - 3 * (SUB + 1), cc, kp);
		for (; n > 0; n--, o -= SUB + 1, q -= SUB + 1) {
			cc += *a++ * *b++;
			*o = *q = (i16)(cc >> kp);
		}
	}
}
/* 2 (phi - dn dn) with the pulse signs in, between position i and the eight places j, j + 5, .. */
static HOT void pair_row(int i, int j, const i16 *dn, const i16 *sg, i16 *o)
{
	const i16 *row = &W.u.s.ph[i][j];
	i32 di = dn[i], si = sg[i];

	dn += j;
	sg += j;
#define PR(k) { i32 m = si ^ sg[5 * k], u = row[5 * k], v = di * dn[5 * k] >> 15; o[k] = (i16)((((u ^ m) - m) - v) * 2); }
	PR(0) PR(1) PR(2) PR(3) PR(4) PR(5) PR(6) PR(7)
}
static inline void add16(i16 *y, const i16 *x)
{
#define AD(k) { i32 a = y[k] + x[k], b = y[k + 1] + x[k + 1]; y[k] = (i16)a; y[k + 1] = (i16)b; }
	AD(0) AD(2) AD(4) AD(6) AD(8) AD(10) AD(12) AD(14)
}
/* Best np sets of four pulses for |d| (sum of four under 2^15), signs sg (0 / -1). For triples of the first three tracks
 * with a large enough sum of |d| the sixteen places of the fourth are tried; `left` triples at most. out: codes */
static HOT int pulses(const i16 *d, const i16 *dg, const i16 *dn, const i16 *sg, int np, int focus, int left, int *out)
{
	i32 pq[NP_MAX], pe[NP_MAX];		/* c^2 >> 15 and energy of the kept ones */
	i16 d3[16] AL4, g3[16] AL4, r0[16] AL4, r1[16] AL4, p01[8] AL4, p02[8] AL4, p12[8] AL4, (*p23)[16] = W.u.s.p23;
	i16 sv[3][8];
	int8_t si[3][8];
	int n = 0;
	i32 thr, mean = 0, mx[3];
	u32 done = 0;

	for (int k = 0; k < 8; k++) {
		d3[k] = d[5 * k + 3];
		d3[k + 8] = d[5 * k + 4];
		g3[k] = dg[5 * k + 3];
		g3[k + 8] = dg[5 * k + 4];
	}
	/* the first three tracks by falling |d|: the loops below can stop at the first sum under the threshold, and the
	 * likeliest triples come first if `left` runs out */
	for (int t = 0; t < 3; t++) {
		for (int c = 0; c < 8; c++) {
			i32 v = d[5 * c + t];
			int k = c;

			mean += v;
			for (; k > 0 && sv[t][k - 1] < v; k--) {
				sv[t][k] = sv[t][k - 1];
				si[t][k] = si[t][k - 1];
			}
			sv[t][k] = (i16)v;
			si[t][k] = (int8_t)c;
		}
		mx[t] = sv[t][0];
	}
	mean >>= 3;
	thr = mean + (((mx[0] + mx[1] + mx[2] - mean) * focus) >> 8);
	for (int k = 0; k < np; k++) { pq[k] = 0; pe[k] = 1; out[k] = 0; }
	for (int ia = 0; ia < 8 && left; ia++) {
		int a = si[0][ia], A = 5 * a, ra = 0;
		i32 ca = sv[0][ia];

		if (ca + mx[1] + mx[2] < thr) break;
		for (int ib = 0; ib < 8 && left; ib++) {
			int b = si[1][ib], B = 5 * b + 1, rb = 0;
			i32 cb = ca + sv[1][ib], eb = 0;

			if (cb + mx[2] < thr) break;
			for (int ic = 0; ic < 8 && left; ic++) {
				int c = si[2][ic], C = 5 * c + 2, hit = -1, j = np - 1;
				i32 c2 = cb + sv[2][ic], e2, lc = pq[j], le = pe[j];

				if (c2 < thr) break;
				left--;
				if (!ra) {
					ra = 1;
					pair_row(A, 1, dn, sg, p01);
					pair_row(A, 2, dn, sg, p02);
					pair_row(A, 3, dn, sg, r0);
					pair_row(A, 4, dn, sg, r0 + 8);
					add16(r0, g3);
				}
				if (!rb) {
					rb = 1;
					pair_row(B, 2, dn, sg, p12);
					pair_row(B, 3, dn, sg, r1);
					pair_row(B, 4, dn, sg, r1 + 8);
					add16(r1, r0);
					eb = dg[A] + dg[B] + p01[b] + 1;
				}
				if (!(done >> c & 1)) {
					done |= 1u << c;
					pair_row(C, 3, dn, sg, p23[c]);
					pair_row(C, 4, dn, sg, p23[c] + 8);
				}
				e2 = eb + dg[C] + p02[c] + p12[c];
				/* the best fourth pulse of this triple, if it beats the last set kept */
				for (int q = 0; q < 16; q += 4) {
					int k = q + vk_scan4(d3 + q, r1 + q, p23[c] + q, c2, e2, lc, le);

					for (; k < q + 4; k++) {
						i32 cc = c2 + d3[k], e = e2 + r1[k] + p23[c][k];

						cc = ck_mul16(cc, cc) >> 15;
						if (cc * le <= lc * e) continue;
						lc = cc;
						le = e < 1 ? 1 : e;
						hit = k;
					}
				}
				if (hit < 0) continue;
				while (j > 0 && lc * pe[j - 1] > pq[j - 1] * le) {
					pq[j] = pq[j - 1];
					pe[j] = pe[j - 1];
					out[j] = out[j - 1];
					j--;
				}
				pq[j] = lc;
				pe[j] = le;
				out[j] = a << 10 | b << 7 | c << 4 | hit;
				n++;
			}
		}
	}
	return n < np ? (n ? n : 1) : np;
}
/* error of the 64 gain pairs: K[0] a^2 + K[1] m^2 + K[2] a + K[3] m + K[4] a m; |K| < 2^30, tables under 2^30 */
static HOT int gain_search(const i32 *K, i32 *err)
{
	int bi;

	*err = vk_gains(K, GN_E, 1 << B_GN, &bi);
	return bi;
}

/* One lag: adaptive codebook, pulses and gains together; keeps the result in B if it beats what is there */
static HOT void try_lag(const ctx_t *X, const slot_t *S, best_t *B)
{
	i32 d[SUB], dy[SUB], c, en, l3 = S->l3, gm = 0;
	i16 y[SUB + 4] AL4, da[SUB] AL4, dg[SUB] AL4, dn[SUB] AL4, sg[SUB] AL4;
	i16 *h2 = W.u.s.h2;
	int t0 = (l3 + 1) / 3, ey, eh2, kp, code[NP_MAX], np, gs = 0;
	fl fen, fc;

	ey = norm16(S->y, y, SUB, 29, 0) + S->ey;
	memset(y + SUB, 0, 8);
	en = ck_dot16a(y, y, SUB) + 1;
	c = ck_dot16a(y, X->x, SUB);
	/* the codebook's share of the target, gain c / en within 0..1.2: gm 2^(gs - 30) on y */
	if (c > 0) {
		i32 g = lg2((u32)c) - lg2((u32)en), lim = L2(.263034406) + (ey - X->ex) * 65536;

		gm = exp2m(g > lim ? lim : g, &gs);
	}
	/* impulse response with pitch sharpening, energy under 2^25: four of them stay in 16 bits. It and its
	 * correlations depend on the whole lag only, and not even on that from 40 up */
	if (W.u.s.key != (t0 < SUB ? t0 : SUB)) {
		i32 t[SUB];

		W.u.s.key = t0 < SUB ? t0 : SUB;
		for (int n = 0; n < SUB; n++) t[n] = X->h[n];
		for (int n = t0; n < SUB; n++) t[n] += (X->bt * t[n - t0]) >> 14;
		kp = norm16(t, h2, SUB, 25, -8);
		W.u.s.eh2 = X->eh + kp;
		for (int n = 0; n < SUB; n++) W.u.s.h2r[SUB - 1 - n] = h2[n];
		memset(W.u.s.h2r + SUB, 0, 8);
		kp = 21 - ck_clz32((u32)ck_dot16a(h2, h2, SUB) | 1);	/* phi[0] under 2^11 */
		W.u.s.kp = kp < 0 ? 0 : kp;
		phi_mat(h2, W.u.s.kp);
		corrh(X->x, W.u.s.h2r, W.u.s.dx);
	}
	eh2 = W.u.s.eh2;
	kp = W.u.s.kp;
	corrh(y, W.u.s.h2r, dy);
	{	/* room above dy covers any gain: |dy| <= sqrt(en 2^25), gain <= sqrt(2^29 / en) */
		int k = ck_clz32((u32)maxabs(dy, SUB) | 1) - 1, r = clampi(k - 2 - gs, 0, 31);

		for (int n = 0; n < SUB; n++) d[n] = W.u.s.dx[n] - (ck_mulhi(sgnshl(dy[n], k), gm) >> r);
	}
	{
		i32 m;
		int e, s = 19 - ck_clz32((u32)maxabs(d, SUB) | 1);	/* |d| under 2^13: four of them fit int16 */

		if (s < 0) s = 0;
		/* dy: the part of each pulse the adaptive codebook gain can absorb, so that dn^2 >> 15 is on phi's scale.
		 * The factor is under 2^-2, so e < -2 */
		m = exp2m(((15 - kp) * 32768) - (lg2((u32)en) >> 1), &e);
		e = clampi(-2 - e, 0, 31);
		for (int n = 0; n < SUB; n++) {
			i32 u = ck_mulhi(dy[n], m) >> e, v = d[n], q = v >> 31;

			sg[n] = (i16)q;
			da[n] = (i16)(((v ^ q) - q) >> s);
			u = (u ^ q) - q;
			dn[n] = (i16)clampi(u, -8191, 8191);
			dg[n] = (i16)(W.u.s.ph[n][n] - ((dn[n] * dn[n]) >> 15));
		}
	}
	np = pulses(da, dg, dn, sg, X->np, X->focus, X->pairs, code);
	fen = fnorm(en, 2 * ey - 29);
	fc = fnorm(-c, ey + X->ex + 1 - 29);
	for (int k = 0; k < np; k++) {
		int cc = code[k], gi, emax, p[4];
		i32 sp[4], a1 = 0, a2 = 0, a3 = 0, lg0, K[5], err, ec = 4 << 26;
		fl f[5], g;

		/* filtered pulses z = sum +-h2[n - p]: its products with the target, itself and y are at hand */
#define SG(v, m) (((v) ^ (m)) - (m))
		for (int t = 0; t < 4; t++) {
			i32 u = 0;
			int q = TP[t][cc >> TSH[t] & ((1 << TBITS[t]) - 1)], m = sg[q];

			p[t] = q;
			sp[t] = m;
			a1 += SG(W.u.s.dx[q], m);
			a3 += SG(dy[q], m);
			for (int j = 0; j < t; j++) {
				i32 x = W.u.s.ph[q][p[j]], y = m ^ sp[j];

				u += SG(x, y);
			}
			a2 += 2 * u + W.u.s.ph[q][q];
		}
		for (int t = 0; t < 4; t++) cc |= (sp[t] & 1) << (16 - t);
		a2 = (a2 < 1 ? 1 : a2) * (1 << kp);
		if (t0 < SUB) {
			i16 w1[SUB] AL4;

			code_vec(cc, w1, t0, X->bt);
			ec = ck_dot16a(w1, w1, SUB);
		}
		lg0 = gpred(X->U, ec);
		g.m = exp2m(lg0, &g.e);
		g.e -= 30;
		/* tables are Q29 Q26 Q29 Q28 Q28 */
		f[0] = fen;
		f[1] = fmul(fnorm(a2, 2 * eh2 - 26), fmul(g, g));
		f[2] = fc;
		f[3] = fmul(fnorm(-a1, eh2 + X->ex + 1 - 28), g);
		f[4] = fmul(fnorm(a3, ey + eh2 + 1 - 28), g);
		emax = f[0].e;
		for (int j = 1; j < 5; j++) if (f[j].m && f[j].e > emax) emax = f[j].e;
		for (int j = 0; j < 5; j++) K[j] = f[j].m >> (emax - f[j].e > 29 ? 31 : emax - f[j].e + 2);
		emax += 2;
		gi = gain_search(K, &err);
		/* compare err 2^emax with the best so far */
		{
			int s = emax - B->erre;
			i32 q = B->err, r = err;

			if (s > 0) q = s > 31 ? q >> 31 : q >> s;
			else r = s < -31 ? r >> 31 : r >> -s;
			if (B->gi < 0 || r < q) {
				B->err = err;
				B->erre = emax;
				B->gi = gi;
				B->code = cc;
				B->l3 = l3;
				B->lg0 = lg0;
				copy32(B->bv, S->v, SUB);
				memcpy(B->y, y + SUB - LPO, sizeof B->y);
				for (int n = 0; n < LPO; n++) {
					i32 z = 0;

					for (int t = 0; t < 4; t++) {
						int j = n + SUB - LPO - p[t];

						if (j >= 0) z += SG(h2[j], sp[t]);
					}
					B->z[n] = (i16)z;
				}
				B->ey = ey;
				B->ez = eh2;
			}
		}
	}
}
/* target left at the end of the subframe: xt - gp y - gc z, Q10 */
static COLD void left_over(const best_t *B, const i32 *xt, i32 *r)
{
	i32 gc = gc_of(B->lg0, GN_M[B->gi]), my, mz;
	int e1, e2;

	my = exp2m(lg2((u32)GN_P[B->gi]) + (B->ey + SQ - 14) * 65536, &e1);
	mz = exp2m(gc > 0 ? lg2((u32)gc) + (B->ez + SQ - 16) * 65536 : -(31 << 16), &e2);
	e1 = clampi(30 - e1, 0, 63);
	e2 = clampi(30 - e2, 0, 63);
	for (int n = 0; n < LPO; n++) r[n] = sat64(xt[n] - (vk_mul64(B->y[n], my) >> e1) - (vk_mul64(B->z[n], mz) >> e2), SMAX);
}

/* keeps slot *n (just filled, score g) among the best nl; ord: slots, best first; returns the slot to fill next */
static int keep(slot_t *S, int8_t *ord, int *nc, int nl, i32 g, int cur)
{
	int k = *nc, next;

	S[cur].score = g;
	if (k < nl) next = ++*nc;
	else next = ord[--k];
	while (k > 0 && S[ord[k - 1]].score < g) {
		ord[k] = ord[k - 1];
		k--;
	}
	ord[k] = (int8_t)cur;
	return next;
}
/* adaptive codebook scores: the best nl lags of lo..hi (thirds), whole lags by recursive filtering, then thirds round
 * the best one. Fills S[ord[0 .. result - 1]] */
static HOT int acb_search(const ctx_t *X, i32 *exc, int lo, int hi, int first, int nl, int fr, slot_t *S, int8_t *ord)
{
	i16 e16[EXH + 4] AL4, v[SUB] AL4;
	i32 Y[SUB], sc[48];
	int nc = 0, cur = 0, T0 = (lo + 2) / 3, T1 = hi / 3, sh, c0, d, ey, l2 = 0;

	sh = 18 - ck_clz32((u32)maxabs(exc - EXH, EXH) | 1);	/* under 2^14 */
	to16(exc - EXH, e16, EXH, sh);
	ey = sh - SQ + X->eh;
	/* response to the segment e[-T .. -1] (at most 40 samples), zeros after it */
	memset(v, 0, sizeof v);
	for (int n = 0; n < SUB && n < T0; n++) v[n] = e16[EXH - T0 + n];
	conv(v, X->hr, Y);
	for (int T = T0; T <= T1; T++) {
		const i32 *z = Y;
		i64 c, en;
		i32 g;

		if (T > T0) {
			i32 s = e16[EXH - T], a = 0, b;
			const i16 *h = X->h;

			for (i32 *q = Y; q < Y + SUB; q += 2, h += 2) {	/* Y[n] = Y[n - 1] + s h[n] */
				b = q[0];
				q[0] = ck_add32(a, s * h[0]);
				a = q[1];
				q[1] = ck_add32(b, s * h[1]);
			}
		}
		if (T < SUB) {			/* the segment repeats */
			i32 *y = S[cur].y;

			copy32(y, Y, T);
			for (int n = T; n < SUB; n++) y[n] = ck_add32(Y[n], y[n - T]);
			z = y;
		}
		mac_y(z, X->x, &c, &en);
		sc[T - T0] = g = score(c, en);
		if (nc < nl || g > S[ord[nc - 1]].score) {
			if (z == Y) copy32(S[cur].y, Y, SUB);
			S[cur].l3 = 3 * T;
			cur = keep(S, ord, &nc, nl, g, cur);
		}
	}
	if (!nc) {			/* no whole lag in the range: cannot happen with these ranges */
		S[0].l3 = lo;
		ord[0] = 0;
		nc = 1;
		fr = 0;
		sc[0] = 0;
		l2 = 1;
	}
	c0 = S[ord[0]].l3;
	d = c0 / 3 - T0;
	if (!fr && !l2) {
		/* thirds from a parabola through the scores */
		i32 a = d > 0 ? sc[d - 1] : sc[d], b = sc[d], c = d < T1 - T0 ? sc[d + 1] : sc[d];

		if (b > -(190 << 16) && a > -(190 << 16) && c > -(190 << 16) && !(first && c0 >= 254)) {
			i32 q = (b - a) + (b - c), u = (c - a) * 3;		/* offset in thirds: u / (2 q) */

			if (q > 0) l2 = u > q ? 1 : u < -q ? -1 : 0;
			if (c0 + l2 < lo || c0 + l2 > hi) l2 = 0;
		}
	}
	if (fr == 2) {			/* the side of the better neighbour */
		if (d < T1 - T0 && (d == 0 || sc[d + 1] >= sc[d - 1])) lo = lo < c0 ? c0 : lo;
		else hi = hi > c0 ? c0 : hi;
	}
	if (fr) for (int l = c0 - 2; l <= c0 + 2; l++) {
		i64 c, en;
		i32 g;

		if (l < lo || l > hi || l == c0 || (first && l > 254)) continue;
		acb(exc, l);
		to16(exc, v, SUB, sh);
		conv(v, X->hr, S[cur].y);
		mac_y(S[cur].y, X->x, &c, &en);
		g = score(c, en);
		if (nc < nl || g > S[ord[nc - 1]].score) {
			copy32(S[cur].v, exc, SUB);
			S[cur].l3 = l;
			cur = keep(S, ord, &nc, nl, g, cur);
		}
	}
	for (int k = 0; k < nc; k++) {	/* what is still missing: vectors of whole lags, a third or a coded lag not filtered yet */
		slot_t *s = &S[ord[k]];
		int l = s->l3 + (k ? 0 : l2);

		if (first) l = lag8_dec(lag8_enc(l));
		s->ey = ey;
		if (l == s->l3 && !(k == 0 && l2)) {
			if (l % 3 == 0) {
				acb(exc, l);
				copy32(s->v, exc, SUB);
			}
			continue;
		}
		s->l3 = l;
		acb(exc, l);
		copy32(s->v, exc, SUB);
		to16(exc, v, SUB, sh);
		conv(v, X->hr, s->y);
	}
	return nc;
}

/* impulse response of W / Aq and the weighted target (speech less the filters' ringing) */
static HOT void target(wbe16_enc *e, ctx_t *X, const i32 *aq, const i32 *n1, const i32 *d1, const i32 *sp)
{
	i32 t[LPO + SUB], u[LPO + SUB], im[SUB];
	int s;
	i32 m = 0;

	memset(im, 0, sizeof im);
	copy32(im, n1, LPO + 1);
	memset(t, 0, LPO * sizeof *t);
	memset(u, 0, LPO * sizeof *u);
	synth(aq, im, t + LPO, SUB);
	synth(d1, t + LPO, u + LPO, SUB);
	for (int i = 0; i < SUB; i++) m += iabs(u[LPO + i]) >> 6;
	s = 6 + 17 - ck_clz32((u32)m);			/* sum |h| under 2^15.. < 2^16 */
	if (s < 7) s = 7;				/* h[0] = 1 is 2^21 */
	to16(u + LPO, X->h, SUB, s);
	X->eh = s - AQ;
	for (int i = 0; i < SUB; i++) X->hr[SUB - 1 - i] = X->h[i];
	memset(X->hr + SUB, 0, 8);

	/* speech less the ringing of the synthesis filter; before it, the past error */
	memset(im, 0, 11 * sizeof *im);
	copy32(t, e->ms, LPO);
	synth(aq, im, t + LPO, SUB);
	copy32(t, e->me, LPO);
	for (int i = 0; i < SUB; i++) t[LPO + i] = sp[i] - t[LPO + i];
	resid(n1, t + LPO, im, SUB);
	copy32(u, e->mw, LPO);
	synth(d1, im, u + LPO, SUB);
	copy32(X->xt, u + LPO, SUB);
	X->ex = norm16(X->xt, X->x, SUB, 29, -4) - SQ;
	memset(X->x + SUB, 0, 8);
}

static void subframe(wbe16_enc *e, par_t *p, i32 *lag3, int i, int ol, const i32 *n1, const i32 *d1, const i32 *sp)
{
	i32 *exc = W.exc + EXH + i * SUB, o[LPO + SUB];
	const i32 *aq = W.Aq[i];
	int lo, hi, base = 0, nc, sf = i & 3;
	int8_t ord[NL_HI + NL_LO];
	slot_t *S = W.u.s.s;
	ctx_t X;
	best_t B;
	i16 c[SUB] AL4;

	target(e, &X, aq, n1, d1, sp);
	X.bt = sharpen(e->gpq);
	X.U = e->U;
	X.np = e->high ? NP_HI : NP_LO;
	X.pairs = e->high ? PAIRS_HI : PAIRS_LO;
	X.focus = e->high ? FOCUS_HI : FOCUS_LO;
	W.u.s.key = -1;
	if (!sf) {
		lo = clampi((ol - 4) * 3, 58, 429);
		hi = clampi((ol + 4) * 3, 58, 429);
	} else {
		base = lagd_base(lag3[i - 1]);
		lo = base;
		hi = base + 31;
	}
	nc = acb_search(&X, exc, lo, hi, !sf, e->high ? NL_HI : NL_LO, e->high ? FR_HI : FR_LO, S, ord);
	B.gi = -1;
	B.err = 0;
	B.erre = 0;
	for (int k = 0; k < nc; k++) try_lag(&X, &S[ord[k]], &B);

	p->code[i] = B.code;
	p->gain[i] = B.gi;
	lag3[i] = B.l3;
	p->lag[i] = sf ? B.l3 - base : lag8_enc(B.l3);
	/* the decoder's excitation */
	copy32(exc, B.bv, SUB);
	code_vec(B.code, c, (B.l3 + 1) / 3, X.bt);
	excite(exc, c, GN_P[B.gi], gc_of(B.lg0, GN_M[B.gi]));
	upush(e->U, GN_U[B.gi]);
	e->gpq = GN_P[B.gi];
	/* memories: synthesis, its error, the weighted error */
	copy32(o, e->ms, LPO);
	synth(aq, exc, o + LPO, SUB);
	copy32(e->ms, o + SUB, LPO);
	for (int n = 0; n < LPO; n++) e->me[n] = sp[SUB - LPO + n] - o[SUB + n];
	left_over(&B, X.xt + SUB - LPO, e->mw);
}

/* ---------- analysis ---------- */
static HOT void highpass(wbe16_enc *e, const i16 *in, i16 *ev, i16 *od)
{
	i32 s1 = e->hpx[0], s2 = e->hpx[1], y1 = e->hpy[0], y2 = e->hpy[1];

	for (int i = 0; i < 480; i++, in += 2) {	/* second order, 50 Hz at 16 kHz; y Q12 */
		i32 s0 = in[0];

		y2 = vk_biquad((s0 - 2 * s1 + s2) * 4096, FRAC(.98621192, 30), y1, FRAC(1.97223373, 30), y2, FRAC(.97261396, 30));
		*ev++ = (i16)ck_sat16((y2 + 2048) >> 12);
		s2 = in[1];
		y1 = vk_biquad((s2 - 2 * s0 + s1) * 4096, FRAC(.98621192, 30), y2, FRAC(1.97223373, 30), y1, FRAC(.97261396, 30));
		*od++ = (i16)ck_sat16((y1 + 2048) >> 12);
		s1 = s2;
		s2 = s0;
	}
	e->hpx[0] = s1;
	e->hpx[1] = s2;
	e->hpy[0] = y1;
	e->hpy[1] = y2;
}
/* od, ev: odd and even samples, each with 31 past ones first */
static HOT void bandsplit(const i16 *od, const i16 *ev, i32 *l, i32 *h)
{
	for (int n = 0; n < 480; n += 4) {
		i32 a[4], b[4];

		ck_corr4(QMF_E16, od + n, 32, a);	/* Q15; the sum of |taps| is under 1.4 */
		ck_corr4(QMF_O16, ev + n, 32, b);
		for (int k = 0; k < 4; k++) {
			*l++ = ((a[k] >> 1) + (b[k] >> 1)) >> (14 - SQ);
			*h++ = ((a[k] >> 1) - (b[k] >> 1)) >> (14 - SQ);
		}
	}
}
static COLD void hb_quant(wbe16_enc *e, const i32 *h, par_t *p, int f)
{
	i32 r[LPO + 1], a[LPO + 1], l[6], w[6], idx[VQ_ST][VQ_NS], g[4], best = 0x7FFFFFFF;
	i32 bd[4], bi[4];
	int qw, n = 0;

	autoc(h + f * 160 + 160 + LA - WIN, r, 6, FRAC(.001, 31), 20);
	levinson(r, a, 6);
	if (!a2lsf(a, l, 6)) copy32(l, e->lsfh_un, 6);
	lsf_fix(l, 6, FRAC(.06, 15));
	copy32(e->lsfh_un, l, 6);
	qw = lsf_w(l, w, 6);
	for (int i = 0; i < 6; i++) W.u.l.v.res[0][i] = l[i] * 2;
	vq(1, w, qw, 6, VH, 1, 1, idx);
	p->hbl[f] = idx[0][0];
	/* four gains: 10 log10(1 + mean square), Q9 dB; two stages, best 4 kept */
	for (int k = 0; k < 4; k++)
		g[k] = mulshr(lg2l((u64)(nrg4(h + f * 160 + k * SUB, SUB) + 40 * 4096)) - L2(12 + 5.321928095), FRAC(3.01029996 / 128, 30), 30);
	for (int c = 0; c < 1 << B_G0; c++) {
		i32 d = 0;

		for (int k = 0; k < 4; k++) d += (g[k] - CB_G0[4 * c + k] * 2) * (g[k] - CB_G0[4 * c + k] * 2) >> 6;
		if (n < 4 || d < bd[n - 1]) {
			int k = n < 4 ? n++ : 3;

			while (k > 0 && bd[k - 1] > d) { bd[k] = bd[k - 1]; bi[k] = bi[k - 1]; k--; }
			bd[k] = d;
			bi[k] = c;
		}
	}
	for (int m = 0; m < 4; m++) for (int c = 0; c < 1 << B_G1; c++) {
		i32 d = 0;

		for (int k = 0; k < 4; k++) {
			i32 u = g[k] - CB_G0[4 * bi[m] + k] * 2 - CB_G1[4 * c + k];

			d += (u * u) >> 6;
		}
		if (d < best) {
			best = d;
			p->hbg[f][0] = bi[m];
			p->hbg[f][1] = c;
		}
	}
}

/* everything per superframe up to the pitch, in its own frame so that its arrays leave the stack before the search */
static NI void analyse(wbe16_enc *e, const i16 *in, par_t *p, int *ol)
{
	i32 lsf[3][LPO], lq[3][LPO];
	i32 *s = W.lb + PRE, *h = W.hb + PRE;

	memcpy(W.u.q.od, e->qod, sizeof e->qod);
	memcpy(W.u.q.ev, e->qev, sizeof e->qev);
	highpass(e, in, W.u.q.ev + 31, W.u.q.od + 31);
	memcpy(e->qod, W.u.q.od + 480, sizeof e->qod);
	memcpy(e->qev, W.u.q.ev + 480, sizeof e->qev);
	copy32(W.lb, e->lb, PRE + LA);
	copy32(W.hb, e->hb, PRE + LA);
	bandsplit(W.u.q.od, W.u.q.ev, s + LA, h + LA);
	copy32(e->lb, s + 480 - PRE, PRE + LA);
	copy32(e->hb, h + 480 - PRE, PRE + LA);
	for (int f = 0; f < 3; f++) {
		i32 r[LPO + 1], a[LPO + 1];

		autoc(s + f * 160 + 160 + LA - WIN, r, LPO, FRAC(.0001, 31), 1);
		levinson(r, a, LPO);
		if (!a2lsf(a, lsf[f], LPO)) copy32(lsf[f], f ? lsf[f - 1] : e->lsf_un, LPO);
	}
	lsf_quant(e, lsf, p, lq);
	for (int f = 0; f < 3; f++) hb_quant(e, h, p, f);
	for (int i = 0; i < 12; i++) {
		int f = i >> 2;
		i32 l[LPO];

		lsf_mix(f ? lsf[f - 1] : e->lsf_un, lsf[f], l, LPO, i & 3);
		lsf2a(l, W.A[i], LPO);
		lsf_mix(f ? lq[f - 1] : e->lsf_old, lq[f], l, LPO, i & 3);
		lsf2a(l, W.Aq[i], LPO);
	}
	copy32(e->lsf_un, lsf[2], LPO);
	copy32(e->lsf_old, lq[2], LPO);
	/* weighted speech for the open-loop pitch */
	{
		i32 *w = W.u.p.w + 160;

		copy32(W.u.p.w, e->wsp, 160);
		for (int i = 0; i < 12; i++) {
			i32 r[SUB], n1[LPO + 1], d1[LPO + 1];

			bwx(W.A[i], BWN, n1);
			bwx(W.A[i], BWD, d1);
			resid(n1, s + i * SUB, r, SUB);
			synth(d1, r, w + i * SUB, SUB);
		}
		for (int f = 0; f < 3; f++) ol[f] = e->ol = ol_pitch(w + f * 160, e->ol, e->high && OL_HI);
		copy32(e->wsp, W.u.p.w + 480, 160);
	}
}
void wbe16_encode(wbe16_enc *e, const int16_t in[WBE16_SAMPLES], uint8_t out[WBE16_BYTES], void *scratch)
{
	par_t p;
	i32 lag3[12];
	int ol[3];

	WP = scratch;
	memset(&p, 0, sizeof p);
	analyse(e, in, &p, ol);
	copy32(W.exc, e->ebuf, EXH);
	for (int i = 0; i < 12; i++) {
		i32 n1[LPO + 1], d1[LPO + 1];

		bwx(W.A[i], BWN, n1);
		bwx(W.A[i], BWD, d1);
		subframe(e, &p, lag3, i, ol[i >> 2], n1, d1, W.lb + PRE + i * SUB);
	}
	copy32(e->ebuf, W.exc + 480, EXH);
	serial(&p, out, 0, 0, 0);
}
uint32_t wbe16_enc_size(void) { return sizeof(wbe16_enc); }
uint32_t wbe16_enc_scratch(void) { return sizeof(work_t); }
