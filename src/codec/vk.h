/* SPDX-License-Identifier: GPL-3.0-or-later OR LicenseRef-WBE16-Commercial
 * Copyright (C) 2026 Cristian Termure (YO3TCO) <yo3tco@gmail.com>. See NOTICE and COMMERCIAL.md */
/* 32-bit multiply-accumulate kernels of the codec, in plain C */
#ifndef VK_H
#define VK_H
#include "dsp.h"
#define VK_ALWAYS static inline __attribute__((always_inline))
#define VK_SMAX (1 << 28)
/* the sum >> 21, limited to +-2^28 */
VK_ALWAYS int32_t vk_out(int32_t h, uint32_t l)
{
	if (__builtin_expect((uint32_t)h + (1u << 17) >= 1u << 18, 0)) return h < 0 ? -VK_SMAX : VK_SMAX;
	return (int32_t)(((uint32_t)h << 11) | (l >> 21));
}
VK_ALWAYS int32_t vk_col(const int16_t *b, const int16_t *p, int d)
{
	int32_t s = 0;
	for (int i = 0; i < 8; i++) s += b[i * d] * p[i];
	return s;
}
VK_ALWAYS int32_t vk_col20(const int16_t *b, const int16_t *p) { return vk_col(b, p, 20); }
VK_ALWAYS int32_t vk_col6(const int16_t *b, const int16_t *p) { return vk_col(b, p, 6); }
VK_ALWAYS void vk_cmul(int32_t xr, int32_t xi, int32_t c, int32_t s, int32_t *yr, int32_t *yi)
{
	int32_t a = (int32_t)(((int64_t)xr * c + (int64_t)xi * s) >> 32);
	*yi = (int32_t)(((int64_t)xi * c - (int64_t)xr * s) >> 32);
	*yr = a;
}
VK_ALWAYS void vk_bf4(int32_t *p, const int32_t *w, const int d)
{
	int32_t *p1 = p + d, *p2 = p1 + d, *p3 = p2 + d;
	int32_t tr, ti, br, bi, ur, ui, u = p[0] >> 2, v = p[1] >> 2;
	vk_cmul(p1[0], p1[1], w[2], w[3], &tr, &ti);
	vk_cmul(p2[0], p2[1], w[0], w[1], &br, &bi);
	vk_cmul(p3[0], p3[1], w[4], w[5], &ur, &ui);
	p[0] = u + tr + (br + ur);
	p[1] = v + ti + (bi + ui);
	p2[0] = u + tr - (br + ur);
	p2[1] = v + ti - (bi + ui);
	p1[0] = u - tr + (bi - ui);	/* - i (b) */
	p1[1] = v - ti - (br - ur);
	p3[0] = u - tr - (bi - ui);
	p3[1] = v - ti + (br - ur);
}
VK_ALWAYS const int32_t *vk_row(const int32_t *w, const int16_t *x, const int16_t *e, int32_t *h, uint32_t *l, uint32_t m, int rot, int n)
{
	int64_t s = 0;
	while (x != e) {
		uint32_t u = (uint32_t)*w++;
		for (int k = 0; k < n; k++, u = u << rot | u >> (32 - rot)) s += (int64_t)(int32_t)(u & m) * *x++;
	}
	*h = (int32_t)(s >> 32);
	*l = (uint32_t)s;
	return w;
}
VK_ALWAYS const int32_t *vk_row4(const int32_t *w, const int16_t *x, const int16_t *e, int32_t *h, uint32_t *l) { return vk_row(w, x, e, h, l, 0xF000000Fu, 8, 4); }
#define vk_row4t vk_row4
VK_ALWAYS int64_t vk_mul64(int32_t a, int32_t b) { return (int64_t)a * b; }
VK_ALWAYS int32_t vk_diag4(const int16_t *a, const int16_t *b, int16_t *o, int16_t *q, int32_t cc, int32_t s)
{
	for (int j = 0; j < 4; j++) {
		cc += a[j] * b[j];
		o[(3 - j) * 41] = q[(3 - j) * 41] = (int16_t)(cc >> s);
	}
	return cc;
}
VK_ALWAYS int64_t vk_nrg4(const int32_t *x, int n)
{
	int64_t s = 0;
	for (int i = 0; i < n; i++) s += (int64_t)(x[i] >> 4) * (x[i] >> 4);
	return s;
}
VK_ALWAYS int32_t vk_biquad(int32_t t, int32_t b, int32_t y1, int32_t a1, int32_t y2, int32_t a2)
{
	return (int32_t)(((int64_t)t * b + (int64_t)y1 * a1 - (int64_t)y2 * a2 + (1 << 29)) >> 30);
}
VK_ALWAYS int32_t vk_gains(const int32_t *K, const int32_t *t, int n, int *bi)
{
	int32_t best = 0x7FFFFFFF;
	*bi = 0;
	for (int k = 0; k < n; k++, t += 5) {
		int64_t s = (int64_t)K[0] * t[0] + (int64_t)K[1] * t[1] + (int64_t)K[2] * t[2] + (int64_t)K[3] * t[3] + (int64_t)K[4] * t[4];
		int32_t e = (int32_t)(s >> 32);
		if (e < best) {
			best = e;
			*bi = k;
		}
	}
	return best;
}
VK_ALWAYS int32_t vk_ew(const int16_t *a, const int16_t *w, int n)
{
	int32_t s = 0;
	for (int i = 0; i < n; i++) s += (a[i] * a[i] >> 15) * w[i];
	return s;
}
VK_ALWAYS int32_t vk_ew20(const int16_t *a, const int16_t *w) { return vk_ew(a, w, 20); }
VK_ALWAYS int32_t vk_ew10(const int16_t *a, const int16_t *w) { return vk_ew(a, w, 10); }
VK_ALWAYS int32_t vk_ew6(const int16_t *a, const int16_t *w) { return vk_ew(a, w, 6); }
VK_ALWAYS int vk_scan4(const int16_t *d, const int16_t *eb, const int16_t *ep, int32_t c2, int32_t e2, int32_t lq, int32_t le)
{
	int k = 0;
	for (; k < 4; k++) {
		int32_t c = c2 + d[k];
		if ((c * c >> 15) * le > lq * (e2 + eb[k] + ep[k])) break;
	}
	return k;
}
#define VK_T(k) s OP (int64_t)a[k] * y[-(k)];
#define VK_LPC(name, taps) \
VK_ALWAYS int32_t name(const int32_t *a, const int32_t *y, int32_t x) \
{ \
	int64_t s = (int64_t)x * (1 << 21) + (1 << 20); \
	taps \
	return vk_out((int32_t)(s >> 32), (uint32_t)s); \
}
#define OP -=
VK_LPC(vk_syn10, VK_T(1) VK_T(2) VK_T(3) VK_T(4) VK_T(5) VK_T(6) VK_T(7) VK_T(8) VK_T(9) VK_T(10))
VK_LPC(vk_syn6, VK_T(1) VK_T(2) VK_T(3) VK_T(4) VK_T(5) VK_T(6))
#undef OP
#define OP +=
VK_LPC(vk_res10, VK_T(1) VK_T(2) VK_T(3) VK_T(4) VK_T(5) VK_T(6) VK_T(7) VK_T(8) VK_T(9) VK_T(10))
#undef OP
VK_ALWAYS int32_t vk_fir32h(const int32_t *a, const int32_t *p)
{
	int64_t s = 0;
	for (int k = 0; k < 32; k++) s += (int64_t)a[k] * p[k];
	return (int32_t)(s >> 32);
}
VK_ALWAYS int32_t vk_fir20(const int32_t *a, const int32_t *p)
{
	int64_t s = 1 << 29;
	for (int k = 0; k < 20; k++) s += (int64_t)a[k] * p[k];
	return (int32_t)(s >> 30);
}
VK_ALWAYS int32_t vk_dot20(const int16_t *a, const int16_t *p) { return ck_dot16_c(a, p, 20); }
VK_ALWAYS int32_t vk_dot10(const int16_t *a, const int16_t *p) { return ck_dot16_c(a, p, 10); }
VK_ALWAYS int32_t vk_dot6(const int16_t *a, const int16_t *p) { return ck_dot16_c(a, p, 6); }
#endif
