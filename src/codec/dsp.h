/* SPDX-License-Identifier: GPL-3.0-or-later OR LicenseRef-WBE16-Commercial
 * Copyright (C) 2026 Cristian Termure (YO3TCO) <yo3tco@gmail.com>. See NOTICE and COMMERCIAL.md */
// Fixed-point kernels in plain C99. Each result is exact and defined for every input in the stated range.
#ifndef WBE16_DSP_H
#define WBE16_DSP_H
#include <stdint.h>

#define CK_INLINE static inline __attribute__((always_inline))

// ---- scalar references ----
CK_INLINE int32_t ck_add32(int32_t a, int32_t b) { return (int32_t)((uint32_t)a + (uint32_t)b); }	// wraps
CK_INLINE int32_t ck_sub32(int32_t a, int32_t b) { return (int32_t)((uint32_t)a - (uint32_t)b); }
CK_INLINE int32_t ck_shl32(int32_t a, int s) { return (int32_t)((uint32_t)a << s); }
CK_INLINE int32_t ck_mul16(int32_t a, int32_t b) { return (int32_t)(int16_t)a * (int16_t)b; }
CK_INLINE int32_t ck_mulhi_c(int32_t a, int32_t b) { return (int32_t)(((int64_t)a * b) >> 32); }
CK_INLINE int32_t ck_mulq31_c(int32_t a, int32_t b) { return (int32_t)(uint32_t)(((int64_t)a * b) >> 31); }
CK_INLINE int32_t ck_mulq15_c(int32_t x, int16_t c) { return (int32_t)(uint32_t)(((int64_t)x * c) >> 15); }
CK_INLINE int32_t ck_mulshr_c(int32_t a, int32_t b, int s) { return (int32_t)(uint32_t)(((int64_t)a * b) >> s); }

// high word of a 32 x 32 product (floor).
CK_INLINE int32_t ck_mulhi(int32_t a, int32_t b)
{
	return ck_mulhi_c(a, b);
}

// (x * c) >> 15 for a 16-bit c, floor, low 32 bits: two 32-bit products, exact for every input
CK_INLINE int32_t ck_mulq15(int32_t x, int16_t c)
{
	return ck_mulq15_c(x, c);
}
// The same value from a coefficient kept as c << 16, for |x| < 2^30: shift + muls + mfhi. Best form in a loop
CK_INLINE int32_t ck_mulq15_hi(int32_t x, int32_t c16) { return ck_mulhi(ck_shl32(x, 1), c16); }

// (a * b) >> 31, floor, low 32 bits
CK_INLINE int32_t ck_mulq31(int32_t a, int32_t b)
{
	return ck_mulq31_c(a, b);
}

CK_INLINE int32_t ck_sat16_c(int32_t v) { return v > 32767 ? 32767 : v < -32768 ? -32768 : v; }
CK_INLINE int32_t ck_sat16(int32_t v)	// 3 instructions when nothing saturates
{
	return __builtin_expect(v == (int16_t)v, 1) ? v : (v >> 31) ^ 0x7FFF;
}
CK_INLINE int32_t ck_sat32_add_c(int32_t a, int32_t b)
{
	int64_t s = (int64_t)a + b;
	return s > INT32_MAX ? INT32_MAX : s < INT32_MIN ? INT32_MIN : (int32_t)s;
}
CK_INLINE int32_t ck_sat32_add(int32_t a, int32_t b)
{
	int32_t s = ck_add32(a, b);
	return __builtin_expect(((s ^ a) & (s ^ b)) < 0, 0) ? (a >> 31) ^ 0x7FFFFFFF : s;
}

// left shifts that bring v to full scale (ETSI norm_l; 31 for v = 0 and -1). ff1 counts leading zeros, 32 for 0
CK_INLINE int ck_norm32_c(int32_t v)
{
	int n = 0;
	uint32_t u = (uint32_t)(v < 0 ? ~v : v);
	while (n < 31 && !(u & 0x40000000u)) { u <<= 1; n++; }
	return n;
}
CK_INLINE int ck_clz32(uint32_t v)
{
	return v ? __builtin_clz(v) : 32;
}
CK_INLINE int ck_norm32(int32_t v) { return ck_clz32((uint32_t)(v ^ (v >> 31))) - 1; }

// ---- dot product: sum of a[i] b[i], wrapping at 32 bits ----
CK_INLINE int32_t ck_dot16_c(const int16_t *a, const int16_t *b, int n)
{
	uint32_t s = 0;
	for (int i = 0; i < n; i++) s += (uint32_t)((int32_t)a[i] * b[i]);
	return (int32_t)s;
}
// any alignment; unrolled by 8, no load-use stall inside a block
CK_INLINE int32_t ck_dot16(const int16_t *a, const int16_t *b, int n)
{
	uint32_t s = 0;
	for (; n >= 8; n -= 8, a += 8, b += 8) {
		s += (uint32_t)(a[0] * b[0]) + (uint32_t)(a[1] * b[1]) + (uint32_t)(a[2] * b[2]) + (uint32_t)(a[3] * b[3]);
		s += (uint32_t)(a[4] * b[4]) + (uint32_t)(a[5] * b[5]) + (uint32_t)(a[6] * b[6]) + (uint32_t)(a[7] * b[7]);
	}
	return (int32_t)(s + (uint32_t)ck_dot16_c(a, b, n));
}

// Both 4-byte aligned, n even: two samples a load, so the fewest memory cycles
CK_INLINE int32_t ck_dot16a(const int16_t *a, const int16_t *b, int n)
{
	return ck_dot16(a, b, n);
}

// r[k] = sum over i < n of x[i] y[i + k], k = 0..3 (four correlation lags or FIR outputs), wrapping. n a multiple of
// 4, n > 0; reads y[0 .. n + 2]
CK_INLINE void ck_corr4_c(const int16_t *x, const int16_t *y, int n, int32_t r[4])
{
	for (int k = 0; k < 4; k++) r[k] = ck_dot16_c(x, y + k, n);
}
CK_INLINE void ck_corr4(const int16_t *x, const int16_t *y, int n, int32_t r[4])
{
	ck_corr4_c(x, y, n, r);
}

// ---- energy: sum of x[i]^2 of 32-bit values, 64 bits ----
CK_INLINE int64_t ck_energy32_c(const int32_t *x, int n)
{
	int64_t s = 0;
	for (int i = 0; i < n; i++) s += (int64_t)x[i] * x[i];
	return s;
}

// ---- all-pole synthesis 1/A(z), 16-bit state ----
// y[i] = sat16((x[i] 2^12 - sum k=1..m of a[k-1] y[i-k] + 2^11) >> 12), the sum wrapping at 32 bits. a in Q12, y has its
// m past samples below it, x and y may be the same array. m even, 2..16; n even for ck_syn16
CK_INLINE void ck_syn16_c(const int16_t *a, int m, const int16_t *x, int16_t *y, int n)
{
	for (int i = 0; i < n; i++) {
		uint32_t s = ((uint32_t)(int32_t)x[i] << 12) + 2048u;
		for (int k = 1; k <= m; k++) s -= (uint32_t)((int32_t)a[k - 1] * y[i - k]);
		y[i] = (int16_t)ck_sat16_c((int32_t)s >> 12);
	}
}
CK_INLINE void ck_syn16_10(const int16_t *a, const int16_t *x, int16_t *y, int n) { ck_syn16_c(a, 10, x, y, n); }
CK_INLINE void ck_syn16_16(const int16_t *a, const int16_t *x, int16_t *y, int n) { ck_syn16_c(a, 16, x, y, n); }

// ---- all-pole synthesis, 32-bit state and coefficients ----
// y[i] = (x[i] 2^27 - sum a[k-1] y[i-k] + 2^26) >> 27 in 64 bits, low 32 bits kept: a in Q27 (|a| < 16). Little dearer
// than the 16-bit one on this core, with no round-off noise to speak of
CK_INLINE void ck_syn32_c(const int32_t *a, int m, const int32_t *x, int32_t *y, int n)
{
	for (int i = 0; i < n; i++) {
		int64_t s = ((int64_t)x[i] * (1 << 27)) + (1 << 26);
		for (int k = 1; k <= m; k++) s -= (int64_t)a[k - 1] * y[i - k];
		y[i] = (int32_t)(uint32_t)(s >> 27);
	}
}
CK_INLINE void ck_syn32_10(const int32_t *a, const int32_t *x, int32_t *y, int n) { ck_syn32_c(a, 10, x, y, n); }
CK_INLINE void ck_syn32_16(const int32_t *a, const int32_t *x, int32_t *y, int n) { ck_syn32_c(a, 16, x, y, n); }
CK_INLINE int64_t ck_energy32(const int32_t *x, int n) { return ck_energy32_c(x, n); }
#endif
