/* SPDX-License-Identifier: GPL-3.0-or-later OR LicenseRef-WBE16-Commercial
 * Copyright (C) 2026 Cristian Termure (YO3TCO) <yo3tco@gmail.com>. See NOTICE and COMMERCIAL.md */
/* Output guard, shared by both decoders. Touches nothing while frames are clean. After lost or doubtful frames it keeps
 * the output from peaking above 1.25 times the talker's recent peak level: wrong bits can otherwise make loud bursts. */
#ifndef WBE16_GUARD_H
#define WBE16_GUARD_H
#include <stdint.h>
#define WBE16_GUARD_BLOCK 80	/* 5 ms */
typedef struct {
	int32_t peak;		/* recent peak level, Q8 */
	int32_t gain;		/* Q14 */
	int32_t hold;		/* frames still to be watched after a lost one */
} wbe16_guard;
static void wbe16_guard_init(wbe16_guard *g)
{
	g->peak = 8000 << 8;
	g->gain = 1 << 14;
	g->hold = 0;
}
static void wbe16_guard_run(wbe16_guard *g, int status, int16_t *x, int n)
{
	int watch = status != 0 || g->hold > 0;
	int rise = status == 2 && g->hold == 0 ? 4 : 6;	/* doubtful frames may still be a loud talker; after a loss stay strict */

	if (status == 1) g->hold = 3;
	else if (g->hold > 0) g->hold--;
	for (; n > 0; n -= WBE16_GUARD_BLOCK, x += WBE16_GUARD_BLOCK) {
		int32_t m = 0, t = 1 << 14, lim, u;

		for (int i = 0; i < WBE16_GUARD_BLOCK; i++) {
			int32_t a = x[i] < 0 ? -(int32_t)x[i] : x[i];

			if (a > m) m = a;
		}
		lim = (g->peak + (g->peak >> 2)) >> 8;
		if (watch && m > lim) t = (lim << 14) / m;
		/* fall about 2 dB a second; rise at once on clean frames, slowly on doubtful ones */
		u = g->peak - (g->peak >> 10);
		if (u < 500 << 8) u = 500 << 8;
		if (m << 8 > u) u = !watch ? m << 8 : u + (u >> rise);
		if (u > 32767 << 8) u = 32767 << 8;
		g->peak = u;
		if (t == 1 << 14 && g->gain == 1 << 14) continue;
		/* down within the first samples of the block, back up along the whole block */
		for (int i = 0; i < WBE16_GUARD_BLOCK; i++) {
			if (g->gain > t) g->gain = t;
			else if (g->gain < t) g->gain += (t - g->gain + 79) / 80;
			x[i] = (int16_t)((x[i] * g->gain) >> 14);
		}
	}
}
#endif
