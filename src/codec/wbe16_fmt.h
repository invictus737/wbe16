/* SPDX-License-Identifier: GPL-3.0-or-later OR LicenseRef-WBE16-Commercial
 * Copyright (C) 2026 Cristian Termure (YO3TCO) <yo3tco@gmail.com>. See NOTICE and COMMERCIAL.md */
/* The bit format in one place: field widths, codebook stages, order of the bits. The codebooks themselves, their scales
 * and priors come from gentab.py (tab_fix.h). Change both together; sizes and tables elsewhere follow from here. */
#ifndef WBE16_FMT_H
#define WBE16_FMT_H
/* codebook stages, X(stage, bits): 20 ms LSF set 3 (10 values), sets 1 and 2 (20 values) */
#define FMT_A(X) X(0, 7) X(1, 6) X(2, 6) X(3, 5)
#define FMT_R(X) X(0, 7) X(1, 7) X(2, 6) X(3, 5) X(4, 4)
#define N_A 4
#define N_R 5
#define B_IN 4		/* interpolator */
#define B_LAG 8		/* first lag of a 20 ms frame, see lag8_dec() */
#define B_DL 5		/* the other three */
#define B_GN 6		/* gain pair */
#define B_CODE 17	/* pulses, see TP, TSH, TBITS */
#define B_HL 7		/* high band: LSF, gains in two stages */
#define B_G0 6
#define B_G1 4
/* Bits hi - 1 .. lo of the fields i (set bits of the mask), most important first. X(field, stride in values, mask, hi, lo) */
#define ALL12 0xFFF
#define DLAGS 0xEEE
#define FMT_ORDER(X) \
	X(lsfa[0], 1, 1, 7, 0) X(lag[0], 4, 7, 8, 2) X(lsfr[0], 1, 1, 7, 0) X(lsfa[1], 1, 1, 6, 0) X(lag[0], 1, DLAGS, 5, 4) \
	X(lsfa[2], 1, 1, 6, 0) X(lag[0], 1, DLAGS, 4, 3) X(gain[0], 1, ALL12, 6, 5) X(hbg[0][0], 2, 7, 6, 3) \
	X(gain[0], 1, ALL12, 5, 4) X(gain[0], 1, ALL12, 4, 3) X(lsfa[3], 1, 1, 5, 3) \
	/* WBE16_CRITICAL_BITS so far; the rest travels without error correction */ \
	X(lsfa[3], 1, 1, 3, 0) X(lag[0], 4, 7, 2, 0) X(interp, 1, 1, 4, 0) X(code[0], 1, ALL12, 17, 13) X(hbg[0][0], 2, 7, 3, 0) \
	X(lsfr[1], 1, 1, 7, 0) X(lag[0], 1, DLAGS, 3, 2) X(gain[0], 1, ALL12, 3, 2) X(code[0], 1, ALL12, 13, 0) \
	X(gain[0], 1, ALL12, 2, 0) X(hbl[0], 1, 7, 7, 0) X(hbg[0][1], 2, 7, 4, 0) X(lag[0], 1, DLAGS, 2, 0) \
	X(lsfr[2], 1, 1, 6, 0) X(lsfr[3], 1, 1, 5, 0) X(lsfr[4], 1, 1, 4, 0)
#endif
