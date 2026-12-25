/* SPDX-License-Identifier: GPL-3.0-or-later OR LicenseRef-WBE16-Commercial
 * Copyright (C) 2026 Cristian Termure (YO3TCO) <yo3tco@gmail.com>. See NOTICE and COMMERCIAL.md */
/* WBE16, WideBand Evolution Codec 16: 16 kHz wideband speech, 60 ms frames. Integer implementation.
 * Freestanding C99: no libm, no heap, no floating point. Encoder (wbe16_tx.c) and decoder (wbe16_rx.c) are separate modules
 * that share only the read-only tables (tab_fix.c), so that each can be loaded alone. */
#ifndef WBE16_H
#define WBE16_H
#include <stdint.h>
#define WBE16_SAMPLES 960
#define WBE16_BITS 453
#define WBE16_BYTES 57
#define WBE16_CRITICAL_BITS 109
/* Bytes of the states, and of the work memory each call needs (4-byte aligned). The work memory holds nothing between
 * calls and may be anyone's in the meantime. The sizes are checked at compile time. */
#define WBE16_ENC_STATE 2312
#define WBE16_DEC_STATE 3132
#define WBE16_ENC_SCRATCH 13220
#define WBE16_DEC_SCRATCH 9168
typedef struct wbe16_enc wbe16_enc;
typedef struct wbe16_dec wbe16_dec;
uint32_t wbe16_enc_size(void);
uint32_t wbe16_dec_size(void);
uint32_t wbe16_enc_scratch(void);
uint32_t wbe16_dec_scratch(void);
/* The module of a side must be loaded before any of its functions is called, the init included */
void wbe16_enc_init(wbe16_enc *);
void wbe16_dec_init(wbe16_dec *);
/* 1: high (default), 0: low */
void wbe16_enc_complexity(wbe16_enc *, int high);
void wbe16_encode(wbe16_enc *, const int16_t in[WBE16_SAMPLES], uint8_t out[WBE16_BYTES], void *scratch);
/* status: 0 clean frame; 1 the critical bits failed their CRC, the frame is concealed; 2 CRC good, but the link has been
 * correcting errors lately, so wrong unprotected bits are likely. soft: one value a bit in stream order, positive for 0,
 * log-likelihood ratio times 12, or NULL; used only with status 2. in and soft may lie in the work memory's block only if
 * they are outside its first WBE16_DEC_SCRATCH bytes */
void wbe16_decode(wbe16_dec *, const uint8_t in[WBE16_BYTES], const int8_t *soft, int status, int16_t out[WBE16_SAMPLES], void *scratch);
#endif
