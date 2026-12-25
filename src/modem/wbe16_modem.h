/* SPDX-License-Identifier: GPL-3.0-or-later OR LicenseRef-WBE16-Commercial
 * Copyright (C) 2026 Cristian Termure (YO3TCO) <yo3tco@gmail.com>. See NOTICE and COMMERCIAL.md */
/* WBE16 4FSK modem: 60 ms frames, 288 symbols at 4800 sym/s.
 * Portable C99, integer only (int16/int32), no heap, no libc beyond mem*().
 * Written from scratch for this project. */
#ifndef WBE16_MODEM_H
#define WBE16_MODEM_H
#include <stdint.h>
#ifdef __cplusplus
extern "C" {
#endif

#define WBE16_VOICE_BYTES   57      /* 453 bits, the last 3 of the array are 0 */
#define WBE16_VOICE_BITS    453
#define WBE16_CRIT_BITS     109     /* voice bits 0..108: CRC-10 + K=7, 200 coded bits */
#define WBE16_FRAME_SYMS    288
#define WBE16_FRAME_BITS    576
#define WBE16_FRAME_SAMPLES 480     /* at 8 kHz */
#define WBE16_SYNC_SYMS     16
#define WBE16_PREAMBLE_SYMS 96      /* recommended key-up preamble (+3,-3,...) */
#define WBE16_UNIT          1024    /* soft value of a +1 symbol; +3 is 3072 */

/* ---------- transmit ---------- */
/* Symbols come out as -3,-1,+1,+3. Dibit map 01:+3 00:+1 10:-1 11:-3.
 * sig is the 8-bit slow signalling chunk, protected with the critical bits. */
void wbe16_frame_encode(const uint8_t voice[WBE16_VOICE_BYTES], uint8_t sig,
                      int8_t sym[WBE16_FRAME_SYMS]);

/* Slow superframe: 8 chunks (480 ms), any 8 consecutive good ones will do.
 * chunk = index(3) | 5 bits of { mode(4), id(24), CRC-12(12) }. */
uint8_t wbe16_slow_chunk(uint8_t mode4, uint32_t id24, unsigned index);
typedef struct { uint8_t part[8]; uint8_t age[8]; } wbe16_slow_t;   /* zero to reset */
/* Call once per frame (sig_ok=0 for a lost chunk). Returns 1 and fills
 * mode/id when a complete superframe with a good CRC is held. */
int wbe16_slow_push(wbe16_slow_t *s, int sig_ok, uint8_t chunk, uint8_t *mode4, uint32_t *id24);

/* ---------- frame decode ---------- */
typedef struct {
    uint8_t  voice[WBE16_VOICE_BYTES];
    uint8_t  crc_ok;          /* CRC-10 matched and coded_errs <= WBE16_MAX_CODED_ERRS */
    uint8_t  crc_raw;         /* CRC-10 alone */
    uint8_t  sig_ok, sig;     /* signalling chunk; sig_ok = crc_ok */
    uint8_t  rank;            /* 0: best path; n: n-th list path passed the CRC */
    uint8_t  sync_errs;       /* wrong bits in the 32-bit sync word */
    uint8_t  coded_errs;      /* channel bits of 200 that disagree with the re-encoded path */
    uint16_t ber_e4;          /* raw channel BER estimate, 1e-4 units (from coded_errs) */
    uint16_t evm;             /* rms distance to nearest level, WBE16_UNIT = one level step /2 */
    uint8_t  chan[WBE16_FRAME_BITS / 8];  /* first-pass hard decision of every channel bit, on-air order */
    int8_t   soft[WBE16_VOICE_BITS];      /* per voice bit: >0 is 0, <0 is 1, 
                                         * P(wrong) = 1/(1+exp(|v|/12)), see README */
    uint32_t sample_pos;      /* demodulator only: 8 kHz sample index of symbol 0 */
} wbe16_frame_t;

#ifndef WBE16_MAX_CODED_ERRS
#define WBE16_MAX_CODED_ERRS 32
#endif

typedef struct {              /* convolutional decoder */
    uint32_t dec[133][2];
    int16_t  ck[22][64];      /* path metrics every 6 stages, only for soft critical bits */
    int16_t  pm[2][64];
} wbe16_vit_t;

typedef struct {              /* for wbe16_frame_decode() alone */
    int8_t   llr[WBE16_FRAME_BITS];
    uint8_t  allow[WBE16_FRAME_SYMS];
    wbe16_vit_t v;
} wbe16_dec_work_t;

/* soft[]: 288 symbol values, WBE16_UNIT per symbol unit. */
void wbe16_frame_decode(const int16_t soft[WBE16_FRAME_SYMS], wbe16_frame_t *out,
                      wbe16_dec_work_t *w);

/* ---------- demodulator, 8 kHz discriminator samples ---------- */
enum { WBE16_BANK_RRC = 0, WBE16_BANK_FLAT = 1, WBE16_BANK_2650 = 2 };
#define WBE16_NEQ   7
#ifndef WBE16_BUF
#define WBE16_BUF   1760        /* samples: the frame in work, up to 2 waiting, one push of up to 480 */
#endif
#define WBE16_ZLEN  (WBE16_FRAME_SYMS + WBE16_NEQ - 1)

#ifndef WBE16_RMOVES
#define WBE16_RMOVES 60
#endif
#define WBE16_NC    3           /* sync candidates kept per frame time */
typedef struct { int32_t score, pos, amp, off; } wbe16_cand_t;
typedef struct { int32_t gain; int16_t k, ck; int8_t e0, e1; uint8_t c; } wbe16_move_t;

/* Scratch: any 4-byte aligned memory. Used only inside wbe16_demod_poll(); nothing in it has to
 * survive from one call to the next, so it can be shared with the speech decoder. */
typedef struct {
    union {
        struct {
            int32_t  z[WBE16_ZLEN];             /* symbols before the equaliser; later correlations of the residual */
            int16_t  rl[WBE16_FRAME_SYMS];      /* local noise level */
            wbe16_move_t mv[WBE16_RMOVES];
            int16_t  tmp[2 * WBE16_FRAME_SYMS];
        } r;
        wbe16_vit_t v;                          /* the decoder runs when none of the above is needed */
    } u;
    int16_t  zn[WBE16_ZLEN], inn[WBE16_FRAME_SYMS + 8];
    int16_t  ep[2 * WBE16_FRAME_SYMS + 48];     /* click resolver: whitened residual */
    uint8_t  allow[WBE16_FRAME_SYMS], tb[WBE16_FRAME_SYMS];
    int32_t  cc[9]; int cck;                  /* click correlations of window cck */
    int16_t  fo[4], fg[4]; int nfit;          /* level corrections made to x */
} wbe16_scratch_t;

/* Persistent receiver state, one per receiver. */
typedef struct {
    int16_t  buf[WBE16_BUF];
    /* the frame in work: kept because its second half may be done in a later call */
    int16_t  x[WBE16_FRAME_SYMS], half[WBE16_FRAME_SYMS];   /* symbols, and samples midway between them */
    int8_t   llr[WBE16_FRAME_BITS], dec[WBE16_FRAME_SYMS];
    uint8_t  clk[WBE16_FRAME_SYMS], chan[WBE16_FRAME_BITS / 8];
    uint16_t evm;
    uint8_t  pend;            /* 0, or the parts of that frame already done */
    uint8_t  ok, rank, again, cheap, noeq;
    int16_t  want;
    int32_t  pa, po;
    /* tracker */
    int32_t  n;               /* samples held */
    uint32_t base;            /* absolute index of buf[0] */
    int32_t  pos;             /* Q16 position of next symbol 0, relative to buf[0] */
    int32_t  rate;            /* Q16 samples/frame timing drift */
    int32_t  amp, off;        /* symbol unit and centre, Q4 sample counts */
    int32_t  eq[WBE16_NEQ];     /* Q14 */
    int32_t  load;            /* work account, see wbe16_modem.c */
    wbe16_cand_t cand[WBE16_NC];
    uint8_t  locked, bad, bank, eq_on;
    uint8_t  looked;          /* cand[] is filled */
    uint8_t  phase, sig[8], sigage[8];   /* signalling chunks seen, by frame number mod 8 */
    uint8_t  base_hw;         /* baseline tracker half window in symbols; init sets 0 = off.
                               * Set 16 if the audio path is AC coupled (costs about 0.3 dB) */
    wbe16_scratch_t *s;         /* valid during a poll only */
} wbe16_demod_t;

void wbe16_demod_init(wbe16_demod_t *d, int bank, int adaptive_eq);
/* Accepts up to n samples, returns how many fitted. Poll until 0 after each push. To save CPU
 * peaks a finished frame may be held until the next push: after the last sample push silence. */
int  wbe16_demod_push(wbe16_demod_t *d, const int16_t *s, int n);
/* 1: a frame was written to *f. 0: more samples needed (*f may have been overwritten). */
int  wbe16_demod_poll(wbe16_demod_t *d, wbe16_scratch_t *scratch, wbe16_frame_t *f);

#ifdef __cplusplus
}
#endif
#endif
