/* SPDX-License-Identifier: GPL-3.0-or-later OR LicenseRef-WBE16-Commercial
 * Copyright (C) 2026 Cristian Termure (YO3TCO) <yo3tco@gmail.com>. See NOTICE and COMMERCIAL.md */
/* Made by gentab.py from the reference tables: do not edit */
#ifndef TAB_FIX_H
#define TAB_FIX_H
#include <stdint.h>
#define CB_A0 wbe16_cb_a0
extern const int16_t CB_A0[1280];
#define Q_A0 15
#define CB_A1 wbe16_cb_a1
extern const int16_t CB_A1[640];
#define Q_A1 17
#define CB_A2 wbe16_cb_a2
extern const int16_t CB_A2[640];
#define Q_A2 17
#define CB_A3 wbe16_cb_a3
extern const int16_t CB_A3[320];
#define Q_A3 18
#define CB_R0 wbe16_cb_r0
extern const int16_t CB_R0[2560];
#define Q_R0 16
#define CB_R1 wbe16_cb_r1
extern const int16_t CB_R1[2560];
#define Q_R1 17
#define CB_R2 wbe16_cb_r2
extern const int16_t CB_R2[1280];
#define Q_R2 17
#define CB_R3 wbe16_cb_r3
extern const int16_t CB_R3[640];
#define Q_R3 18
#define CB_R4 wbe16_cb_r4
extern const int16_t CB_R4[320];
#define Q_R4 18
#define CB_H wbe16_cb_h
extern const int16_t CB_H[768];
#define Q_H 13
#define CB_G0 wbe16_cb_g0
extern const int16_t CB_G0[256];
#define CB_G1 wbe16_cb_g1
extern const int16_t CB_G1[64];
#define LSF_MEAN wbe16_lsf_mean
extern const int32_t LSF_MEAN[10];
#define LSF_PRED wbe16_lsf_pred
extern const int16_t LSF_PRED[10];
#define INTERP wbe16_interp
extern const int16_t INTERP[32];
#define GN_P wbe16_gn_p
extern const int16_t GN_P[64];
#define GN_M wbe16_gn_m
extern const int16_t GN_M[64];
#define GN_U wbe16_gn_u
extern const int32_t GN_U[64];
#define GN_L wbe16_gn_l
extern const int32_t GN_L[64];
#define PR_GN wbe16_pr_gn
extern const int16_t PR_GN[64];
#define PR_DL wbe16_pr_dl
extern const int16_t PR_DL[32];
#define PR_IN wbe16_pr_in
extern const int16_t PR_IN[16];
#define PR_HL wbe16_pr_hl
extern const int16_t PR_HL[128];
#define PR_G0 wbe16_pr_g0
extern const int16_t PR_G0[64];
#define PR_G1 wbe16_pr_g1
extern const int16_t PR_G1[16];
#define GN_E wbe16_gn_e
extern const int32_t GN_E[320];
#define GMEAN_L 355623
#define QMF_E wbe16_qmf_e
extern const int32_t QMF_E[32];
#define QMF_O wbe16_qmf_o
extern const int32_t QMF_O[32];
#define QMF_E16 wbe16_qmf_e16
extern const int16_t QMF_E16[32];
#define QMF_O16 wbe16_qmf_o16
extern const int16_t QMF_O16[32];
#define IP wbe16_ip
extern const int32_t IP[2][20];
#define ACW wbe16_acw
extern const int32_t ACW[240];
#define LAGW wbe16_lagw
extern const int32_t LAGW[11];
#define COS wbe16_cos
extern const int32_t COS[257];
#define NETWIN wbe16_netwin
extern const int32_t NETWIN[121];
#define LOG2T wbe16_log2t
extern const int32_t LOG2T[65];
#define EXP2T wbe16_exp2t
extern const int32_t EXP2T[65];
#define BWN wbe16_bwn
extern const int32_t BWN[11];
#define BWD wbe16_bwd
extern const int32_t BWD[11];
#endif
