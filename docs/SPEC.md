# WBE16 bit format

By Cristian Termure (YO3TCO), yo3tco@gmail.com. This document is under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/): anyone may use it, naming the author.

| | |
|---|---|
| Input and output | 16 kHz, 16-bit, mono, 0 to 8 kHz |
| Frame | 60 ms, 960 samples, 453 bits in 57 bytes, most significant bit first, last 3 bits zero |
| Voice bit rate | 7,550 bit/s |
| Codec delay | 960 + 622 samples, 99 ms, without computing and radio time |

## Voice bits

| Field | Bits | |
|---|---|---|
| LSF, anchor | 24 | four-stage vector quantiser, 7+6+6+5, with prediction |
| LSF, interpolation | 4 | 16 pairs of weights |
| LSF, residue of sets 1 and 2 | 29 | joint five-stage vector quantiser of 20 values, 7+7+6+5+4 |
| Pitch, absolute | 3 x 8 | every 20 ms |
| Pitch, differential | 9 x 5 | steps of 1/3 sample |
| Gains | 12 x 6 | pitch gain and correction of the pulse gain |
| Pulses | 12 x 17 | four pulses every 5 ms: four signs, positions 3+3+3+4 |
| Envelope, 4 to 8 kHz | 3 x 7 | vector quantiser of 6 LSF |
| Gains, 4 to 8 kHz | 3 x (6+4) | four energies in dB |
| **Total** | **453** | |

`FMT_ORDER` in `src/codec/wbe16_fmt.h` defines the order of the bits. `src/codec/tab_fix.c` holds the codebooks. The decoded sound is defined by `src/codec`. Bits 0 to 108 are critical: if they are wrong, the frame is lost.

## Radio frame

576 bits every 60 ms, 4FSK at 4,800 symbols/s, 9,600 bit/s, 12.5 kHz channel.

| Part | Channel bits |
|---|---|
| Sync `75F55DFF` | 32 |
| 109 critical bits, 8 signalling, CRC-10, 6 tail: 133 bits, convolutional code K=7, punctured to about 2/3 | 200 |
| Remaining voice bits, unprotected | 344 |

`src/modem/wbe16_modem.c` and `wbe16_tables.h` define the puncturing, the interleaving and the signalling bits.

## Decoder

1. **Frame status.** 0 clean, 1 lost, 2 good but with recent errors. With status 2 and soft bits, the decoder weighs the possible values by how sure each bit is: P(wrong) = 1/(1+exp(|soft|/12)).
2. **Synthesis.** 0 to 4 kHz from pitch, pulses and linear prediction; 4 to 8 kHz from shaped noise and the low-band excitation.
3. **Refinement.** A small network with 4-bit weights gives gains between 0 and 2.5 every 15 ms: 129 for 0 to 4 kHz and 16 for 4 to 8 kHz. It adds no bits.
4. **Limiter** for peaks after lost or doubtful frames.
