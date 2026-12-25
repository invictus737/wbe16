# WBE16

A wideband speech codec for digital radio: voice up to 8 kHz in 7,550 bit/s, inside a 12.5 kHz channel. Created by Cristian Termure (YO3TCO).

[Listen and compare it with DMR, TETRA and M17](https://wbe16-codec.pages.dev)

## Build and try

You need a C99 compiler and, for the test, Python 3.

```sh
make
make test
build/wbe16 enc voice.wav voice.wbe16      # voice.wav: 16 kHz, 16-bit, mono
build/wbe16 dec voice.wbe16 decoded.wav
```

The codec is integer-only C99, with no heap and no maths library. Its interface is `src/codec/wbe16.h`; the bit format is in [docs/SPEC.md](docs/SPEC.md).

| Folder | Contents |
|---|---|
| `src/codec` | encoder, decoder with its small neural network, command-line tool |
| `src/modem` | 4FSK modem with error correction, and a link simulator |
| `testvec` | speech and the exact bits it must give |

## Licence

You choose one of two:

- **GPL-3.0-or-later**, free, also for commercial use. If you distribute a product with WBE16 inside, you must offer the product's corresponding source code under the GPL.
- **Commercial licence**, paid, for closed products, resale and custom integration. See [COMMERCIAL.md](COMMERCIAL.md) or write to yo3tco@gmail.com.

Amateur radio projects that cannot meet the GPL, for example because their firmware contains a closed vocoder, may write to ask for an exception.

The specification `docs/SPEC.md` is under CC BY 4.0. The credit that must be kept is in [NOTICE](NOTICE). The name is covered by [TRADEMARKS.md](TRADEMARKS.md), the training and test speech by [DATA.md](DATA.md).

No patent search has been made.
