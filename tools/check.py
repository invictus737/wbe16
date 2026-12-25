# SPDX-License-Identifier: GPL-3.0-or-later OR LicenseRef-WBE16-Commercial
# Copyright (C) 2026 Cristian Termure (YO3TCO) <yo3tco@gmail.com>. See NOTICE and COMMERCIAL.md
"""Quick end-to-end check used by `make test`. Standard library only."""
import os, subprocess, sys, tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
B, V = os.path.join(ROOT, 'build'), os.path.join(ROOT, 'testvec')
bad = 0


def run(*a):
    subprocess.run([str(x) for x in a], check=True, capture_output=True)


def rd(p):
    return open(p, 'rb').read()


def check(name, ok):
    global bad
    bad += not ok
    print(('ok    ' if ok else 'FAIL  ') + name)


with tempfile.TemporaryDirectory() as t:
    for v in sorted(f[:-4] for f in os.listdir(V) if f.endswith('.wav')):
        w = f'{V}/{v}.wav'
        run(f'{B}/wbe16', 'enc', w, f'{t}/a')
        check(f'{v}: fixed encoder gives the stored bits', rd(f'{t}/a') == rd(f'{V}/{v}.wbe16'))
        run(f'{B}/wbe16', 'dec', f'{t}/a', f'{t}/a.wav')
        run(f'{B}/linksim', f'{t}/a', f'{t}/b', '--soft', f'{t}/b.soft')
        check(f'{v}: 4FSK without noise returns every bit', rd(f'{t}/a') == rd(f'{t}/b') and 0 not in rd(f'{t}/b.flags'))
        run(f'{B}/wbe16', 'dec', f'{t}/b', f'{t}/b.wav', f'{t}/b.flags', f'{t}/b.soft')
        check(f'{v}: audio after the link equals audio without it', rd(f'{t}/a.wav') == rd(f'{t}/b.wav'))
sys.exit(bad != 0)
