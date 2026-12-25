# make         builds build/wbe16 (codec) and build/linksim (4FSK link simulator)
# make test    compares the build with the stored test vectors
CC ?= cc
CFLAGS ?= -O2 -std=c99 -Wall -Wextra
B = build
all: $(B)/wbe16 $(B)/linksim
$(B)/wbe16: $(wildcard src/codec/*.c src/codec/*.h) | $(B)
	$(CC) $(CFLAGS) -DWBE16_FIXED -Isrc/codec -o $@ src/codec/wbe16tool.c src/codec/wbe16_tx.c src/codec/wbe16_rx.c src/codec/tab_fix.c
$(B)/linksim: $(wildcard src/modem/*.c src/modem/*.h) | $(B)
	$(CC) -O3 -w -o $@ src/modem/linksim.c src/modem/wbe16_modem.c -lm
$(B):
	mkdir -p $(B)
test: all
	python3 tools/check.py
clean:
	rm -rf $(B)
.PHONY: all test clean
