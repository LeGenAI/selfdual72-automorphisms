# Build the order-3 programs (Section 5 of the paper).
#
#   make                 all programs below
#   make NAUTY_PREFIX=/usr/local      nauty installed elsewhere (needs include/nauty/traces.h and lib/libnauty.a)
#   make ARCHFLAGS=-march=native      on x86-64 (the recorded runs used -mcpu=native on Apple silicon)
#
# hermitian_universal_census.cpp uses <CommonCrypto/CommonDigest.h> (macOS) for its canonical keys, so
# hucensus and hucensus_conj build on macOS only.  The other programs are plain C++17.

CXX          = clang++
NAUTY_PREFIX ?= /opt/homebrew
ARCHFLAGS    ?= -mcpu=native
BIN          ?= bin

NAUTY_INC = -I$(NAUTY_PREFIX)/include/nauty
NAUTY_LIB = $(NAUTY_PREFIX)/lib/libnauty.a

PROGRAMS = $(BIN)/golay_extend $(BIN)/order3_check $(BIN)/cubic72_fc $(BIN)/hucensus $(BIN)/hucensus_conj $(BIN)/random_collector

all: $(PROGRAMS)

$(BIN):
	mkdir -p $(BIN)

# Section 5.4, the search (build line of the recorded run: clang++ -O3 -mcpu=native -std=c++17)
$(BIN)/golay_extend: src/golay_extend.cpp | $(BIN)
	$(CXX) -O3 $(ARCHFLAGS) -std=c++17 -o $@ $<

# Section 5.4, the second program (build line recorded for the second run)
$(BIN)/order3_check: src/order3_check.cpp | $(BIN)
	$(CXX) -O3 -DNDEBUG -std=c++17 -Wall -Wextra -Wpedantic $(ARCHFLAGS) -o $@ $<

# the earlier search used for the leaf count 195,840 (Section 5.4, first check)
$(BIN)/cubic72_fc: src/cubic72_fc.cpp | $(BIN)
	$(CXX) -O3 $(ARCHFLAGS) -std=c++17 -o $@ $<

# Proposition 5.2: canonical forms (Traces), extension of the length-22 codes (mode h24), A8 (mode h24stats)
$(BIN)/hucensus: src/hermitian_universal_census.cpp | $(BIN)
	$(CXX) -O3 -std=c++17 $(NAUTY_INC) -o $@ $< $(NAUTY_LIB)

# the same source with mode h24conj added by src/h24conj_mode.patch (Frobenius pairing, Section 5.2)
$(BIN)/hucensus_conj.cpp: src/hermitian_universal_census.cpp src/h24conj_mode.patch | $(BIN)
	patch -s -o $@ src/hermitian_universal_census.cpp < src/h24conj_mode.patch

$(BIN)/hucensus_conj: $(BIN)/hucensus_conj.cpp
	$(CXX) -O3 -std=c++17 $(NAUTY_INC) -o $@ $< $(NAUTY_LIB)

# deduplicating collector of the classification run (Proposition 5.2)
$(BIN)/random_collector: src/random_collector.cpp | $(BIN)
	$(CXX) -O3 -std=c++17 -o $@ $<

clean:
	rm -rf $(BIN)

.PHONY: all clean
