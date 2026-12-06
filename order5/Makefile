# Build the order-5 programs.  nauty (B. D. McKay and A. Piperno) is needed for the engine and for dcanon;
# the separate program c5_independent_check needs only a C++17 compiler.
#   make                      build all three programs into bin/
#   make NAUTY_PREFIX=/usr    if nauty is installed elsewhere (headers in $(NAUTY_PREFIX)/include/nauty)
NAUTY_PREFIX ?= /opt/homebrew
NAUTY_INC    ?= $(NAUTY_PREFIX)/include/nauty
NAUTY_LIB    ?= $(NAUTY_PREFIX)/lib/libnauty.a
ifeq ($(origin CXX),default)
CXX = clang++
endif
CXXFLAGS     ?= -O3 -std=c++17

BIN = bin/c5_chain_engine bin/c5_independent_check bin/dcanon

all: $(BIN)

bin/c5_chain_engine: src/c5_chain_engine.cpp
	@mkdir -p bin
	$(CXX) $(CXXFLAGS) -I$(NAUTY_INC) $< $(NAUTY_LIB) -o $@

bin/dcanon: src/dcanon.cpp
	@mkdir -p bin
	$(CXX) $(CXXFLAGS) -I$(NAUTY_INC) $< $(NAUTY_LIB) -o $@

bin/c5_independent_check: src/c5_independent_check.cpp
	@mkdir -p bin
	$(CXX) $(CXXFLAGS) $< -o $@

clean:
	rm -rf bin

.PHONY: all clean
