# Builds the C/C++ programs of the Klein four group part (Section 4 of the paper).
#   production/c22_row         search program of Theorem 4.5 (production/src/c22_row.cpp)
#   production/c22_row_g       the same binary under the name used by run_stratum.sh and run_plain22.sh
#   independent/klein_search   search program of the second implementation (independent/klein_search.c)
#   independent/klein_search_v2  the same binary under the name used by the test scripts of the second implementation
#   independent/codecheck      direct weight computations of the second implementation (independent/codecheck.c)
# The programs do not link against nauty. nauty is used only through its `dreadnaut` program, which must be on PATH
# (production/src/aut41.py, production/src/row_group.py, independent/nauty_tools.py); NAUTY_PREFIX is used to find it.
NAUTY_PREFIX ?= /opt/homebrew
CXX = clang++
CC = clang
CXXFLAGS ?= -O3 -std=c++17 -Wall
CFLAGS ?= -O3 -Wall

BINS = production/c22_row production/c22_row_g independent/klein_search independent/klein_search_v2 independent/codecheck

all: $(BINS)

production/c22_row: production/src/c22_row.cpp
	$(CXX) $(CXXFLAGS) -o $@ $<

production/c22_row_g: production/c22_row
	cp $< $@

independent/klein_search: independent/klein_search.c
	$(CC) $(CFLAGS) -o $@ $< -lm

independent/klein_search_v2: independent/klein_search
	cp $< $@

independent/codecheck: independent/codecheck.c
	$(CC) $(CFLAGS) -o $@ $<

# Directory layout expected by the original run scripts in production/ (src2 and src3 held the scripts of
# production/src on the machine that ran them; see README.md, Section 4).
run-layout: production/c22_row production/c22_row_g
	cd production && for d in src2 src3; do [ -e $$d ] || ln -s src $$d; done

check-dreadnaut:
	@command -v dreadnaut >/dev/null || { [ -x $(NAUTY_PREFIX)/bin/dreadnaut ] && echo "add $(NAUTY_PREFIX)/bin to PATH"; } || echo "dreadnaut (nauty) not found"

clean:
	rm -f $(BINS)

.PHONY: all clean run-layout check-dreadnaut
