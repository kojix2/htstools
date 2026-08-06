CXX ?= c++
PKG_CONFIG ?= pkg-config

HTSLIB_CPPFLAGS ?= $(shell $(PKG_CONFIG) --cflags htslib 2>/dev/null)
HTSLIB_LDLIBS ?= $(shell $(PKG_CONFIG) --libs htslib 2>/dev/null)
ARGP_CPPFLAGS ?=
ARGP_LDLIBS ?=

ifeq ($(strip $(HTSLIB_LDLIBS)),)
HTSLIB_LDLIBS = -lhts
endif

CPPFLAGS += $(HTSLIB_CPPFLAGS) $(ARGP_CPPFLAGS)
CXXFLAGS ?= -O2 -g -Wall -Wextra -std=c++11
LDLIBS += $(HTSLIB_LDLIBS) $(ARGP_LDLIBS)

.PHONY: all clean test

all: snp-pileup

snp-pileup: snp-pileup.cpp snp-pileup.h
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) snp-pileup.cpp $(LDFLAGS) $(LDLIBS) -o $@

test: snp-pileup
	sh ./tests/run-tests.sh ./snp-pileup

clean:
	rm -f snp-pileup
	rm -rf snp-pileup.dSYM
