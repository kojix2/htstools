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

TOOLS = snp-pileup dnafrags ppflag-fixer

all: $(TOOLS)

snp-pileup: snp-pileup.cpp
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) snp-pileup.cpp $(LDFLAGS) $(LDLIBS) -o $@

dnafrags: dnafrags.cpp dnafrags.h
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) dnafrags.cpp $(LDFLAGS) $(LDLIBS) -o $@

ppflag-fixer: ppflag-fixer.cpp ppflag-fixer.h
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) ppflag-fixer.cpp $(LDFLAGS) $(LDLIBS) -o $@

test: $(TOOLS)
	sh ./tests/run-tests.sh ./snp-pileup
	sh ./tests/run-other-tools-tests.sh ./dnafrags ./ppflag-fixer

clean:
	rm -f $(TOOLS)
	rm -rf $(addsuffix .dSYM,$(TOOLS))
