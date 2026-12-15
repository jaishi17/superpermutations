# Build the checking and Detour tools.  `make` builds everything this system supports.
CXX      ?= c++
CXXFLAGS ?= -O3 -std=c++17

PORTABLE = spcheck detour_decode detour_encode detour_stream detourstat delstream
# These two use Apple's CommonCrypto for SHA-256, so they build on macOS only.
MACOS    = detourcheck spcheckp

ifeq ($(shell uname),Darwin)
TARGETS = $(PORTABLE) $(MACOS)
else
TARGETS = $(PORTABLE)
endif

all: $(TARGETS)

%: %.cpp
	$(CXX) $(CXXFLAGS) -o $@ $<

clean:
	rm -f $(PORTABLE) $(MACOS)

.PHONY: all clean
