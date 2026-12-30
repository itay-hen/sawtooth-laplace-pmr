CXX ?= g++
CXXFLAGS ?= -O3 -march=native -std=c++17 -Wall -Wno-sign-compare -Wno-unused-variable -Wno-self-assign -Wno-nontrivial-memcall
upmr: upmr.cpp model.hpp sampler.hpp measure.hpp divdiff.hpp opitz.hpp ddstate.hpp
	$(CXX) $(CXXFLAGS) -o upmr upmr.cpp
clean:
	rm -f upmr

# The local model.hpp includes directed-ring extensions. Keep those
# isolated from the Hermitian v37 driver.
.PHONY: v37
v37:
	test -f "$(UPMR_GENERAL)/closed_proposal.cpp"
	$(CXX) $(CXXFLAGS) -o upmr-v37 "$(UPMR_GENERAL)/upmr.cpp"
