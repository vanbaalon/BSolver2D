CXX      := c++

# Boost.Multiprecision (+ Boost.Config, its only requirement in standalone mode)
# is vendored under third_party/; a system-wide Boost is used if one is present.
BOOST_INC := third_party/multiprecision/include

CXXFLAGS := -std=c++17 -O2 -DBOOST_MP_STANDALONE \
            -I$(BOOST_INC) -I/opt/homebrew/opt/boost/include \
            -I/opt/homebrew/opt/mpfr/include -I/opt/homebrew/opt/gmp/include
LDFLAGS  := -L/opt/homebrew/opt/mpfr/lib -L/opt/homebrew/opt/gmp/lib
LIBS     := -lmpfr -lgmp

TARGETS  := baxter_solver wavefun_solver wavefun_j3_solver wavefun_j3twist_solver

all: $(TARGETS)

baxter_solver: baxter_solver.cpp
	$(CXX) $(CXXFLAGS) $(LDFLAGS) -o $@ $< $(LIBS)

wavefun_solver: wavefun_solver.cpp norm_quadrature.hpp
	$(CXX) $(CXXFLAGS) $(LDFLAGS) -o $@ $< $(LIBS)

wavefun_j3_solver: wavefun_j3_solver.cpp norm_quadrature.hpp
	$(CXX) $(CXXFLAGS) $(LDFLAGS) -o $@ $< $(LIBS)

wavefun_j3twist_solver: wavefun_j3twist_solver.cpp j3twist_operators.hpp
	$(CXX) $(CXXFLAGS) $(LDFLAGS) -o $@ wavefun_j3twist_solver.cpp $(LIBS)

clean:
	rm -f $(TARGETS)

.PHONY: all clean
