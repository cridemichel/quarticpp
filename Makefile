BREWINST=.brew_packages_installed_
NO_BREW_GOALS := quartic test test_fastmath test_omp bench coverage clean
ifeq ($(filter $(MAKECMDGOALS),$(NO_BREW_GOALS)),)
ifeq ("$(wildcard $(BREWINST))","")
ifeq ($(shell command -v brew 2> /dev/null),)
  $(error Please install homebrew first!)
endif
# check if homebrew is installed 
HBPACK=$(shell brew ls --versions gmp gcc boost) 
ifeq ($(shell echo $(HBPACK)),)
  $(warning Please install gmp, boost and gcc homebrew packages through the command:)
  $(warning > brew install gmp boost gcc)
  $(error Aborting...)
endif
ifeq ($(shell echo $(HBPACK)|grep gmp),)
  $(warning Please install gmp homebrew packages through the command:)
  $(warning > brew install gmp)
  $(error Aborting...)
  GMPPAK=0
else	
  GMPPAK=1
endif
ifeq ($(shell echo $(HBPACK)|grep gcc),)
  $(warning Please install gcc homebrew packages through the command:)
  $(warning > brew install gcc)
  $(error Aborting...)
  GCCPAK=0
else	
  $(shell CC=$[$CC+1])
  GCCPAK=1
endif
ifeq ($(shell echo $(HBPACK)|grep boost),)
  $(warning Please install boost homebrew packages through the command:)
  $(warning > brew install boost)
  $(error Aborting...)
  BOOSTPAK=0
else
  BOOSTPAK=1
endif
ifeq ($(GMPPAK),1)
  ifeq ($(GCCPAK),1)
    ifeq ($(BOOSTPAK),1) 
      $(shell touch $(BREWINST))
    endif
  endif
endif
endif
endif
ifneq ($(shell command -v brew 2> /dev/null),)
ifeq ($(HBDIR),)
  HBDIR=$(shell brew --prefix)
endif
endif
ifeq (,$(findstring intercept,$(CXX)))
  #check if GNU g++ is installed
  ifneq ("$(wildcard $(HBDIR))","")
    CXXHB=$(shell ls $(HBDIR)/bin/g++-[0-9]* | sort -t - -k 2 -n | tail -1)
    ifneq ("$(wildcard $(CXXHB))","")
       	CXX=$(shell basename $(CXXHB))
        $(info Found GNU $(CXX) from homebrew)
    else	
	CXX=g++
    endif
  else
    $(info Homebrew not installed, I am going to use g++)
    CXX=g++
  endif
endif
ifneq ($(HBDIR),)
HBLIBS=-L $(HBDIR)/lib -lmpc -lmpfr -lgmp -lgmpxx
HBHDRS=-I $(HBDIR)/include
else
HBLIBS=-lmpc -lmpfr -lgmp -lgmpxx
HBHDRS=
endif
LIBS=$(HBLIBS) 
CXXFLAGS= -Wall -Wno-pessimizing-move -std=c++17 -O3 
CXXFLAGSMP=$(CXXFLAGS) $(HBHDRS)
HEADERS=./quartic.hpp ./pvector.hpp ./quartic_batch.hpp ./quartic_batch_omp.hpp ./quartic_warm.hpp
LDFLAGS=-lm $(LIBS) 
all: quartic quartic_mp quartic_cmplx accuracytest statanalysis

quartic: quartic.cpp $(HEADERS)
	$(CXX) $(CXXFLAGS) -o quartic quartic.cpp  

quartic_mp: quartic_mp.cpp $(HEADERS) 
	$(CXX) $(CXXFLAGSMP) $(LDFLAGS) -o quartic_mp quartic_mp.cpp  

quartic_cmplx: quartic_cmplx.cpp $(HEADERS) 
	$(CXX) $(CXXFLAGSMP) $(LDFLAGS) -o quartic_cmplx quartic_cmplx.cpp  

accuracytest: accuracytest.cpp $(HEADERS)
	$(CXX) $(CXXFLAGSMP) $(LDFLAGS) -o accuracytest accuracytest.cpp  

statanalysis: statanalysis.cpp $(HEADERS)
	$(CXX) $(CXXFLAGSMP) $(LDFLAGS) -o statanalysis statanalysis.cpp  

TEST_DEPS = $(HEADERS) tests/test_framework.hpp tests/test_datasets.hpp tests/test_contracts.hpp

# Auto-detect host AVX2/FMA and OpenMP support for portable testing and coverage
ifeq ($(findstring sh,$(SHELL)),)
  DEVNULL := NUL
else
  DEVNULL := /dev/null
endif
NATIVE_MACROS := $(shell $(CXX) -dM -E -march=native -x c++ $(DEVNULL) 2>$(DEVNULL))
HAS_NATIVE_AVX2 ?= $(if $(findstring __AVX2__,$(NATIVE_MACROS)),1,0)
HAS_NATIVE_FMA  ?= $(if $(findstring __FMA__,$(NATIVE_MACROS)),1,0)
OPENMP_MACROS := $(shell $(CXX) -fopenmp -dM -E -x c++ $(DEVNULL) 2>$(DEVNULL))
HAS_OPENMP      ?= $(if $(findstring _OPENMP,$(OPENMP_MACROS)),1,0)

TEST_BINS = tests/test_quartic_real tests/test_quartic_cmplx tests/test_pvector tests/test_fast_math_kernels tests/test_quartic_batch tests/test_quartic_warm
ifeq ($(HAS_OPENMP),1)
  TEST_BINS += tests/test_quartic_batch_omp
endif

COV_FLAGS = -Wall -Wextra -Wno-pessimizing-move -std=c++17 -O0 -g --coverage
COV_GCNO = tests/cov_real-test_quartic_real.gcno \
           tests/cov_real_fm-test_quartic_real.gcno \
           tests/cov_cmplx-test_quartic_cmplx.gcno \
           tests/cov_pvec-test_pvector.gcno \
           tests/cov_fast_math-test_fast_math_kernels.gcno \
           tests/cov_batch-test_quartic_batch.gcno \
           tests/cov_warm-test_quartic_warm.gcno
ifeq ($(HAS_NATIVE_FMA),1)
  COV_GCNO += tests/cov_fast_math_nat-test_fast_math_kernels.gcno
endif
ifeq ($(HAS_NATIVE_AVX2),1)
  COV_GCNO += tests/cov_batch_avx2-test_quartic_batch.gcno
  COV_BATCH_AVX2_FLAGS = -march=native $(if $(filter 1,$(HAS_OPENMP)),-fopenmp,)
else ifeq ($(HAS_OPENMP),1)
  COV_GCNO += tests/cov_batch_omp-test_quartic_batch.gcno
endif

tests/test_quartic_real: tests/test_quartic_real.cpp $(TEST_DEPS)
	$(CXX) $(CXXFLAGS) -Wextra -o $@ $<

tests/test_quartic_cmplx: tests/test_quartic_cmplx.cpp $(TEST_DEPS)
	$(CXX) $(CXXFLAGS) -Wextra -o $@ $<

tests/test_pvector: tests/test_pvector.cpp $(TEST_DEPS)
	$(CXX) $(CXXFLAGS) -Wextra -o $@ $<

tests/test_fast_math_kernels: tests/test_fast_math_kernels.cpp $(TEST_DEPS)
	$(CXX) $(CXXFLAGS) -Wextra -o $@ $<

tests/test_quartic_batch: tests/test_quartic_batch.cpp $(TEST_DEPS)
	$(CXX) $(CXXFLAGS) -Wextra -o $@ $<

tests/test_quartic_batch_omp: tests/test_quartic_batch.cpp $(TEST_DEPS)
	$(CXX) $(CXXFLAGS) -Wextra -fopenmp -o $@ $<

tests/test_quartic_warm: tests/test_quartic_warm.cpp $(TEST_DEPS)
	$(CXX) $(CXXFLAGS) -Wextra -o $@ $<

tests/test_quartic_real_fastmath: tests/test_quartic_real.cpp $(TEST_DEPS)
	$(CXX) $(CXXFLAGS) -Wextra -DFAST_MATH -o $@ $<

tests/bench_regression: tests/bench_regression.cpp $(HEADERS)
	$(CXX) $(CXXFLAGS) -Wextra -o $@ $<

test: $(TEST_BINS)
	./tests/test_quartic_real
	./tests/test_quartic_cmplx
	./tests/test_pvector
	./tests/test_fast_math_kernels
	./tests/test_quartic_batch
	./tests/test_quartic_warm
ifeq ($(HAS_OPENMP),1)
	./tests/test_quartic_batch_omp
endif

test_omp: tests/test_quartic_batch_omp
	./tests/test_quartic_batch_omp

test_fastmath: tests/test_quartic_real_fastmath
	./tests/test_quartic_real_fastmath

bench: tests/bench_regression
	./tests/bench_regression

coverage: $(TEST_DEPS) tests/test_quartic_real.cpp tests/test_quartic_cmplx.cpp tests/test_pvector.cpp tests/test_fast_math_kernels.cpp tests/test_quartic_batch.cpp tests/test_quartic_warm.cpp
	rm -f *.gcda *.gcno *.gcov tests/*.gcda tests/*.gcno tests/*.gcov
	$(CXX) $(COV_FLAGS) -o tests/cov_real tests/test_quartic_real.cpp
	$(CXX) $(COV_FLAGS) -DFAST_MATH -o tests/cov_real_fm tests/test_quartic_real.cpp
	$(CXX) $(COV_FLAGS) -o tests/cov_cmplx tests/test_quartic_cmplx.cpp
	$(CXX) $(COV_FLAGS) -o tests/cov_pvec tests/test_pvector.cpp
	$(CXX) $(COV_FLAGS) -o tests/cov_fast_math tests/test_fast_math_kernels.cpp
	$(CXX) $(COV_FLAGS) -o tests/cov_batch tests/test_quartic_batch.cpp
	$(CXX) $(COV_FLAGS) -o tests/cov_warm tests/test_quartic_warm.cpp
	./tests/cov_real
	./tests/cov_real_fm
	./tests/cov_cmplx
	./tests/cov_pvec
	./tests/cov_fast_math
	./tests/cov_batch
	./tests/cov_warm
ifeq ($(HAS_NATIVE_FMA),1)
	$(CXX) $(COV_FLAGS) -march=native -o tests/cov_fast_math_nat tests/test_fast_math_kernels.cpp
	./tests/cov_fast_math_nat
endif
ifeq ($(HAS_NATIVE_AVX2),1)
	$(CXX) $(COV_FLAGS) $(COV_BATCH_AVX2_FLAGS) -o tests/cov_batch_avx2 tests/test_quartic_batch.cpp
	./tests/cov_batch_avx2
else ifeq ($(HAS_OPENMP),1)
	$(CXX) $(COV_FLAGS) -fopenmp -o tests/cov_batch_omp tests/test_quartic_batch.cpp
	./tests/cov_batch_omp
endif
	gcov -b -c $(COV_GCNO)

clean:
	rm -f quartic quartic_mp quartic_cmplx accuracytest statanalysis *.o $(BREWINST) \
	      $(TEST_BINS) tests/test_quartic_batch_omp tests/test_quartic_real_fastmath tests/bench_regression tests/cov_* \
	      *.exe tests/*.exe *.gcda *.gcno *.gcov tests/*.gcda tests/*.gcno tests/*.gcov

.PHONY: all test test_fastmath test_omp bench coverage clean
