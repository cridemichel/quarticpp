BREWINST=.brew_packages_installed_
NO_BREW_GOALS := quartic test test_fastmath test_omp test_headers test_werror bench coverage clean python_lib python_test
PYTHON ?= python
ifeq ($(findstring sh,$(SHELL)),)
  DEVNULL := NUL
else
  DEVNULL := /dev/null
endif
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
ifeq ($(filter environment environment\ override command\ line override,$(origin CXX)),)
ifeq (,$(findstring intercept,$(CXX)))
  #check if GNU g++ is installed
  ifneq ("$(wildcard $(HBDIR))","")
    CXXHB=$(shell ls $(HBDIR)/bin/g++-[0-9]* 2>$(DEVNULL) | sort -t - -k 2 -n | tail -1)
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
endif
ifneq ($(HBDIR),)
HBLIBS=-L $(HBDIR)/lib -lmpc -lmpfr -lgmp -lgmpxx
HBHDRS=-I $(HBDIR)/include
else
HBLIBS=-lmpc -lmpfr -lgmp -lgmpxx
HBHDRS=
endif
LIBS=$(HBLIBS) 
CXXFLAGS ?= -Wall -Wextra -std=c++17 -O3
EXTRA_CXXFLAGS ?=
ALL_CXXFLAGS = $(CXXFLAGS) $(EXTRA_CXXFLAGS)
CXXFLAGSMP = $(ALL_CXXFLAGS) $(HBHDRS)
GCOV ?= gcov
HEADERS=./quartic.hpp ./pvector.hpp ./quartic_batch.hpp ./quartic_batch_cmplx.hpp ./quartic_batch_warm.hpp ./quartic_batch_omp.hpp ./quartic_warm.hpp
LDFLAGS=-lm $(LIBS) 
all: quartic quartic_mp quartic_cmplx accuracytest statanalysis

quartic: quartic.cpp $(HEADERS)
	$(CXX) $(ALL_CXXFLAGS) -o quartic quartic.cpp  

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
NATIVE_MACROS := $(shell $(CXX) -dM -E -march=native -x c++ $(DEVNULL) 2>$(DEVNULL))
HAS_NATIVE_AVX2 ?= $(if $(findstring __AVX2__,$(NATIVE_MACROS)),1,0)
HAS_NATIVE_FMA  ?= $(if $(findstring __FMA__,$(NATIVE_MACROS)),1,0)
OPENMP_MACROS := $(shell $(CXX) -fopenmp -dM -E -x c++ $(DEVNULL) 2>$(DEVNULL))
HAS_OPENMP      ?= $(if $(findstring _OPENMP,$(OPENMP_MACROS)),1,0)

TEST_BINS = tests/test_quartic_real tests/test_quartic_cmplx tests/test_pvector tests/test_fast_math_kernels tests/test_quartic_batch tests/test_quartic_batch_cmplx tests/test_quartic_batch_warm tests/test_quartic_warm tests/test_headers_odr
ifeq ($(HAS_OPENMP),1)
  TEST_BINS += tests/test_quartic_batch_omp tests/test_quartic_batch_cmplx_omp tests/test_quartic_batch_warm_omp
endif

COV_FLAGS = -Wall -Wextra -std=c++17 -O0 -g --coverage
COV_GCNO = tests/cov_real-test_quartic_real.gcno \
           tests/cov_real_fm-test_quartic_real.gcno \
           tests/cov_cmplx-test_quartic_cmplx.gcno \
           tests/cov_pvec-test_pvector.gcno \
           tests/cov_fast_math-test_fast_math_kernels.gcno \
           tests/cov_batch-test_quartic_batch.gcno \
           tests/cov_batch_cmplx-test_quartic_batch_cmplx.gcno \
           tests/cov_batch_warm-test_quartic_batch_warm.gcno \
           tests/cov_warm-test_quartic_warm.gcno
ifeq ($(HAS_NATIVE_FMA),1)
  COV_GCNO += tests/cov_fast_math_nat-test_fast_math_kernels.gcno
endif
ifeq ($(HAS_NATIVE_AVX2),1)
  COV_GCNO += tests/cov_batch_avx2-test_quartic_batch.gcno \
              tests/cov_batch_avx2_nofma-test_quartic_batch.gcno \
              tests/cov_batch_cmplx_avx2-test_quartic_batch_cmplx.gcno \
              tests/cov_batch_warm_avx2-test_quartic_batch_warm.gcno
  COV_BATCH_AVX2_FLAGS = -march=native $(if $(filter 1,$(HAS_OPENMP)),-fopenmp,)
else ifeq ($(HAS_OPENMP),1)
  COV_GCNO += tests/cov_batch_omp-test_quartic_batch.gcno \
              tests/cov_batch_cmplx_omp-test_quartic_batch_cmplx.gcno \
              tests/cov_batch_warm_omp-test_quartic_batch_warm.gcno
endif

tests/test_quartic_real: tests/test_quartic_real.cpp $(TEST_DEPS)
	$(CXX) $(ALL_CXXFLAGS) -o $@ $<

tests/test_quartic_cmplx: tests/test_quartic_cmplx.cpp $(TEST_DEPS)
	$(CXX) $(ALL_CXXFLAGS) -o $@ $<

tests/test_pvector: tests/test_pvector.cpp $(TEST_DEPS)
	$(CXX) $(ALL_CXXFLAGS) -o $@ $<

tests/test_fast_math_kernels: tests/test_fast_math_kernels.cpp $(TEST_DEPS)
	$(CXX) $(ALL_CXXFLAGS) -o $@ $<

tests/test_quartic_batch: tests/test_quartic_batch.cpp $(TEST_DEPS)
	$(CXX) $(ALL_CXXFLAGS) -o $@ $<

tests/test_quartic_batch_omp: tests/test_quartic_batch.cpp $(TEST_DEPS)
	$(CXX) $(ALL_CXXFLAGS) -fopenmp -o $@ $<

tests/test_quartic_batch_cmplx: tests/test_quartic_batch_cmplx.cpp $(TEST_DEPS)
	$(CXX) $(ALL_CXXFLAGS) -o $@ $<

tests/test_quartic_batch_cmplx_omp: tests/test_quartic_batch_cmplx.cpp $(TEST_DEPS)
	$(CXX) $(ALL_CXXFLAGS) -fopenmp -o $@ $<

tests/test_quartic_batch_warm: tests/test_quartic_batch_warm.cpp $(TEST_DEPS)
	$(CXX) $(ALL_CXXFLAGS) -o $@ $<

tests/test_quartic_batch_warm_omp: tests/test_quartic_batch_warm.cpp $(TEST_DEPS)
	$(CXX) $(ALL_CXXFLAGS) -fopenmp -o $@ $<

tests/test_quartic_warm: tests/test_quartic_warm.cpp $(TEST_DEPS)
	$(CXX) $(ALL_CXXFLAGS) -o $@ $<

tests/test_quartic_real_fastmath: tests/test_quartic_real.cpp $(TEST_DEPS)
	$(CXX) $(ALL_CXXFLAGS) -DFAST_MATH -o $@ $<

tests/test_headers_odr: tests/test_odr_a.cpp tests/test_odr_b.cpp $(HEADERS)
	$(CXX) $(ALL_CXXFLAGS) -o $@ tests/test_odr_a.cpp tests/test_odr_b.cpp

tests/bench_regression: tests/bench_regression.cpp $(HEADERS)
	$(CXX) $(ALL_CXXFLAGS) -o $@ $<

test: $(TEST_BINS)
	./tests/test_quartic_real
	./tests/test_quartic_cmplx
	./tests/test_pvector
	./tests/test_fast_math_kernels
	./tests/test_quartic_batch
	./tests/test_quartic_batch_cmplx
	./tests/test_quartic_batch_warm
	./tests/test_quartic_warm
	./tests/test_headers_odr
ifeq ($(HAS_OPENMP),1)
	./tests/test_quartic_batch_omp
	./tests/test_quartic_batch_cmplx_omp
	./tests/test_quartic_batch_warm_omp
endif

test_headers: tests/test_headers_odr
	for h in $(HEADERS); do \
	  $(CXX) $(ALL_CXXFLAGS) -x c++ -fsyntax-only $$h || exit 1; \
	done
	./tests/test_headers_odr

test_werror:
	$(MAKE) CXX="$(CXX)" EXTRA_CXXFLAGS="$(EXTRA_CXXFLAGS) -Wall -Wextra -Werror" quartic test test_fastmath test_headers

test_omp: tests/test_quartic_batch_omp tests/test_quartic_batch_cmplx_omp tests/test_quartic_batch_warm_omp
	./tests/test_quartic_batch_omp
	./tests/test_quartic_batch_cmplx_omp
	./tests/test_quartic_batch_warm_omp

test_fastmath: tests/test_quartic_real_fastmath
	./tests/test_quartic_real_fastmath

bench: tests/bench_regression
	./tests/bench_regression

coverage: $(TEST_DEPS) tests/test_quartic_real.cpp tests/test_quartic_cmplx.cpp tests/test_pvector.cpp tests/test_fast_math_kernels.cpp tests/test_quartic_batch.cpp tests/test_quartic_batch_cmplx.cpp tests/test_quartic_batch_warm.cpp tests/test_quartic_warm.cpp
	rm -f *.gcda *.gcno *.gcov tests/*.gcda tests/*.gcno tests/*.gcov
	$(CXX) $(COV_FLAGS) -o tests/cov_real tests/test_quartic_real.cpp
	$(CXX) $(COV_FLAGS) -DFAST_MATH -o tests/cov_real_fm tests/test_quartic_real.cpp
	$(CXX) $(COV_FLAGS) -o tests/cov_cmplx tests/test_quartic_cmplx.cpp
	$(CXX) $(COV_FLAGS) -o tests/cov_pvec tests/test_pvector.cpp
	$(CXX) $(COV_FLAGS) -o tests/cov_fast_math tests/test_fast_math_kernels.cpp
	$(CXX) $(COV_FLAGS) -o tests/cov_batch tests/test_quartic_batch.cpp
	$(CXX) $(COV_FLAGS) -o tests/cov_batch_cmplx tests/test_quartic_batch_cmplx.cpp
	$(CXX) $(COV_FLAGS) -o tests/cov_batch_warm tests/test_quartic_batch_warm.cpp
	$(CXX) $(COV_FLAGS) -o tests/cov_warm tests/test_quartic_warm.cpp
	./tests/cov_real
	./tests/cov_real_fm
	./tests/cov_cmplx
	./tests/cov_pvec
	./tests/cov_fast_math
	./tests/cov_batch
	./tests/cov_batch_cmplx
	./tests/cov_batch_warm
	./tests/cov_warm
ifeq ($(HAS_NATIVE_FMA),1)
	$(CXX) $(COV_FLAGS) -march=native -o tests/cov_fast_math_nat tests/test_fast_math_kernels.cpp
	./tests/cov_fast_math_nat
endif
ifeq ($(HAS_NATIVE_AVX2),1)
	$(CXX) $(COV_FLAGS) $(COV_BATCH_AVX2_FLAGS) -o tests/cov_batch_avx2 tests/test_quartic_batch.cpp
	$(CXX) $(COV_FLAGS) $(COV_BATCH_AVX2_FLAGS) -o tests/cov_batch_cmplx_avx2 tests/test_quartic_batch_cmplx.cpp
	$(CXX) $(COV_FLAGS) $(COV_BATCH_AVX2_FLAGS) -o tests/cov_batch_warm_avx2 tests/test_quartic_batch_warm.cpp
	./tests/cov_batch_avx2
ifeq ($(HAS_OPENMP),1)
	OMP_NUM_THREADS=1 ./tests/cov_batch_avx2 batch_omp_contracts_and_multichunk_correctness
endif
	./tests/cov_batch_cmplx_avx2
	./tests/cov_batch_warm_avx2
	$(CXX) $(COV_FLAGS) -mavx2 -mno-fma -o tests/cov_batch_avx2_nofma tests/test_quartic_batch.cpp
	./tests/cov_batch_avx2_nofma batch_table1_24_packed_and_mixed_lanes
	./tests/cov_batch_avx2_nofma batch_edge_cases_and_case2_simd
	./tests/cov_batch_avx2_nofma batch_real_double_contracts_sizes_and_edge_cases
	./tests/cov_batch_avx2_nofma batch_float_math_contracts_sizes_and_edge_cases
else ifeq ($(HAS_OPENMP),1)
	$(CXX) $(COV_FLAGS) -fopenmp -o tests/cov_batch_omp tests/test_quartic_batch.cpp
	$(CXX) $(COV_FLAGS) -fopenmp -o tests/cov_batch_cmplx_omp tests/test_quartic_batch_cmplx.cpp
	$(CXX) $(COV_FLAGS) -fopenmp -o tests/cov_batch_warm_omp tests/test_quartic_batch_warm.cpp
	./tests/cov_batch_omp
	OMP_NUM_THREADS=1 ./tests/cov_batch_omp batch_omp_contracts_and_multichunk_correctness
	./tests/cov_batch_cmplx_omp
	./tests/cov_batch_warm_omp
endif
	@if command -v python3 >/dev/null 2>&1; then \
	  python3 scripts/coverage_report.py --gcov "$(GCOV)" $(COV_GCNO); \
	elif command -v python >/dev/null 2>&1; then \
	  python scripts/coverage_report.py --gcov "$(GCOV)" $(COV_GCNO); \
	else \
	  $(GCOV) -b -c $(COV_GCNO); \
	fi

clean:
	rm -f quartic quartic_mp quartic_cmplx accuracytest statanalysis *.o $(BREWINST) \
	      $(TEST_BINS) tests/test_quartic_batch_omp tests/test_quartic_batch_cmplx_omp tests/test_quartic_batch_warm_omp tests/test_quartic_real_fastmath tests/test_headers_odr tests/bench_regression tests/cov_* \
	      *.exe tests/*.exe *.gcda *.gcno *.gcov tests/*.gcda tests/*.gcno tests/*.gcov coverage.info coverage_summary.md \
	      python/quarticpp/_quarticpp.dll python/quarticpp/_quarticpp.so python/quarticpp/_quarticpp.dylib

python_lib: $(HEADERS) python/quarticpp_capi.h python/quarticpp_capi.cpp python/build_lib.py
	$(PYTHON) python/build_lib.py

python_test: python_lib
	$(PYTHON) -m pytest -v python/tests/test_quarticpp.py

.PHONY: all test test_fastmath test_omp test_headers test_werror bench coverage clean python_lib python_test
