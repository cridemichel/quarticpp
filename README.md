# quarticpp

**[ For a generic polynomial solver which includes also this class please see https://github.com/cridemichel/polypp ]**

The C++ class *quartic.hpp* provides a very accurate and very efficient quartic solver based on the paper 
ACM Transactions on Mathematical Software May 2020 Article No.: 20 https://doi.org/10.1145/3386241.
With this class you can solve both real and complex quartics in double or multiple precision (see below).
In addition to headers you will find some .cpp files with examples on how to use this class.
Multiprecision is implemented through boost multiprecision libraries (https://www.boost.org/doc/libs/1_73_0/libs/multiprecision/doc/html/index.html) and you need to have both boost and gmp (https://gmplib.org/) installed.
Boost and gmp are conveniently provided by *boost* and *gmp* homebrew packages (https://brew.sh/). 
Note that homebrew not only supports Mac OSX but also Linux and Windows (see https://docs.brew.sh/Homebrew-on-Linux).
To build the sources you need a c++ compiler which complies with *c++17*. It is strongly recommended to install g++ from homebrew. The package is called gcc and it will provide the g++ executable.

The class itself can be used without boost and gmp and it does not require gcc from homebrew. 
This means that the *quartic* example can be straightforwardly compiled by the command:
```shell
make quartic
```
without installing anything else.

Instead, by issuing the command:

```bash
make all
```

you obtain the following executables:

**quartic**: example of usage of quartic.hpp class for solving quartic equations

**quartic_mp**:  example of usage of quartic.hpp to solve quartic in multiple precision (using boost)

**quartic_cmplx**: solution of a complex quartic

**statanalysis**: it performs the statistical analyses shown in Figs. 2-4 of the ACM paper. 
The syntax is the following (where '>' is the shell prompt string):

```bash
> statanalysis <trials> <output> <sample> <solver>
```

where:

*trials*: it is the number of roots (samples A-E) or coefficients (sample F) to generate

*output*: every <output> trials save the the probability distribution function P(eps_rel) 
	in the file named P_of_eps_rel-XXX.dat and the cumulative distribution function F(eps_rel) 
	in the file named F_of_eps_rel-XXX.dat, where XXX can be dbl (for double precision) or mp (for multiprecision)   

*sample*: it is an integer between 0 and 5 which specifies the sample to generate 
	according to Table 4 with 0={sample A}, 1={sample B}, 2={sample C}, 3={sample D}, 4={sample E} and
	5={sample F}

*solver*: it is 0 or 1 which specifies the precision to use  
	for the analysis, where 0=dbl (double) and 1=mp (multiprecision),
	(-1 perform both tests)

**accuracytest**: It performs the accuracy tests shown in Table 1 of the ACM paper.
The syntax is (where '>' is the shell prompt string):

```bash
> accuracytest <case>
```

where 
*case* is an integer between 1 and 24, which corresponds to the 24
cases shown in Table 1 of the ACM paper.

## Headers & Choosing an Entry Point

All headers are header-only C++17 with zero external dependencies for `float`/`double`/`long double`. See [docs/ENTRY_POINTS.md](docs/ENTRY_POINTS.md) for the full decision matrix, copy-paste examples, and verified benchmarks.

| Header / Module | Primary Entry Point(s) | Best For |
|---|---|---|
| `quartic.hpp` | `solve_monic`, `solve_monic_real`, `quartic<T>::find_roots`, `find_real_roots` | General scalar real/complex quartics, real-roots-only fast path, and Boost/MPFR multiprecision |
| `quartic_warm.hpp` | `solve_monic_warm`, `try_solve_monic_warm`, `solve_monic_real_warm`, `QuarticFactorHint` | Serial continuation loops (`N = 1`: ODE/DAE, EDMD, robotics IK, tracking) and hybrid miss-batching |
| `quartic_batch.hpp` | `solve_batch_double`, `solve_batch_real_double`, `solve_batch_float` | SoA CPU SIMD batches (4-wide FP64 / 8-wide FP32 AVX2+FMA with portable scalar fallback) |
| `quartic_batch_cmplx.hpp` | `solve_batch_cmplx_double` | 4-wide AVX2+FMA complex-coefficient FP64 SoA batch solver (portable scalar fallback) |
| `quartic_batch_warm.hpp` | `QuarticBatchWarmHintsDouble`, `solve_batch_warm_double`, `try_solve_batch_warm_double` | 4-wide AVX2+FMA vectorized SoA warm-start batch solver for coupled continuation sweeps |
| `quartic_batch_omp.hpp` | `solve_batch_{double,real_double,float,cmplx_double}_omp`, `[try_]solve_batch_warm_double_omp` | Opt-in multi-core OpenMP CPU batches (`-fopenmp`) for real, complex, and warm-start batches |
| `pvector.hpp` | `pvector<T, N>` | Fixed-size / dynamic vector container used by `quartic<T>` |
| [`python/quarticpp/`](python/README.md) | `solve_batch`, `solve_batch_real`, `solve_batch_cmplx`, `solve_batch_warm`, `try_solve_batch_warm`, `solve_poly`, `WarmHints` | Zero-copy Python/NumPy bindings over a standalone C ABI shared library (`ctypes`) |

## Testing & Coverage

The standalone C++17 test, benchmark, and coverage targets do not require Homebrew, Boost, or GMP:

```bash
make test           # Run all unit, contract, stability, warm-start, batch, ODR, and (if supported) OpenMP tests
make test_fastmath  # Run real solver tests with -DFAST_MATH
make test_omp       # Run OpenMP parallel batch tests (-fopenmp)
make test_headers   # Verify standalone self-containment and multi-TU ODR linkage for all headers
make test_werror    # Run quartic, test, test_fastmath, and test_headers with -Wall -Wextra -Werror
make bench          # Run the scalar regression benchmark
make coverage       # Build & run instrumented tests and print deduplicated per-header coverage
make python_lib     # Build the standalone Python/NumPy C ABI shared library
make python_test    # Build the shared library and run the pytest suite (43 tests)
```

You can override the compiler or append strict flags directly:

```bash
make CXX=clang++ EXTRA_CXXFLAGS="-Wall -Wextra -Werror" test test_fastmath test_headers
```

## Optional CMake Header-Only Integration

An optional `CMakeLists.txt` exports the zero-dependency `quarticpp::quarticpp` C++17 `INTERFACE` target (and an optional `quarticpp::omp` companion target when OpenMP is available).

**Via `FetchContent` or `add_subdirectory`:**

```cmake
include(FetchContent)
FetchContent_Declare(quarticpp
  GIT_REPOSITORY https://github.com/cridemichel/quarticpp.git
  GIT_TAG master
)
FetchContent_MakeAvailable(quarticpp)
target_link_libraries(your_target PRIVATE quarticpp::quarticpp)
```

**Install & consume via `find_package`:**

```bash
cmake -B build -DCMAKE_BUILD_TYPE=Release -DQUARTICPP_BUILD_TESTS=ON
cmake --build build --parallel
ctest --test-dir build --output-on-failure
cmake --install build --prefix /usr/local
```

```cmake
find_package(quarticpp CONFIG REQUIRED)
target_link_libraries(your_target PRIVATE quarticpp::quarticpp)
```

## Licensing (Dual License)

**Copyright © 2026 Cristiano De Michele**

`quarticpp` is dual-licensed:

1. **Open Source / Academic (`GPL-3.0-only`):** Free to use, study, modify, and redistribute under the **GNU General Public License v3.0** — see [LICENSE](LICENSE).
2. **Commercial License (`LicenseRef-quarticpp-Commercial`):** Required to embed or distribute `quarticpp` in proprietary / closed-source software without GPL-3.0 copyleft obligations — see [LICENSE-COMMERCIAL.md](LICENSE-COMMERCIAL.md):
   - **Small Business (< \$1M USD annual gross revenue):** **\$10 USD** one-time commercial license.
   - **Enterprise (≥ \$1M USD annual gross revenue):** Custom commercial license.

To request a commercial license, contact **cristiano.demichele@uniroma1.it** (see [LICENSE-COMMERCIAL.md](LICENSE-COMMERCIAL.md) for the short registration template).

## Contributing & CLA

Contributions are welcome! Because `quarticpp` is dual-licensed, all contributors must agree to the **Contributor License Agreement** in [CLA.md](CLA.md) before a pull request can be merged. See [CONTRIBUTING.md](CONTRIBUTING.md) for development, testing, and PR guidelines.

## Citing

If you use `quarticpp` in your research, please give proper attribution by citing the following publication (also available in [CITATION.cff](CITATION.cff)):

- A.G. Orellana and C. De Michele, Algorithm 1010: Boosting Efficiency in Solving Quartic Equations with No Compromise in Accuracy,
*ACM Trans. Math. Softw.* **46**, 20:1-20:28 (2020) https://doi.org/10.1145/3386241


  
