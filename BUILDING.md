# How to build Prividema-fhe

## Requirements

- CMake version 3.21
- A C17 compiler and a C++ compiler (spqlios-arithmetic contains C++). The unit tests need nothing else: their small test harness is part of the repository (`tests/harness/`).
- For Windows users, also make sure that [Cryptography API: Next Generation](https://learn.microsoft.com/en-us/windows/win32/seccng/cng-portal) is installed, as it is required for the random number generator.

- [spqlios-arithmetic](https://github.com/tfhe/spqlios-arithmetic) is bundled as a submodule in `backends/spqlios-arithmetic`. One should:
  - Either have cloned this repository recursively with `git clone --recurse-submodules`
  - or run `git submodule update --init --recursive` at least once after cloning it

## Project layout

- `include/pvda/`: the public headers, one folder per module (`common`, `types`, `adapter`, `poly`, `glwe`, `ggsw`, `heint`, `hefp`, `hebits`), included as `pvda/<module>/<header>.h`, and `pvda/pvda.h`, which includes them all.
- `src/`: the sources, private headers and internal headers of those modules, one folder per module.
- `backends/`: the computation backends themselves (for now [spqlios-arithmetic](https://github.com/tfhe/spqlios-arithmetic)), used only by `src/adapter/impls/`.
- `tests/`: the unit tests, one folder per module, with the test harness (`tests/harness/`) and shared helpers (`tests/utils/`).
- `tools/`: the formatting script and the project rules checker.

## Using the library in a CMake project

Install the library, then import it with `find_package`:

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
cmake --install build --prefix <prefix>
```

```cmake
find_package(pvda REQUIRED)  # with <prefix> in CMAKE_PREFIX_PATH
target_link_libraries(my_target PRIVATE pvda::pvda)
```

A single header gives the whole public API, in C and in C++:

```c
#include <pvda/pvda.h>
```

Each module's header can also be included on its own, for example `pvda/glwe/glwe.h`. `libpvda` contains spqlios-arithmetic. Its other dependencies (the math library, and OpenSSL with `PVDA_OPENSSL_BACKEND`) are linked by the CMake target. The repository can also be added to a project with `add_subdirectory`, which gives the same `pvda::pvda` target and by default does not build the tests and examples.

## To compile and run

An example of how to build the library and run the tests:

```bash
cmake -S . -B build -DPVDA_BUILD_TESTS=ON;
cmake --build build;
ctest --test-dir build --output-on-failure
```

### CMake options

The build type defaults to `Debug`. Pass `-DCMAKE_BUILD_TYPE=Release` for an optimized build. The library's code is compiled as strict ISO C17.

ON/OFF options:

- `BUILD_SHARED_LIBS`: Builds `libpvda` as a shared library, which exports only the public functions.
- `PVDA_INSTALL`: Adds the library, its headers and its CMake package to the install target.
- `PVDA_BUILD_TESTS`: Build the test files.
- `PVDA_ENABLE_ASAN` : Builds everything with AddressSanitizer. Leak detection (`ASAN_OPTIONS=detect_leaks=1`) depends on the toolchain: Apple's clang does not support it, upstream LLVM does.
- `PVDA_ENABLE_UBSAN`: Builds the library's code with UndefinedBehaviorSanitizer.
- `PVDA_WARNINGS_AS_ERRORS`: Turns warnings in the library's code into errors.
- `PVDA_BUILD_DOCS` : Build the Documentation.
- `PVDA_BUILD_EXAMPLES`: Build the example executables
- `PVDA_BUILD_BENCHMARKS`: Build the benchmarks (requires C++ compiler)
- `PVDA_BUILD_NATIVE`: Enables -march=native optimisations, makes output NON-portable
- `PVDA_PROFILING_OPTIONS`: Adds debugging options and info even in Release builds, intended for profiling traces

### Running the tests

```bash
ctest --test-dir build --output-on-failure -j 8
```

Each test is its own CTest entry, named `<runner>/<suite>/<test>`: `ctest -R test_glwe/` runs one module, `ctest -L test_ggsw` the same by label. A runner can also be called directly:

```bash
build/tests/glwe/test_glwe --list
build/tests/glwe/test_glwe --filter 'glwe_arith/*'
```

Tests that draw random inputs print the seed of the run, and a failure prints the options that replay it (`--seed 0x... --filter suite/test`), after `PVDA_TEST_BACKEND` if it is set. `PVDA_TEST_SEED` sets the seed through the environment.

The suites of every module above `common` also run, as `<runner>/remote/<suite>`, on a backend whose memory the host cannot access. `PVDA_TEST_BACKEND=remote` selects this backend for a runner called directly, and `ctest -LE remote` leaves these runs out.

### Checks run by CI

- `tools/format.sh --check`: formatting, with clang-format 23 (`tools/format.sh` reformats).
- `tools/rules/check_rules.py`: naming, portability, layering, public API and test rules. Known violations are listed in `tools/rules/baseline.txt`, which may only shrink. It also runs as the `rules` CTest test.
- Builds with `-DPVDA_WARNINGS_AS_ERRORS=ON`, and a test run with `-DPVDA_ENABLE_ASAN=ON -DPVDA_ENABLE_UBSAN=ON`.
