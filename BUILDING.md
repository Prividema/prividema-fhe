# How to build Prividema-fhe

## Requirements

- CMake version 3.21
- A C17 compiler and a C++ compiler (spqlios-arithmetic contains C++). The unit tests need nothing else: their small test harness is part of the repository (`tests/harness/`).
- For Windows users, also make sure that [Cryptography API: Next Generation](https://learn.microsoft.com/en-us/windows/win32/seccng/cng-portal) is installed, as it is required for the random number generator.

- [spqlios-arithmetic](https://github.com/tfhe/spqlios-arithmetic) is bundled as a submodule in `backends/spqlios-arithmetic`. One should:
  - Either have cloned this repository recursively with `git clone --recurse-submodules`
  - or run `git submodule update --init --recursive` at least once after cloning it

## Project layout

- `pvda/`: the prividema library itself (`common`, `core` and `schemes`), with its `include` and `src`. The data types owned by prividema (polynomials and opaque `BE_*` backend handles) are in `pvda/include/types/pvda_types.h`.
- `adapter/`: the links between prividema and the backends, with its `include` and `src`. It converts prividema data into backend input data, casts the `BE_*` handles to the true backend types, and dispatches every call to the selected backend.
- `backends/`: the computation backends themselves (for now [spqlios-arithmetic](https://github.com/tfhe/spqlios-arithmetic)).
- `tests/`: the unit tests, one folder per module, with the test harness (`tests/harness/`) and shared helpers (`tests/utils/`).
- `tools/`: the formatting script and the project rules checker.

## To compile and run

An example of how to build the library and run the tests:

```bash
cmake -S . -B build -DBUILD_TESTS=ON;
cmake --build build;
ctest --test-dir build --output-on-failure
```

### CMake options

The build type defaults to `Debug`. Pass `-DCMAKE_BUILD_TYPE=Release` for an optimized build (with link-time optimization when the compiler supports it). The library's code is compiled as strict ISO C17.

ON/OFF options:

- `BUILD_TESTS`: Build the test files.
- `ENABLE_ASAN` : Builds everything with AddressSanitizer. Leak detection (`ASAN_OPTIONS=detect_leaks=1`) depends on the toolchain: Apple's clang does not support it, upstream LLVM does.
- `ENABLE_UBSAN`: Builds the library's code with UndefinedBehaviorSanitizer.
- `PVDA_WARNINGS_AS_ERRORS`: Turns warnings in the library's code into errors.
- `BUILD_DOCS` : Build the Documentation.
- `BUILD_EXAMPLES`: Build the example executables
- `BUILD_BENCHMARKS`: Build the benchmarks (requires C++ compiler)
- `BUILD_NATIVE`: Enables -march=native optimisations, makes output NON-portable
- `PROFILING_OPTIONS`: Adds debugging options and info even in Release builds, intended for profiling traces

### Running the tests

```bash
ctest --test-dir build --output-on-failure -j 8
```

Each test is its own CTest entry, named `<runner>/<suite>/<test>`: `ctest -R test_glwe/` runs one module, `ctest -L test_ggsw` the same by label. A runner can also be called directly:

```bash
build/tests/glwe/test_glwe --list
build/tests/glwe/test_glwe --filter 'glwe_arith/*'
```

Tests that draw random inputs print the seed of the run, and a failure prints the exact command that replays it (`--seed 0x... --filter suite/test`). `PVDA_TEST_SEED` sets the seed through the environment.

### Checks run by CI

- `tools/format.sh --check`: formatting, with clang-format 23 (`tools/format.sh` reformats).
- `tools/rules/check_rules.py`: naming, portability and layering rules. Known violations are listed in `tools/rules/baseline.txt`, which may only shrink. It also runs as the `rules` CTest test.
- Builds with `-DPVDA_WARNINGS_AS_ERRORS=ON`, and a test run with `-DENABLE_ASAN=ON -DENABLE_UBSAN=ON`.
