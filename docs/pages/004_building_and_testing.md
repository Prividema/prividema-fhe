
# Building the library {#building_lib}

## Requirements

- CMake version 3.21
- [Criterion](https://github.com/Snaipe/Criterion) optionally to run the unit tests. In this case make sure that pkg-config is also installed for portability between different OS.
- [spqlios-arithmetic](https://github.com/tfhe/spqlios-arithmetic) is bundled as a submodule in `backends/spqlios-arithmetic`. One should:
  - Either have cloned this repository recursively with `git clone --recurse-submodules`
  - or run `git submodule update --init --recursive` at least once

## Project layout

- `pvda/`: the prividema library itself (`common`, `core` and `schemes`), with its `include`, `src` and `tests`.
  The data types owned by prividema (polynomials and opaque `BE_*` backend handles) are in `pvda/include/types/pvda_types.h`.
- `adapter/`: the links between prividema and the backends, with its `include`, `src` and `tests`.
  It converts prividema data into backend input data, casts the `BE_*` handles to the true backend types,
  and dispatches every call to the selected backend.
- `backends/`: the computation backends themselves (for now [spqlios-arithmetic](https://github.com/tfhe/spqlios-arithmetic)).

## To compile and run

An example of how to build the library and run the tests:

```bash
cmake -S . -B build -DBUILD_TESTS=ON;
cmake --build build;
ctest --test-dir build --output-on-failure
```

### CMake options

The build type defaults to `Debug`; pass `-DCMAKE_BUILD_TYPE=Release` for an optimized build (with link-time optimization when the compiler supports it). Our code is compiled as strict ISO C17.

ON/OFF options:

- `BUILD_TESTS`: Build the test files.
- `ENABLE_ASAN` : Builds everything with AddressSanitizer.
- `BUILD_DOCS` : Build the Documentation.
- `BUILD_EXAMPLES`: Build the example executables (TODO)
- `BUILD_BENCHMARKS`: Build the benchmarks (requires C++ compiler)
- `BUILD_NATIVE`: Enables -march=native optimisations, makes output NON-portable
- `PROFILING_OPTIONS`: Adds debugging options and info even in Release builds, intended for profiling traces

### Building the tests {#build_tests}

> [!WARNING]
> Current Criterion versions have a bug that has tests disappear in Release builds.
> See [Issue #43](https://github.com/Prividema/prividema-fhe/issues/43) and upstream [Criterion #590](https://github.com/Snaipe/Criterion/issues/590).
> [Criterion #588](https://github.com/Snaipe/Criterion/pull/588) is a fix PR
> that was filed some months before we encountered this issue, but to this day (2026-04-20) it has not been merged.
> You should either manually apply the patch in the PR to your Criterion installation (recommended if you plan on developing the library),
> or, failing that, run tests only on builds compiled in CMake Debug build type
> (use -DCMAKE_BUILD_TYPE=Debug when invoking CMake for configuration).

#### Criterion installation instructions

##### UBUNTU USERS

 1. Install Meson (required for building Criterion):

        sudo apt install meson
 1. Clone and build Criterion (optional if you want latest version):

        git clone <https://github.com/Snaipe/Criterion.git>
        cd Criterion/
        mkdir build
        meson setup build
        sudo meson install -C build

 Notes:

- Linking math library (-lm) may be required on Linux

##### MAC USERS

 1. Install Criterion using Homebrew (recommended):

        brew install criterion
 2. Ensure Meson is installed (required by Criterion):

        brew install meson
 3. Optional: build from source

        git clone <https://github.com/Snaipe/Criterion.git>
        cd Criterion/
        mkdir build
        meson setup build
        meson install -C build

#### Running the tests

It might be helpful to know that

```bash
ctest
```

Inside the build directory will automatically run all tests.
Make sure that you have abided by the above warning, as ctest will not by default
tell you how many tests have been run in each file.
If the aforementioned bug has not been patched/worked around, or for any other reasons some tests are not being run, you might not notice if using ctest to automatically run the tests.

### Building the Documentation

Follow the steps described above to build the library, having set the `BUILD_DOCS` option to `ON` (`cmake -DBUILD_DOCS=ON`).
The documentation will be available at `build/docs/html` for the html version (start at `index.html`).
There will also be a LaTeX/pdf version available at `build/docs/latex`. You will need to have a working LaTeX distribution
for it to generate a pdf.
Then, inside said folder, you can run `make` and the pdf will be generated and output to file `refman.tex`.
