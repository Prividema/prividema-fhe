# Development guidelines

Rules for code in this repository. Tools check them where possible (see [Checks](#checks)). Known violations are listed in `tools/rules/baseline.txt`, and new code follows the rules.

## Scope

A portable C17 library of lattice FHE primitives using **bivariate (base-2^K limb) representations**:

- a reusable **core**: GLWE and GGSW ciphertexts and their operations (gadget products, key switching, automorphisms, trace)
- **schemes** built as thin layers on the core: `heint` (BFV-like), `hefp` (CKKS-like), `hebits` (TFHE-like)
- transform-domain arithmetic delegated to a **backend** (spqlios-arithmetic, FFT64)

Base-2^K limbs are the only coefficient representation. A new backend is added as a new implementation behind the adapter, without changes outside it.

## Layers

Each layer includes only its own headers and those of the layers below it.

```
schemes/   heint, hefp, hebits               encoders and scheme-level operations
core/      glwe, ggsw, gadget, keys          ciphertexts and their operations
poly/      polynomial operations             conversions, decomposition, sampling
adapter/   backend interface + impls/        coefficient memory, transform-domain arithmetic, RNG
types/     polynomial types                  plain data types shared by the adapter and the library
common/    compat, status, logging, math utilities
---
backends/  spqlios-arithmetic                third-party, used only by src/adapter/impls/
```

- Polynomial *types* sit below the adapter because its interface uses them. Polynomial *operations* sit above it because they call it.
- A private header (`*_private.h`, or anything under `src/adapter/impls/`) is used only within its layer and by that layer's tests.
- An internal header (`*_internal.h`) declares the `pvdai_` functions that a layer provides to the layers above it. It is not part of the public API.
- Third-party headers are included only in `src/adapter/impls/`, OS headers only in `compat` (see [Portability](#portability)).
- Schemes include only the public headers of the layers below, and the internal headers of `common`.
- A new module is a new folder at the lowest layer it fits, depending only on layers below, and listed with its layer in `tools/rules/check_rules.py`.

## Organization

- A layer holds one or more modules (`core` holds `glwe` and `ggsw`). One module per folder. Public headers go in `include/pvda/<module>/` and are included as `pvda/<module>/<object>.h`. Sources, private headers and internal headers go in `src/<module>/`, and internal headers are included as `<module>/<name>_internal.h`.
- The public API is backend construction and configuration, the opaque types, polynomials, core and schemes. The adapter's arithmetic functions are internal (`pvdai_`).
- One object per public header: its type, constructors, and operations on it. An operation between two objects goes with the object it produces.
- Public headers are self-contained, have an include guard `PVDA_<PATH>_H`, wrap their declarations in `extern "C"` for C++, and declare nothing that is not public API.
- Every public function is marked `PVDA_API`. The shared library exports nothing else. `pvda/pvda.h` includes every public header, for the users of the library: its own sources include the headers they need.
- All modules are compiled into one library, `pvda`. A new source file is added to `src/CMakeLists.txt`.
- Everything not used outside its file is `static`.
- Tests mirror the modules: `tests/<module>/`, one test program per module (see [Tests](#tests)).

## Naming

Every public identifier follows one pattern, built from the words listed in `tools/rules/vocabulary.txt` (objects, domains, verbs, qualifiers). A name using an unlisted word fails the check.

| Kind | Pattern | Examples |
|---|---|---|
| Function | `pvda_<object>[_<domain>]_<verb>[_<qualifier>]` | `pvda_glwe_add`, `pvda_glwe_dft_add`, `pvda_glwe_encrypt` |
| Conversion | `pvda_<object>_<from>_to_<to>` | `pvda_glwe_coef_to_dft`, `pvda_biv_to_tnx` |
| Constructor, destructor | `pvda_<object>[_<domain>]_new`, `_free` | `pvda_glwe_new`, `pvda_ggsw_prep_free` |
| Accessor, including to a view of a part | `pvda_<object>[_<domain>]_get_<part>` | `pvda_glwe_get_poly`, `pvda_ggsw_get_row` |
| Type | `Pvda<Object>[<Domain>]` | `PvdaGlwe`, `PvdaGlweDft`, `PvdaGlweParams` |
| Struct tag | `pvda_<object>[_<domain>]` | `struct pvda_glwe` |
| Enum type, constants | `Pvda<Name>`, `PVDA_<NAME>_<VALUE>` | `PvdaStatus`, `PVDA_STATUS_OK` |
| Macro | `PVDA_<UPPER_SNAKE>` | `PVDA_SEED_BYTES` |
| Include guard | `PVDA_<PATH>_H` | `PVDA_GLWE_GLWE_H` |
| Public header | `include/pvda/<module>/<object>.h` | `include/pvda/glwe/glwe.h` |
| Internal, shared across files | `pvdai_…`, same grammar, internal or private header, hidden visibility | `pvdai_biv_decompose` |
| `static` function | free `snake_case` | |

- Domains: `coef` (the default, omitted except in conversions), `dft`, `prep`.
- Every global symbol of the library's own objects starts with `pvda_` or `pvdai_`. The static library also contains the symbols of spqlios-arithmetic.

## API shape

- Argument order: `(backend, [rng], outputs..., inputs..., options...)`, where options are flags, sizes and other non-object values.
- Every input is `const`. `const` is never cast away.
- **Aliasing**: an output may be exactly the same object as an input (same pointer, same layout): `pvda_glwe_add(be, x, x, y)` computes `x += y`. Partial overlap, such as two views with different strides over one buffer, is undefined. A function that cannot support aliasing documents it (`@pre res != a`).
- No `_inplace` twin of a function that already allows aliasing. `_inplace` names a unary form with no separate output. `_acc` names an accumulating form, `res += f(...)`.
- One function per operation. The representation (coefficient, DFT, prepared) comes from the argument types, not from variants of the name.
- No overloading: no `_Generic` dispatch in the public API. The type is spelled in the function name.
- Parameter sets are immutable values, copied into the objects built from them. State that changes during use (for example the number of limbs in use) lives in the object. Large precomputed data lives in the backend or a context and is referenced, not copied.
- A scheme attaches its own metadata (a scale, a level) by composition, a struct containing the core object, not by adding fields to core types.

## Memory

- The caller owns every object it creates with `_new` and frees it with the matching `_free`. `_free` accepts `NULL`.
- A view borrows memory from another object, has its own type, and is never freed. It must not outlive the object it views.
- An object never keeps a pointer to an argument after the call returns, unless its documentation says it borrows it.
- A backend is freed after every object it allocated.
- A public function allocates its temporaries itself, through the backend for coefficient and transform-domain memory, so that reusing memory is up to the backend. Inside the library, the adapter functions that need a buffer also accept a `PvdaScratch*` (`common/scratch_internal.h`), with `NULL` meaning that they allocate it.
- Aligned memory goes through the aligned allocation functions of `compat`.
- Error handling in a function that allocates uses a single `cleanup:` label. Every pointer released there is initialized to `NULL` before the first jump to it.
- Secret material (secret keys, their prepared forms, noise, temporaries derived from them) is wiped before it is freed: polynomials and backend memory with their `_free_secure` functions, other memory with the secure-zero function of `compat`.
- No global mutable state, except the log callback (`pvda/common/log.h`).

## Errors

- A function that can fail returns an `int` that holds a `PvdaStatus`: `PVDA_STATUS_OK` (0) or a negative code (`PVDA_STATUS_ALLOC`, `_INVALID_ARGUMENT`, `_SIZE_MISMATCH`, `_BACKEND`, `_RNG`). A caller that cannot handle a failure returns the callee's status unchanged.
- A constructor returns `NULL` on failure. A function that cannot fail returns `void` or a value.
- On failure, outputs are left in an unspecified but freeable state, and nothing leaks.
- `assert` is only for programmer errors that the public API cannot produce.
- The library never calls `abort` or `exit`, and prints nothing unless a log callback is installed (`pvda_log_set_callback`).
- Inside the library, `PVDA_TRY`, `PVDA_TRY_ALLOC` and `PVDA_FAIL` (`common/error_internal.h`) set `status` and jump to the function's `cleanup:` label. Messages go through `pvdai_log_print` and `pvdai_log_print_error`.

## Backend delegation

- Anything in the DFT or prepared domain, and the number theory it needs (modular arithmetic, primes, roots of unity), goes through the adapter. Arithmetic on plaintexts, such as modulo `t` in `heint`, stays in the scheme.
- DFT and prepared objects (`PvdaZnxDft`, `PvdaBivDft`, `PvdaZnxPrep`, `PvdaBivPrep`, `PvdaMatPrep`) are opaque outside the adapter's implementations: they are never cast or indexed, and their sizes come from the backend.
- The coefficient domain is owned by the library: a `PvdaBivView` describes `nb_limbs` limbs of `nn` int64 values, `stride` elements apart, in base `2^log2_base`. In a GLWE with `k` mask polynomials, limb `i` of polynomial `j` starts at `(i * (k + 1) + j) * nn`. The mask has as many limbs as the body, or one more.
- The library defines the coefficient layout and the backend owns the memory. Every object records the backend that allocated it, except the opaque DFT and prepared polynomials, which are used and freed with the backend that created them. Univariate polynomials are host memory. Only the adapter and the polynomial layer read or write bivariate coefficient memory, through backend functions.
- Moving data between backends is an explicit copy, with `pvda_biv_copy` or `pvda_glwe_copy` called on the backend of the output. Any other operation whose operands belong to different backends returns `PVDA_STATUS_SIZE_MISMATCH` if their ring dimensions differ, else `PVDA_STATUS_INVALID_ARGUMENT`.
- Mutable execution state (randomness, temporaries, ordering of asynchronous work) lives in caller-owned objects passed as arguments, such as `PvdaRng`, never in the backend or in globals. Such an object is used by one thread at a time. A backend is read-only after construction and can be shared.
- Code under `src/adapter/impls/` may be written in another language if it exposes a C interface.
- No `#ifdef` on the backend, and no mention of a specific backend, outside `src/adapter/impls/`, except the declaration of its constructor in `pvda/adapter/backend.h`.

## Portability

- ISO C17 with no compiler extensions (`-std=c17`, `-pedantic`) and no optional features: no VLAs, `<complex.h>`, `<threads.h>`, `<stdatomic.h>` or Annex K.
- Every compiler- or OS-specific construct (`__attribute__`, `__builtin_*`, POSIX or Win32 calls, platform `#if`s) is in `api.h` (symbol export) or in the `compat` header and source of the `common` module, behind a portable function or macro.
- Fixed-width integer types for data, printed with the `<inttypes.h>` macros (`PRId64`, `PRIu64`). No assumption that `long` is 64 bits: no `l`/`ul` literal suffixes or `%ld` for 64-bit values.
- No left shift of a negative value, no shift by the width of the type or more, no signed overflow.

## Tests

- Tests use the harness in `tests/harness/` (`pvda_test.h`). A test is declared at the start of a line with `PVDA_TEST(suite, name)` or `PVDA_TEST_P(suite, name, type, table)`, and each test file is listed in its module's `CMakeLists.txt`.
- Every public function has at least one test, including its error paths.
- Randomized tests draw from the run's seed (`pvda_test_rand64`, and backends from `pvda_test_backend` in `tests/utils/`), so a failure is replayed with the printed `--seed` and `--filter`. Statistical tests use a fixed seed, so they cannot fail by chance.
- Tests read and write backend memory only through the library or the helpers of `tests/utils/` (`pvda_test_biv_coefs`, `pvda_test_biv_set`). The suites of every module above `common` also run on a backend whose memory the host cannot access (`PVDA_TEST_BACKEND=remote`), where a direct access crashes.
- Tests target edge cases: limb boundaries, `k > 1`, `l_a != l_b`, extreme coefficients, aliasing.
- Every function that allows aliasing is tested with its output aliased to each input, against the non-aliased result.
- Every public function is used by a unit test, and every allocation the library makes in an operation is made to fail in turn (`tests/faults/`).
- The `ctest` run stays short. Most tests use small parameters, fixed or random, and full-scale parameters are kept for the operations that need them.

## Checks

- `tools/format.sh`: formats C and C++ sources with the repository's `.clang-format`. With `--check`, it lists the files that differ instead.
- `tools/rules/check_rules.py`: naming, portability, layering, public API and test rules, and with `--nm` and `--exports` the symbols of the objects and of the shared library. It also runs as the `rules` test. Known violations are in `tools/rules/baseline.txt`, which only shrinks.
- The library's code builds without warnings under `-Wall -Wextra -Wpedantic -Wvla -Wformat=2 -Wshadow -Wcast-qual` (`-DPVDA_WARNINGS_AS_ERRORS=ON` turns them into errors).
- CI runs the format and rules checks, builds and tests in Debug and Release (gcc and clang on Linux, clang on macOS) and as a shared library, runs the tests with AddressSanitizer and UndefinedBehaviorSanitizer (Linux, clang), and compiles the benchmarks. Merging requires passing CI.
