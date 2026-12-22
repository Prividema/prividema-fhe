#!/usr/bin/env python3
"""Checks the project rules that the compiler does not: naming, portability and layering.

    tools/rules/check_rules.py [--nm OBJECT ...] [--exports SHARED_LIB] [--update-baseline]

Rules (see docs/GUIDELINES.md):
  naming    every identifier declared in a public header follows the naming grammar, with words from
            tools/rules/vocabulary.txt; with --nm, every global symbol of our objects has the pvda_/pvdai_ prefix
  api       every public function is marked PVDA_API, and pvda/pvda.h includes every public header; with
            --exports, the shared library exports exactly the functions of the public headers
  tests     every public function is used by a unit test
  portable  no compiler- or OS-specific construct outside the files allowed to hold them (compat, impls)
  layers    each file includes only headers of its own layer or of the layers below it, and schemes only the public
            ones, plus the internal headers of common; private headers stay in their layer; third-party headers and
            the names of the backends stay in the adapter's backend implementations; every module is in a layer

Known violations are listed in tools/rules/baseline.txt. The check fails on a violation that is not in the
baseline, and on a baseline entry that no longer happens, so the baseline can only shrink:
--update-baseline rewrites it (the result must only remove lines). Standard library only.
"""

import argparse
import re
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RULES_DIR = Path(__file__).resolve().parent
BASELINE = RULES_DIR / "baseline.txt"
VOCABULARY = RULES_DIR / "vocabulary.txt"

# Our C sources: everything else (backends/, build trees) is not ours
SOURCE_DIRS = ["include", "src", "tests", "examples"]

# Layers, lowest first. A file belongs to the first layer whose prefix matches its path.
LAYERS = [
    ("common", ["include/pvda/common/", "src/common/"]),
    ("types", ["include/pvda/types/"]),
    ("adapter", ["include/pvda/adapter/", "src/adapter/"]),
    ("poly", ["include/pvda/poly/", "src/poly/"]),
    ("core", ["include/pvda/glwe/", "src/glwe/", "include/pvda/ggsw/", "src/ggsw/"]),
    ("schemes", ["include/pvda/heint/", "src/heint/", "include/pvda/hefp/", "src/hefp/", "include/pvda/hebits/",
                 "src/hebits/"]),
]
# Tests and examples sit above every layer. Tests may also use the private headers of the layer they test.
TEST_LAYERS = [
    ("common", ["tests/common/"]),
    ("adapter", ["tests/adapter/", "tests/faults/", "tests/utils/src/remote_backend.c"]),
    ("core", ["tests/glwe/", "tests/ggsw/"]),
    ("schemes", ["tests/heint/", "tests/hefp/", "tests/hebits/"]),
]

# Includes every public header, for the users of the library: its own sources never include it
UMBRELLA = "include/pvda/pvda.h"
# In no layer: no declaration, only for the build
BUILD_ONLY = "src/objects.c"

# Where non-portable constructs and third-party headers are allowed
PLATFORM_FILES = {"include/pvda/common/api.h", "src/common/compat_internal.h", "src/common/compat.c",
                  "tests/harness/pvda_test.h", "tests/harness/capture.c", "tests/faults/alloc_faults.c"}
BACKEND_IMPL_PREFIXES = ["src/adapter/impls/"]

# The names of the backends, used only by their implementations and by the header that declares their constructors
BACKEND_NAME_RE = re.compile(r"spqlios|fft64", re.I)
BACKEND_CONSTRUCTORS = "include/pvda/adapter/backend.h"

C17_HEADERS = {
    "assert.h", "ctype.h", "errno.h", "fenv.h", "float.h", "inttypes.h", "iso646.h", "limits.h", "locale.h",
    "math.h", "setjmp.h", "signal.h", "stdalign.h", "stdarg.h", "stdbool.h", "stddef.h", "stdint.h", "stdio.h",
    "stdlib.h", "stdnoreturn.h", "string.h", "time.h", "uchar.h", "wchar.h", "wctype.h",
}
# Optional C17 features that are not used
BANNED_HEADERS = {"complex.h", "tgmath.h", "threads.h", "stdatomic.h"}

NON_PORTABLE = [
    ("builtin", re.compile(r"\b__builtin_\w+")),
    ("attribute", re.compile(r"\b__attribute__\b")),
    ("declspec", re.compile(r"\b__declspec\b")),
    ("int128", re.compile(r"\b__u?int128(_t)?\b")),
    ("typeof", re.compile(r"\b(typeof|__typeof__|__typeof)\b")),
    ("asm", re.compile(r"\b(asm|__asm__|__asm)\b")),
    ("platform-if", re.compile(
        r"^\s*#\s*(if|ifdef|ifndef|elif)\b.*\b(_WIN32|_WIN64|_MSC_VER|__APPLE__|__MACH__|__linux__|__unix__|"
        r"__FreeBSD__|__GNUC__|__clang__|__x86_64__|__aarch64__|__arm__|__i386__)\b", re.M)),
]


def rel(path):
    return path.relative_to(ROOT).as_posix()


def our_files(suffixes=(".c", ".h")):
    out = []
    for d in SOURCE_DIRS:
        out += [p for p in (ROOT / d).rglob("*") if p.suffix in suffixes and p.is_file()]
    return sorted(out)


def strip_comments_and_strings(text):
    """Blanks comments and string/char literals, keeping line breaks so line numbers still match."""
    out = []
    i, n = 0, len(text)
    while i < n:
        c = text[i]
        if text.startswith("//", i):
            j = text.find("\n", i)
            j = n if j < 0 else j
            out.append(" " * (j - i))
            i = j
        elif text.startswith("/*", i):
            j = text.find("*/", i + 2)
            j = n if j < 0 else j + 2
            out.append("".join(ch if ch == "\n" else " " for ch in text[i:j]))
            i = j
        elif c in "\"'":
            j = i + 1
            while j < n and text[j] != c:
                j += 2 if text[j] == "\\" else 1
            out.append(c + " " * (j - i - 1) + c)
            i = j + 1
        else:
            out.append(c)
            i += 1
    return "".join(out)


def layer_of(path_rel, table):
    for name, prefixes in table:
        if any(path_rel.startswith(p) for p in prefixes):
            return name
    return None


LAYER_INDEX = {name: i for i, (name, _) in enumerate(LAYERS)}


def is_private_header(path_rel):
    return path_rel.endswith("_private.h") or any(path_rel.startswith(p) for p in BACKEND_IMPL_PREFIXES)


def public_headers():
    return [p for p in our_files((".h",))
            if layer_of(rel(p), LAYERS) is not None and not is_private_header(rel(p))]


# ---------------------------------------------------------------------------------------------------------------
# Portability
# ---------------------------------------------------------------------------------------------------------------

def check_portable():
    found = set()
    for path in our_files():
        r = rel(path)
        if r in PLATFORM_FILES:
            continue
        code = strip_comments_and_strings(path.read_text())
        for name, pattern in NON_PORTABLE:
            # One entry per use, so a file already listed cannot gain more uses unnoticed
            for i in range(len(pattern.findall(code))):
                found.add(f"portable\t{r}\t{name} #{i + 1}")
    return found


# ---------------------------------------------------------------------------------------------------------------
# Layers and includes
# ---------------------------------------------------------------------------------------------------------------

INCLUDE_RE = re.compile(r'^[ \t]*#[ \t]*include[ \t]*([<"])([^>"\n]+)[>"]', re.M)


def check_layers():
    headers = {}  # include spelling -> repository path of our header
    for h in our_files((".h",)):
        r = rel(h)
        headers.setdefault(h.name, r)
        for root in ("include/", "src/", "tests/harness/", "tests/utils/include/"):
            if r.startswith(root):
                headers.setdefault(r[len(root):], r)

    # The internal functions of the layers between common and the schemes, even declared by hand
    internal = {"common": set(), "schemes": set()}
    for h in our_files((".h",)):
        layer = layer_of(rel(h), LAYERS)
        if layer:
            names = re.findall(r"\bpvdai_\w+", strip_comments_and_strings(h.read_text()))
            internal.setdefault(layer, set()).update(names)
    hidden = set().union(*internal.values()) - internal["common"] - internal["schemes"]

    found = set()
    for path in our_files():
        r = rel(path)
        code = strip_comments_and_strings(path.read_text()) if path.suffix else ""
        # String blanking also blanks "x.h": read includes from the raw text of the lines that are includes
        raw = path.read_text().splitlines()
        own_layer = layer_of(r, LAYERS)
        test_layer = layer_of(r, TEST_LAYERS)
        if r.startswith(("include/", "src/")) and r not in (UMBRELLA, BUILD_ONLY):
            if own_layer is None:
                found.add(f"layers\t{r}\tis in no layer: add its module to LAYERS")
            if own_layer == "schemes":
                for name in sorted(set(re.findall(r"\bpvdai_\w+", code)) & hidden):
                    found.add(f"layers\t{r}\tuses internal function {name}: schemes use the public API only")
            if (r != BACKEND_CONSTRUCTORS and not any(r.startswith(p) for p in BACKEND_IMPL_PREFIXES)
                    and BACKEND_NAME_RE.search("\n".join(raw))):
                found.add(f"layers\t{r}\tnames a backend")
        for m in INCLUDE_RE.finditer(code):
            line_no = code.count("\n", 0, m.start())
            mm = INCLUDE_RE.search(raw[line_no])
            if not mm:
                raise RuntimeError(f"{r}:{line_no + 1}: cannot read the include")
            kind, name = mm.group(1), mm.group(2)
            target = headers.get(name)
            if target is None:
                # Not one of ours: the C standard library, or a third-party header
                if kind == "<" and name in C17_HEADERS:
                    continue
                if kind == "<" and name in BANNED_HEADERS:
                    found.add(f"portable\t{r}\t<{name}>")
                    continue
                if r in PLATFORM_FILES or any(r.startswith(p) for p in BACKEND_IMPL_PREFIXES):
                    continue
                found.add(f"layers\t{r}\tincludes {kind}{name}{'>' if kind == '<' else kind}, not ours or standard C")
                continue
            target_layer = layer_of(target, LAYERS)
            if target == UMBRELLA and own_layer is not None:
                found.add(f"layers\t{r}\tincludes {target}, which is for the users of the library")
            if target_layer is None:
                continue  # test utilities and the harness: only tests include them
            if own_layer is not None:
                if LAYER_INDEX[target_layer] > LAYER_INDEX[own_layer]:
                    found.add(f"layers\t{r}\t{own_layer} includes {target_layer} header {target}")
                elif is_private_header(target) and target_layer != own_layer:
                    found.add(f"layers\t{r}\tincludes private header {target} of {target_layer}")
                elif (own_layer == "schemes" and target_layer not in ("schemes", "common")
                      and not target.startswith("include/")):
                    found.add(f"layers\t{r}\tincludes internal header {target}: schemes use the public API only")
            elif is_private_header(target) and test_layer != target_layer:
                found.add(f"layers\t{r}\tincludes private header {target} of {target_layer}")
            elif r.startswith("examples/") and target.endswith("_internal.h"):
                found.add(f"layers\t{r}\tincludes internal header {target}: examples use the public API only")
    return found


# ---------------------------------------------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------------------------------------------

def check_api(shared_lib, nm_tool):
    found, functions = set(), set()
    listed = set(re.findall(r'^#include "([^"]+)"', (ROOT / UMBRELLA).read_text(), re.M))
    for h in our_files((".h",)):
        r = rel(h)
        if not r.startswith("include/") or r == UMBRELLA:
            continue
        if r[len("include/"):] not in listed:
            found.add(f"api\t{UMBRELLA}\tdoes not include {r}")
        code = strip_comments_and_strings(h.read_text())
        for kind, name in declared_names(code):
            if kind != "function":
                continue
            functions.add(name)
            if not re.search(rf"\bPVDA_API\b[^;{{}}]*\b{name}\s*\(", code):
                found.add(f"api\t{r}\tfunction {name} is not marked PVDA_API")
        if re.search(r"\bextern\b(?!\s*\")", code):
            found.add(f"api\t{r}\tdeclares an extern variable or function: the public API has PVDA_API functions only")
    if shared_lib:
        exported = set(global_symbols(shared_lib, nm_tool, dynamic=True))
        where = Path(shared_lib).name
        found |= {f"api\t{where}\texports {s}, which no public header declares" for s in exported - functions}
        found |= {f"api\t{where}\tdoes not export the public function {s}" for s in functions - exported}
    return found


def check_tests():
    """The public functions that no unit test uses."""
    used = set()
    for f in our_files((".c",)):
        if rel(f).startswith("tests/") and f.name.startswith("test_"):
            used |= set(re.findall(r"\bpvda_\w+", strip_comments_and_strings(f.read_text())))
    found = set()
    for h in public_headers():
        if not rel(h).startswith("include/"):
            continue
        for kind, name in declared_names(strip_comments_and_strings(h.read_text())):
            if kind == "function" and name not in used:
                found.add(f"tests\t{rel(h)}\tno unit test uses {name}")
    return found


def global_symbols(binary, nm_tool, dynamic=False):
    """The global symbols a binary defines, without those reserved for the implementation (sanitizers, compiler)."""
    args = [nm_tool, "-g", "--defined-only"] + (["-D"] if dynamic and sys.platform != "darwin" else [])
    out = subprocess.run(args + [binary], capture_output=True, text=True)
    if out.returncode != 0:
        raise RuntimeError(f"cannot read the symbols of {binary}: {out.stderr.strip()}")
    for line in out.stdout.splitlines():
        parts = line.split()
        if len(parts) < 3 or parts[1] not in "TDBRCS":
            continue
        sym = parts[2]
        if sys.platform == "darwin" and sym.startswith("_"):
            sym = sym[1:]
        if not sym.startswith("__"):
            yield sym


# ---------------------------------------------------------------------------------------------------------------
# Naming
# ---------------------------------------------------------------------------------------------------------------

def load_vocabulary():
    cats, current = {}, None
    for line in VOCABULARY.read_text().splitlines():
        line = line.split("#", 1)[0].strip()
        if not line:
            continue
        m = re.fullmatch(r"\[(\w+)\]", line)
        if m:
            current = cats.setdefault(m.group(1), set())
        elif current is not None:
            current.update(line.split())
    return cats


def camel_words(name):
    return [w.lower() for w in re.findall(r"[A-Z][a-z0-9]*|[a-z0-9]+", name)]


def function_problem(name, vocab):
    """None if a function name follows the grammar, else what is wrong with it."""
    m = re.fullmatch(r"(pvdai?)_([a-z0-9_]+)", name)
    if not m:
        return "function without the pvda_ prefix"
    words = m.group(2).split("_")
    known = set().union(*vocab.values())
    unknown = [w for w in words if w not in known]
    if unknown:
        return "unknown word(s) " + ", ".join(unknown)
    if words[0] not in vocab.get("objects", set()):
        return f"must start with an object, not '{words[0]}'"
    if "to" not in words and not any(w in vocab.get("verbs", set()) for w in words[1:]):
        return "has no verb"
    return None


def declared_names(code):
    """Yields (kind, name) for what a header declares at file scope."""
    lines = code.splitlines()
    # Include guard: the first #ifndef X followed by #define X
    guard = None
    m = re.search(r"^\s*#\s*ifndef\s+(\w+)\s*\n\s*#\s*define\s+(\w+)", code, re.M)
    if m and m.group(1) == m.group(2):
        guard = m.group(1)
        yield ("guard", guard)
    for line in lines:
        m = re.match(r"\s*#\s*define\s+(\w+)", line)
        if m and m.group(1) != guard:
            yield ("macro", m.group(1))
    # Drop preprocessor lines (with continuations) to parse declarations
    body = re.sub(r"^\s*#(?:[^\n]*\\\n)*[^\n]*", "", code, flags=re.M)
    # extern "C" { ... } (strings are blanked) only wraps declarations: drop it
    body = re.sub(r'\bextern\s*"\s*"\s*\{', "", body)
    for m in re.finditer(r"\b(struct|union|enum)\s+(\w+)\s*\{", body):
        yield ("tag", m.group(2))
    for m in re.finditer(r"\benum\b[^{;]*\{([^}]*)\}", body):
        for item in m.group(1).split(","):
            mm = re.match(r"\s*(\w+)", item)
            if mm:
                yield ("enum constant", mm.group(1))
    # Top-level statements: walk braces, keep what is at depth 0
    depth, stmt, top = 0, [], []
    for ch in body:
        if ch == "{":
            depth += 1
            stmt.append(" { } " if depth == 1 else "")
            continue
        if ch == "}":
            depth = max(depth - 1, 0)  # the closing brace of a dropped extern "C" block
            continue
        if depth:
            continue
        if ch == ";":
            top.append("".join(stmt))
            stmt = []
        else:
            stmt.append(ch)
    # A static inline function definition ends with its body, not with ';'
    rest = "".join(stmt)
    top += [s for s in re.split(r"\{ \}", rest) if "(" in s]
    for s in top:
        s = " ".join(s.split())
        if not s:
            continue
        if s.startswith("typedef"):
            # typedef struct x { } Name / typedef int Name / typedef R (*Name)(args) / typedef R Name(args)
            t = s.replace("{ }", " ")
            m = re.search(r"\(\s*\*\s*(\w+)\s*\)\s*\(", t)
            if not m and "(" in t:
                m = re.search(r"(\w+)\s*\(", t)
            if not m:
                m = re.search(r"(\w+)\s*(\[[^\]]*\])?\s*$", t)
            if m:
                yield ("type", m.group(1))
            continue
        if "(" in s and "=" not in s.split("(", 1)[0]:
            head = s.split("(", 1)[0].replace("{ }", " ")
            m = re.search(r"(\w+)\s*$", head)
            if m and m.group(1) not in ("if", "while", "for", "return", "sizeof"):
                yield ("function", m.group(1))


def check_naming(nm_libs, nm_tool):
    vocab = load_vocabulary()
    known = set().union(*vocab.values())
    found = set()
    for h in public_headers():
        r = rel(h)
        code = strip_comments_and_strings(h.read_text())
        for kind, name in declared_names(code):
            problem = None
            if kind == "guard":
                if not re.fullmatch(r"PVDA_[A-Z0-9_]+_H", name):
                    problem = "include guard must be PVDA_<PATH>_H"
            elif kind in ("macro", "enum constant"):
                if not re.fullmatch(r"PVDA_[A-Z0-9_]+", name):
                    problem = f"{kind} must be PVDA_UPPER_SNAKE"
            elif kind == "type":
                if not re.fullmatch(r"Pvda[A-Z][A-Za-z0-9]*", name):
                    problem = "type must be Pvda<Words>"
                else:
                    unknown = [w for w in camel_words(name[4:]) if w not in known]
                    problem = f"unknown word(s) {', '.join(unknown)}" if unknown else None
            elif kind == "tag":
                if not re.fullmatch(r"pvda_[a-z0-9_]+", name):
                    problem = "struct, union or enum tag must be pvda_<words>"
            elif kind == "function":
                problem = function_problem(name, vocab)
            if problem:
                found.add(f"naming\t{r}\t{kind} {name}: {problem}")
    for lib in nm_libs:
        for sym in global_symbols(lib, nm_tool):
            if not re.match(r"pvdai?_", sym):
                found.add(f"naming\t{Path(lib).name}\texported symbol {sym} without the pvda_/pvdai_ prefix")
    return found


# ---------------------------------------------------------------------------------------------------------------

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--nm", nargs="*", default=[], metavar="OBJECT", help="objects whose global symbols to check")
    ap.add_argument("--nm-tool", default="nm", metavar="PATH", help="the nm program")
    ap.add_argument("--exports", metavar="LIB", help="shared library whose exported symbols to check")
    ap.add_argument("--update-baseline", action="store_true", help="rewrite the baseline with today's violations")
    args = ap.parse_args()
    if (args.nm or args.exports) and not shutil.which(args.nm_tool):
        ap.error(f"{args.nm_tool} not found: --nm and --exports need it")

    found = check_portable() | check_layers() | check_tests() | check_naming(args.nm, args.nm_tool) | check_api(args.exports, args.nm_tool)
    # Without --nm (the CI rules job), symbol entries of the baseline can't be checked: keep them aside
    baseline = set()
    if BASELINE.exists():
        baseline = {l for l in BASELINE.read_text().splitlines() if l.strip() and not l.startswith("#")}
    unchecked = {b for b in baseline if not args.nm and "exported symbol" in b}

    if args.update_baseline:
        lines = sorted(found | unchecked)
        header = ("# Known violations of tools/rules/check_rules.py. This list only shrinks: fix a violation, then\n"
                  "# remove its line (or run the checker with --update-baseline and check that it only removed lines).\n")
        BASELINE.write_text(header + "".join(l + "\n" for l in lines))
        print(f"baseline: {len(lines)} entries")
        return 0

    new = sorted(found - baseline)
    stale = sorted(baseline - found - unchecked)
    for line in new:
        rule, where, what = line.split("\t")
        print(f"{where}: [{rule}] {what}")
    for line in stale:
        rule, where, what = line.split("\t")
        print(f"{where}: [{rule}] fixed, remove it from {rel(BASELINE)}: {what}")
    by_rule = {}
    for line in found & baseline:
        by_rule[line.split("\t")[0]] = by_rule.get(line.split("\t")[0], 0) + 1
    known = ", ".join(f"{k} {v}" for k, v in sorted(by_rule.items())) or "none"
    print(f"{len(new)} new violation(s), {len(stale)} fixed baseline entr(y/ies); known violations: {known}")
    return 1 if new or stale else 0


if __name__ == "__main__":
    sys.exit(main())
