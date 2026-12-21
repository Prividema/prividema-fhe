#!/bin/sh
# Formats our C, C++ and header files with clang-format (backends/ is third-party and left alone).
#
#   tools/format.sh          rewrite the files in place
#   tools/format.sh --check  change nothing; fail and list the files that are not formatted
#
# The expected clang-format version is the one in .github/workflows/lint.yml; another major version may format
# differently. Set CLANG_FORMAT to choose the binary.
set -eu

CLANG_FORMAT=${CLANG_FORMAT:-clang-format}
cd "$(git rev-parse --show-toplevel)"

files=$(git ls-files -- '*.c' '*.h' '*.cpp' '*.hpp' ':!:backends/*')

if [ "${1:-}" = "--check" ]; then
	# shellcheck disable=SC2086 # one file per word is intended
	"$CLANG_FORMAT" --dry-run --Werror $files
else
	# shellcheck disable=SC2086
	"$CLANG_FORMAT" -i $files
fi
