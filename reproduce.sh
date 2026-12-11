#!/bin/sh
set -eu
cd "$(dirname "$0")"
export SOURCE_DATE_EPOCH=1796990400
python3 -c 'import sys, sympy; assert __debug__ and sys.version_info >= (3,10) and sympy.__version__ == "1.14.0"'
(cd anc && shasum -a 256 -c SHA256SUMS)
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
cp main.tex "$work/"
cp -R anc "$work/"
(
  cd "$work"
  for pass in 1 2 3; do
    pdflatex -interaction=nonstopmode -halt-on-error -no-shell-escape main.tex >/dev/null
  done
  if grep -Ei 'undefined references|undefined on input|overfull|LaTeX Warning' main.log; then exit 1; fi
  cd anc
  python3 -I -B verify.py --json results.json
  python3 -I -B seed_check.py
  python3 -I -B reindex_checks.py
  python3 -I -B witness_N16.py
  python3 -I -B check_prefix_counts.py
  python3 -I -B check_order4.py
)
cmp anc/results.json "$work/anc/results.json"
cmp anc/N16_exact_witness.json "$work/anc/N16_exact_witness.json"
echo 'PDF built and both exact JSON files reproduced.'
