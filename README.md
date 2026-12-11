# Quantitative properness and balanced transversal partitions of rational orthogonal matrices

Prepared edition v1.0.1 · [Repository](https://github.com/Bome2017/euler-magic-balanced-transversals) · [Previous release v1.0.0, 11 December 2026](https://github.com/Bome2017/euler-magic-balanced-transversals/releases/tag/v1.0.0) · [File checksums](SHA256SUMS)

Sanjit Singh Mehat · Independent Researcher · Paper III · manuscript revision of 11 December 2026

Read [the paper](main.pdf) or [its source](main.tex). The exact checks, order-16 integer numerator and denominator, full rational results and original run logs are in [anc](anc/README.md). The version here uses the recurrence with coefficient 17. For orders N = 4ᵏ, k ≥ 2, the theorem guarantees a squared-entry gap above (1 − ε)/(1 + 1.3 ε) times 2ε/[N(N² − 1)] for 0 < ε ≤ 3/200, with all N XOR translates balanced. The proof for arbitrary k is in the manuscript.

In the prefix-shift check the verifier uses the fixed XOR shift by 3 at orders 16 and 64. At order 256 the shift of the second block depends on the first block. [Companion Paper IV, v1.0.0](https://github.com/Bome2017/euler-magic-dyadic-orders/releases/tag/v1.0.0)

## Reproduce

Use Python 3.10 or newer with assertions enabled and the shasum command for SHA-256 verification. The replay was checked with Python 3.13.2, SymPy 1.14.0 and mpmath 1.3.0. The manuscript uses pdfLaTeX, AMS classes and packages, Latin Modern, booktabs, array, enumitem, geometry and hyperref. TeX Live 2025 worked. In a POSIX shell at the project root, run the following. The package installation requires network access or an existing wheel cache.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r anc/requirements.txt mpmath==1.3.0
sh reproduce.sh
```

The script checks the ancillary manifest, runs three typesetting passes to resolve the cross-references and runs the six supplied verifiers in a temporary copy. It compares both regenerated JSON files byte for byte. Original timing lines in the archived logs are machine-specific. The build fixes the timestamp. Different TeX distributions or PDF file identifiers can still change the PDF digest. See [provenance](PROVENANCE.md), [AI assistance](AI_USE.md), [rights and licenses](RIGHTS.md) and [citation metadata](CITATION.cff).
