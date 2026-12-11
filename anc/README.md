# Ancillary files: exact verification

These programs accompany *Quantitative properness and balanced transversal partitions of rational orthogonal
matrices*. Every comparison uses exact rational or integer arithmetic. Floating-point numbers appear only in printed
summaries. No program uses the network.

Requirements: Python 3.10 or later. `verify.py`, `seed_check.py` and `check_order4.py` also need SymPy (`requirements.txt` pins the
version used, 1.14.0). The other three programs use only the standard library.

| Program | What it checks | Paper section |
|---|---|---|
| `verify.py` | Seed certificates (the four rational coefficient-sum comparisons); the binary maps C₂, C₃ and property (*); at N = 16, 64, 256 and ε = 3/500: the window, all N² squared entries distinct, the minimum gap against the bound, all N XOR transversal sums, a permutation from the prefix-shift rule, and implicit forward and inverse application. The rule gives XOR by 3 for N = 16 and 64. For N = 256 the second shift depends on the first block. At N = 16 the program also checks the dense Gram matrix | 2–5, 7 |
| `seed_check.py` | Independent symbolic reconstruction of the seed: the integer Gram identity MMᵀ = h²I, exactly the two Walsh zeros, the flat point and the sixteen slopes; an independent recomputation of the seed certificates and the recurrence inequalities; sample rational specializations and an integer witness at x = 1 | 2, 4, 5 |
| `reindex_checks.py` | Independent reconstruction of the binary maps; all 64 (N = 16) and 512 (N = 64) allowed tensor Fourier basis arrays; all XOR translations | 3 |
| `witness_N16.py` | Rebuilds the order-16 matrix at ε = 3/500 from scratch, checks it, and writes `N16_exact_witness.json` (integer matrix, denominator, row permutation, minimizing cells, exact ratios) | 5, 7 |
| `check_prefix_counts.py` | For small block sizes, enumerates the prefix-shift permutations of Section 6 and compares their number, and the exact rank of their difference space, with the formulas there | 6 |
| `check_order4.py` | The identities (WBW)ₛₛ = 4Dₛ(a)Dₛ(b), the twelve row and column pairings in the proof of the order-four proposition (as polynomial identities), and the rational witness Q₀ with exactly eight distinct squared entries | 8 |

Run each from this directory:

```sh
python3 verify.py                 # add --json results.json to write exact fractions
python3 seed_check.py
python3 reindex_checks.py
python3 witness_N16.py
python3 check_prefix_counts.py
python3 check_order4.py
```

`verify.py --max-k 5` extends the enumeration to N = 1024 (1,048,576 squared entries). The proof does not need it.

The `*.log` files record one complete run of each program. The finite checks do not prove the theorem for unbounded
k; that is done by the written argument in Sections 3–5. `SHA256SUMS` lists the hashes of all files in this
directory.
