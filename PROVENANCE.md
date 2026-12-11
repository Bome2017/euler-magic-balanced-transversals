# Version and evidence

Sanjit Singh Mehat, Independent Researcher. [Release v1.0.0](https://github.com/Bome2017/euler-magic-balanced-transversals/releases/tag/v1.0.0), manuscript edition dated 11 December 2026.

The 6 December 2026 source tarball has SHA-256 `3f8809757d2b1dc828b67d8185ef71a0a8dd6b1f273570a45062d712a632ec4e`. Its manuscript PDF has SHA-256 `86d6975ccb8dda68830dafdbe24411838fef9230948869275d5b08eeab189bf0`. The v1.0.0 edition clarifies the realized-span comparison and the empty tail in the telescoping argument. It updates historical references and points to the companion dyadic paper. The theorem statements, exact witnesses and programs are unchanged.

The construction uses x₁ = ε/[16(1 − N⁻²) + (12/5) ε] and xⱼ₊₁ = xⱼ/[16(1 + 17xⱼ)]. At N = 16 and ε = 3/500 the minimum gap divided by the prescribed-window bound is approximately 0.986874464. Normalization by the realized span gives approximately 0.988138709. The former tests the theorem. Exact values appear in [the witness](anc/N16_exact_witness.json). The older recurrence with coefficient 81 gives a different matrix and cannot be used to verify this edition.

[The ancillary manifest](anc/SHA256SUMS) identifies this edition’s proof checkers and data. See [AI assistance](AI_USE.md) and [rights](RIGHTS.md).

Version 1.0.1 clarifies which finite examples exhibit a prefix-dependent shift and records the same qualification in the checker comment and ancillary documentation. The arithmetic instructions and exact certificates are identical to v1.0.0.
