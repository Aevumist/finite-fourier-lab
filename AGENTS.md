# Repository guidance

- This is an independent, public research repository. Use public sources and
  synthetic fixtures only. Never import private project code, documents, data,
  credentials, machine paths, or host identifiers.
- Keep source, documentation, commit messages, and reports in English.
- Pin upstream dependencies and retain Cargo.lock. Cite the exact source used for
  each paper-derived construction and separate it from conventional optimizations.
- Preserve exact finite-field correctness, ordering, normalization, and timing boundaries.
- Label core microbenchmarks, HAL benchmarks, and full-proof measurements separately.
- Do not claim speedups, asymptotic improvements, or proof-size reductions without evidence.
- Validate changes with `cargo test --locked`, `cargo fmt --check`, and
  `cargo clippy --locked --all-targets -- -D warnings`.
- Review each intended public file and generated result before committing it.
- Do not introduce new cryptographic dependencies or security assumptions based
  on elliptic-curve discrete logarithms, pairings, or other primitives suspected
  of compromise or material weakening. Do not weaken security parameters,
  proof soundness, or zero knowledge to improve performance. Prefer exact
  arithmetic experiments that introduce no cryptographic assumptions. Existing
  backend security qualification is separate from arithmetic correctness; do
  not infer post-quantum security from a hash-based or STARK label alone.
