# Initial smoke benchmark

This is a measured, synthetic, single-thread **core-operator** experiment from a shared Linux x86_64 environment. It is not a controlled hardware study, production HAL benchmark, GPU benchmark, or full-proof measurement.

Both paths produced exactly the same output at all 13 measured lengths. The Newton–Toeplitz control was slower than the direct upstream NTT throughout this run. This result applies to this conventional-NTT realization of one factorization; it does not test the paper's complete saving recursion.

## Configuration

- Rust: rustc 1.100.1 (20ddd0171 2026-11-25).
- Release profile: thin LTO, one codegen unit.
- RISC Zero SDK reference v3.1.0; risc0-zkp 3.0.6 and risc0-core 3.0.2.
- BabyBear; powers of two from 16 through 65,536; serial batch width 4.
- Eleven samples per measurement after two warmups for each warm path; alternate warm order.
- Synthetic seed 20261203; no real application data.
- CPU model, frequency, load, host identifiers, and process RSS were not collected.

## Measured medians

Times below are milliseconds for **the entire batch of four transforms**. The ratio is control / upstream; values above 1 mean slower.

| n | Upstream warm, ms | Control warm, ms | Control setup, ms | Control cold batch, ms | Warm ratio |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 16 | 0.000401 | 0.005038 | 0.000641 | 0.005688 | 12.56x |
| 32 | 0.001102 | 0.011257 | 0.001242 | 0.012379 | 10.22x |
| 64 | 0.002644 | 0.025489 | 0.002614 | 0.028053 | 9.64x |
| 128 | 0.006400 | 0.058248 | 0.005569 | 0.063756 | 9.10x |
| 256 | 0.014903 | 0.133481 | 0.012248 | 0.146100 | 8.96x |
| 512 | 0.034693 | 0.347545 | 0.026670 | 0.341194 | 10.02x |
| 1,024 | 0.079180 | 1.025747 | 0.058408 | 0.919898 | 12.95x |
| 2,048 | 0.176977 | 1.602437 | 0.125490 | 1.712653 | 9.05x |
| 4,096 | 0.401776 | 3.343373 | 0.286783 | 3.638588 | 8.32x |
| 8,192 | 0.872375 | 7.373360 | 0.593856 | 8.102450 | 8.45x |
| 16,384 | 2.033857 | 16.354786 | 1.412360 | 18.109051 | 8.04x |
| 32,768 | 4.657173 | 37.364259 | 3.103460 | 43.993127 | 8.02x |
| 65,536 | 9.542862 | 81.007655 | 6.874848 | 90.421156 | 8.49x |

For n > 1, the control executes four conventional NTTs of length 2n, plus other work. The measured slowdown is consistent with that extra work; it is not a fitted asymptotic result.

The ratio does not predict proof-generation time or proof size. At batch width 4, the reported operator payload is 16n bytes for upstream input and 40n bytes for control input plus reusable plan/workspace; those figures are not process peak memory.

## Reproduce and inspect

```sh
cargo test --locked
cargo run --release --locked --bin ntt-bench -- \
  --min-log 4 --max-log 16 --repeats 11 --batch 4 \
  --seed 20261203 --output results/my-run.json
```

[Raw samples and public metadata](smoke-linux-x86_64.json) include per-file SHA-256 hashes added when this record was prepared for publication. Check these against the source files to identify the measured implementation. The JSON timing samples are emitted by the benchmark unchanged.

New local result files are ignored by default. Review a result before explicitly adding it to Git. See the [measurement contract](../docs/method.md#measurement-contract) for timer boundaries and memory accounting.
