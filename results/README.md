# Initial smoke benchmark

For complete-proof measurements, see the historical [Native STARK series](stark.md)
and the newer [shared-powers study](shared-powers.md). This page retains the
original core-operator control and its original baseline.

This is the original Newton–Toeplitz control record from [source snapshot 98ae799](https://github.com/Aevumist/finite-fourier-lab/commit/98ae7991074a0e1b1280f381685ec8aaa30ce2cb4aa70d0d50e2ece426d5dce4). Its fingerprints identify that snapshot. See the separate [reusable-plan comparison](planned.md) for the later conventional direct-NTT optimization.

This is a measured, synthetic, single-thread **core-operator** experiment from a shared Linux x86_64 environment. It is not a controlled hardware study, production HAL benchmark, GPU benchmark, or full-proof measurement.

Both paths produced exactly the same output at all 17 measured lengths. The Newton–Toeplitz control was slower than the direct upstream NTT throughout this run. This result applies to this conventional-NTT realization of one factorization; it does not test the paper's complete saving recursion.

## Configuration

- Rust: rustc 1.100.1 (20ddd0171 2026-11-25).
- Release profile: thin LTO, one codegen unit.
- RISC Zero SDK reference v3.1.0; risc0-zkp 3.0.6 and risc0-core 3.0.2.
- BabyBear; powers of two from 16 through 1,048,576; serial batch width 4.
- Eleven samples per measurement after two warmups for each warm path; alternate warm order.
- Synthetic seed 20261203; no real application data.
- CPU model, frequency, load, host identifiers, and process RSS were not collected.

## Measured medians

Warm and cold times below are milliseconds for **the entire batch of four transforms**. Plan setup is milliseconds for **one reusable plan construction**, independent of batch width, and excludes workspace allocation. The cold batch includes one plan construction and one workspace allocation. The ratio is control / upstream; values above 1 mean slower.

| n | Upstream warm batch, ms | Control warm batch, ms | One-plan setup, ms | Control cold batch, ms | Warm ratio |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 16 | 0.000411 | 0.005057 | 0.000641 | 0.005659 | 12.30x |
| 32 | 0.001062 | 0.011227 | 0.001242 | 0.012368 | 10.57x |
| 64 | 0.002634 | 0.025468 | 0.002624 | 0.028073 | 9.67x |
| 128 | 0.006420 | 0.058208 | 0.005608 | 0.063756 | 9.07x |
| 256 | 0.014952 | 0.133641 | 0.012279 | 0.145699 | 8.94x |
| 512 | 0.034722 | 0.300994 | 0.026780 | 0.338140 | 8.67x |
| 1,024 | 0.078919 | 0.686165 | 0.058068 | 0.742960 | 8.69x |
| 2,048 | 0.177858 | 1.576747 | 0.126380 | 1.746543 | 8.87x |
| 4,096 | 0.406653 | 3.585105 | 0.270017 | 3.921712 | 8.82x |
| 8,192 | 0.923963 | 7.986059 | 0.646645 | 8.383529 | 8.64x |
| 16,384 | 2.008628 | 17.262233 | 1.418939 | 18.298145 | 8.59x |
| 32,768 | 4.428797 | 38.756918 | 2.892550 | 40.278151 | 8.75x |
| 65,536 | 10.095610 | 83.648602 | 6.682714 | 93.981194 | 8.29x |
| 131,072 | 20.191880 | 164.823651 | 12.955778 | 176.724891 | 8.16x |
| 262,144 | 43.544894 | 349.322982 | 27.896810 | 396.532781 | 8.02x |
| 524,288 | 93.348003 | 753.461844 | 59.711738 | 811.333934 | 8.07x |
| 1,048,576 | 203.831197 | 1628.343677 | 126.546774 | 1750.733679 | 7.99x |

For n > 1, the control executes four conventional NTTs of length 2n, plus other work. The measured slowdown is consistent with that extra work; it is not a fitted asymptotic result.

The ratio does not predict proof-generation time or proof size. At batch width 4, the reported operator payload is 16n bytes for upstream input and 40n bytes for control input plus reusable plan/workspace; those figures are not process peak memory.

## Reproduce and inspect

```sh
cargo test --locked
cargo run --release --locked --bin ntt-bench -- \
  --min-log 4 --max-log 20 --repeats 11 --batch 4 \
  --seed 20261203 --output results/my-run.json
```

[Raw samples and public metadata](smoke-linux-x86_64.json) include per-file SHA-256 hashes added when this record was prepared for publication. Check these against the source files to identify the measured implementation, including the build script and compiler-metadata helper. The JSON timing samples are emitted by the benchmark unchanged.

New local result files are ignored by default. Review a result before explicitly adding it to Git. See the [measurement contract](../docs/method.md#measurement-contract) for timer boundaries and memory accounting.
