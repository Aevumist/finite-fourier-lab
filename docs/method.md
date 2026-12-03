# Experiment 1: a Newton–Toeplitz research control

## Question and scope

What does the geometric Newton factorization used in the November 24, 2026
finite Fourier paper cost when its Toeplitz products are realized with an
existing, exact BabyBear NTT?

This experiment realizes one component using conventional transforms. It does
not realize the paper's prediction/repair/routing recursion, its occupied-workspace
restoration construction, or its general-field packing. The Newton/Vandermonde
identity has earlier sources cited in the paper; no novelty is claimed for it here.

## Exact identity

For a primitive n-th root q in BabyBear, the desired natural-order DFT is

```text
y_i = sum_j q^(i*j) * x_j,  0 <= i,j < n.
H_0 = c_0 = 1
H_i = product_(k=1..i) (1 - q^k)
c_i = (-1)^i * q^(i*(i-1)/2)
h_i = 1 / H_i
d_i = c_i / H_i
```

Let A be lower triangular Toeplitz with first column h. With diagonal matrices
D_H and D_d, the factorization is

```text
V(q) = D_H * A * D_d * transpose(A) * D_H.
```

The implementation applies factors from right to left. The transpose is handled
by reversing before and after the lower triangular product. Every operation is
exact field arithmetic. Distinct geometric nodes make all H_i nonzero.

For n > 1, a lower triangular product is a convolution: zero-pad h and the input
to length 2n, transform, multiply pointwise, inverse-transform, and take the first
n outputs. The transformed h is shared by both Toeplitz products and all inputs
using a plan. Setup computes the reciprocal sequence with one field inversion
and a backwards recurrence, then performs one length-2n forward NTT.

The natural-order upstream adapter bit-reverses before the forward call and after
the inverse call. Upstream interpolation already applies inverse normalization.
The singleton case is handled separately to avoid an upstream bit-reversal shift
by the word width.

## Work and space

For n = 2^k > 1, one warm control application uses:

- Four conventional transforms of length 2n, including their normalizations and reorders.
- Two length-2n pointwise products and three length-n diagonal scalings.
- Reversal, zero-fill, and copy operations required by the factorization.

In a full radix-2 butterfly model, a direct transform costs n*k/2 butterflies;
the four inner transforms cost 4*n*(k+1). Their ratio is 8*(k+1)/k. This is a
screening model, not the count of instructions executed by the optimized upstream
kernel. The control has no asymptotic improvement and is expected to do more work.

The plan retains 4n field elements and application reuses a 2n-element workspace.
With a serial batch of width b, one input buffer plus plan/workspace contains
(b+6)*n field elements. BabyBear elements occupy four bytes in this implementation.
The singleton plan retains no field buffers. These payload figures exclude the
benchmark's fixture/working copies, allocator overhead, Vec headers, and process RSS.

## Measurement contract

- Pin the published core packages and commit Cargo.lock.
- Use the same natural-order forward transform, root table, exact inputs, and
  serial batch width for both implementations.
- Validate exact equality before timing, with independent dense and basis tests
  in the test suite. Correctness checks are outside timing regions.
- Use release builds for performance observations. Record every sample in ns.
- Run two warmups per path, then alternate which path runs first each repetition.
- Reset input outside both timers. Include all work inside each natural-order
  operator. Reuse the control's plan and workspace in warm samples.
- Each warm sample covers a complete serial batch. `control_plan_setup` separately
  measures one reusable plan construction, independent of batch width, and excludes
  workspace allocation. The control's cold sample includes one fresh plan and one
  workspace allocation plus a complete serial batch. The term cold does not describe
  cache flushing or process startup. Drop/deallocation occurs after the timer.
- Choose an odd repetition count. Report the middle ordered sample as median;
  p10 and p90 use indices floor((r-1)*0.1) and floor((r-1)*0.9).
- Report logical payload sizes separately from timing. Do not interpret them as
  observed peak memory or combine them with unmeasured full-proof claims.

The public smoke sample comes from a shared Linux x86_64 execution environment.
It is a reproducibility smoke measurement, not a controlled hardware comparison.
CPU model, clock, load, and host identifiers are not collected. A maintainer may
add voluntarily reviewed, non-sensitive hardware information to a separate report.
The reported compiler identity is embedded from Cargo's selected build compiler
after strict version/hash/date validation; it is `null` if that metadata is missing
or noncanonical. Runtime toolchain or `PATH` changes do not alter that identity.

## Sources

- [OpenAI finite Fourier preprint, November 24, 2026, pinned source](https://github.com/openai/math/tree/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026).
- [Geometric Newton factorization in layers.tex](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/build/layers.tex), lemma `up:newton-lemma`, and the earlier Newton/Vandermonde work cited there.
- [RISC Zero v3.1.0 core NTT and its tests](https://github.com/risc0/risc0/blob/22c5fb90522cb4d9427d4af6c05e747d20be2b7f/risc0/zkp/src/core/ntt.rs).
- [RISC Zero BabyBear field and root tables](https://github.com/risc0/risc0/blob/22c5fb90522cb4d9427d4af6c05e747d20be2b7f/risc0/core/src/field/baby_bear.rs).
- [NextFFTlab geometric implementation](https://github.com/so-s1m0n/NextFFTlab/blob/cf5de0a83461a0df993ef98908bdf969f246dc2f/nextfft_lab/geometric.py) and [Phase 2 report](https://github.com/so-s1m0n/NextFFTlab/blob/cf5de0a83461a0df993ef98908bdf969f246dc2f/docs/PHASE2_REPORT.md): prior independent executable work and a useful comparison of scope and costs.
- [log-fft 0.1.3](https://docs.rs/crate/log-fft/0.1.3): an independent implementation of practical conventional transforms and selected paper components.

This repository uses RISC Zero through its published crates. The research-control
code is written independently from the displayed identity; third-party source
files are not vendored here.
