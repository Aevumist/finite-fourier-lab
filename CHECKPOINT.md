# Experiment status

## Implemented and measured

- Pinned RISC Zero core BabyBear forward and inverse adapters.
- An exact Newton–Toeplitz forward control using conventional inner NTTs.
- A conventional reusable direct NTT plan with cached twiddles for both directions.
- Three serial confirmation runs at 17 sizes from 16 through 1,048,576, with
  batches of four and eleven samples per measurement. Every timed output matched.
- Warm and cold costs, one-plan setup, retained field-buffer payload, and
  explicitly defined aggregation in the [planned comparison](results/planned.md).
- Twenty-two passing integration tests, formatting, strict Clippy, and the
  parameter checker's fixed mathematical self-checks.
- A [paper-construction audit](docs/paper-vs-kernel.md) and exact-integer
  [finite-template screen](scripts/finite_template_screen.py).

The original control is slower than direct upstream. The new conventional plan
improves measured core runtime. Neither result measures the complete new saving
recursion or a full prover. The original records remain identifiable by their
pinned source snapshots; new records include measured-source fingerprints.

## Remaining integration work

Production HAL comparison, native ordering and expansion APIs, extension-field
support, SP1, GPU kernels, and complete proof measurements remain unimplemented.
The full finite-Fourier saving construction also remains unimplemented.

All experiment inputs are synthetic. Public reports omit host identifiers,
credentials, machine paths, and private application data.
