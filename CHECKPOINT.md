# Initial experiment status

The first experiment is complete and reproducible. See the [README](README.md),
[method](docs/method.md), and [measured results](results/README.md).

## Completed

- Pinned RISC Zero core BabyBear forward and inverse adapters.
- An exact, reusable Newton–Toeplitz forward control built from conventional NTTs.
- Five numerical tests, five CLI tests, and three compiler-metadata tests.
- Passing formatting and strict Clippy checks.
- A release smoke run at 17 lengths from 16 through 1,048,576, with a serial
  batch of four and eleven samples per measurement. Every exact comparison passed.
- Build-time compiler identity validation and explicit timing units distinguishing
  complete serial batches from one reusable plan construction.
- Public raw samples with fingerprints for the measured source and build files.

The control showed no speedup. The full saving recursion, production HAL/GPU
integration, SP1 support, and full-proof measurements remain future work.
All inputs in this experiment are synthetic; no private application data is used.
