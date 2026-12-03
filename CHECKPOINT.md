# Initial research checkpoint

The exact BabyBear NTT baseline and Newton–Toeplitz control are implemented. The checkpoint passed five numerical tests and three CLI tests, formatting, and strict Clippy. The published synthetic smoke record covers 13 lengths from 16 through 65,536 with a serial batch of four. It showed no speedup for this control.

Two reviewed report fixes are in progress:

1. Capture and validate compiler identity at build time instead of querying the runtime PATH.
2. Make every timing label distinguish a complete serial batch from one reusable plan construction.

A larger run through 2^20 has also completed; the final public record will be regenerated after these fixes. The core numerical algorithms are unchanged.

This is a source-preservation checkpoint, not a production backend release. All committed fixtures and measurements use public synthetic inputs. Review newly generated reports before publishing them.
