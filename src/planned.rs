use crate::{validate, FieldElem, Fp, RootsOfUnity, TransformError};
use risc0_zkp::core::ntt::bit_reverse;
use std::mem::size_of;

/// A conventional radix-2 NTT with reusable forward and inverse twiddle tables.
///
/// This changes constant costs, not the O(n log n) algorithm. Both public
/// transforms accept and return natural-order values. Plan construction owns
/// its allocations; applying a transform allocates no additional workspace.
pub struct PlannedNtt {
    n: usize,
    forward_twiddles: Vec<Fp>,
    inverse_twiddles: Vec<Fp>,
    inverse_size: Fp,
}

impl PlannedNtt {
    pub fn new(n: usize) -> Result<Self, TransformError> {
        validate(n)?;
        let mut forward_twiddles = Vec::with_capacity(n - 1);
        let mut inverse_twiddles = Vec::with_capacity(n - 1);
        let mut half = 1;
        let mut log_width = 1;
        while half < n {
            let forward_step = Fp::ROU_FWD[log_width];
            let inverse_step = Fp::ROU_REV[log_width];
            let mut forward_power = Fp::ONE;
            let mut inverse_power = Fp::ONE;
            for j in 0..half {
                forward_twiddles.push(forward_power);
                inverse_twiddles.push(inverse_power);
                if j + 1 < half {
                    forward_power *= forward_step;
                    inverse_power *= inverse_step;
                }
            }
            half *= 2;
            log_width += 1;
        }
        Ok(Self {
            n,
            forward_twiddles,
            inverse_twiddles,
            inverse_size: if n == 1 {
                Fp::ONE
            } else {
                Fp::from_u64(n as u64).inv()
            },
        })
    }

    pub fn length(&self) -> usize {
        self.n
    }

    /// Retained field-buffer payload for both direction tables.
    ///
    /// Excludes Vec headers, allocator overhead, and the scalar normalization
    /// constant, matching the buffer-only convention of the research control.
    pub fn plan_payload_bytes(&self) -> usize {
        (self.forward_twiddles.len() + self.inverse_twiddles.len()) * size_of::<Fp>()
    }

    /// Apply the natural-order forward transform without allocating.
    /// A buffer-length error leaves the values unchanged.
    pub fn forward(&self, values: &mut [Fp]) -> Result<(), TransformError> {
        self.transform(values, &self.forward_twiddles)
    }

    /// Apply the normalized natural-order inverse transform without allocating.
    /// A buffer-length error leaves the values unchanged.
    pub fn inverse(&self, values: &mut [Fp]) -> Result<(), TransformError> {
        self.transform(values, &self.inverse_twiddles)?;
        if self.n > 1 {
            for value in values {
                *value *= self.inverse_size;
            }
        }
        Ok(())
    }

    fn transform(&self, values: &mut [Fp], twiddles: &[Fp]) -> Result<(), TransformError> {
        if values.len() != self.n {
            return Err(TransformError::BufferLength {
                expected: self.n,
                actual: values.len(),
            });
        }
        if self.n == 1 {
            return Ok(());
        }
        bit_reverse(values);
        let mut half = 1;
        while half < self.n {
            // Stage lengths 1, 2, 4, ... make this stage start at half - 1.
            let stage = &twiddles[half - 1..2 * half - 1];
            for block in values.chunks_exact_mut(2 * half) {
                let (left, right) = block.split_at_mut(half);
                // The first twiddle is one in every block.
                let a = left[0];
                let b = right[0];
                left[0] = a + b;
                right[0] = a - b;
                for ((left, right), &twiddle) in
                    left[1..].iter_mut().zip(&mut right[1..]).zip(&stage[1..])
                {
                    let a = *left;
                    let b = *right * twiddle;
                    *left = a + b;
                    *right = a - b;
                }
            }
            half *= 2;
        }
        Ok(())
    }
}
