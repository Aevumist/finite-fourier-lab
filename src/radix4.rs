use crate::{validate, FieldElem, Fp, RootsOfUnity, TransformError};
use risc0_zkp::core::ntt::bit_reverse;
use std::mem::size_of;

/// A conventional NTT plan that fuses each pair of radix-2 stages.
///
/// Fusion preserves the field-multiplication count while reducing full-array
/// passes. Both direction tables use the same stage layout as `PlannedNtt`.
/// Natural-order adapters and the upstream core's native ordering are exposed
/// separately. Application allocates no workspace and uses no unsafe code.
pub struct Radix4Ntt {
    n: usize,
    log_n: usize,
    forward_twiddles: Vec<Fp>,
    inverse_twiddles: Vec<Fp>,
    inverse_size: Fp,
}

/// A cached radix-2 plan with the same native ordering as the upstream core.
///
/// This candidate keeps separate, vectorization-friendly radix-2 passes rather
/// than fusing stages. It reuses the radix-4 candidate's identical coefficient
/// tables, not its transform execution. Inverse normalization is included in
/// the last stage. Both natural-order adapters and native methods are exposed.
pub struct NativeNtt(Radix4Ntt);

impl NativeNtt {
    pub fn new(n: usize) -> Result<Self, TransformError> {
        Ok(Self(Radix4Ntt::new(n)?))
    }

    pub fn length(&self) -> usize {
        self.0.length()
    }

    /// Retained field-buffer payload for both directions: 8(n-1) bytes.
    /// Excludes Vec headers, scalar metadata and allocator overhead.
    pub fn plan_payload_bytes(&self) -> usize {
        self.0.plan_payload_bytes()
    }

    /// Natural-order input and output; includes the input permutation.
    pub fn forward(&self, values: &mut [Fp]) -> Result<(), TransformError> {
        self.0.check_length(values)?;
        if self.length() > 1 {
            bit_reverse(values);
        }
        self.forward_dit(values, 0);
        Ok(())
    }

    /// Normalized natural-order inverse; includes the output permutation.
    pub fn inverse(&self, values: &mut [Fp]) -> Result<(), TransformError> {
        self.0.check_length(values)?;
        self.inverse_dif(values);
        if self.length() > 1 {
            bit_reverse(values);
        }
        Ok(())
    }

    /// Match `evaluate_ntt::<Fp, Fp>(values, expand_bits)` native ordering.
    ///
    /// With e expansion bits, input repeats each shorter binary bit-reversed
    /// coefficient 2^e times. The first e stages are skipped; this method does
    /// not allocate or perform expansion. Output evaluations are natural order.
    /// Length and expansion errors are reported before mutation.
    pub fn forward_from_bit_reversed(
        &self,
        values: &mut [Fp],
        expand_bits: usize,
    ) -> Result<(), TransformError> {
        self.0.check_length(values)?;
        if expand_bits > self.0.log_n {
            return Err(TransformError::UnsupportedExpansion {
                log_n: self.0.log_n,
                expand_bits,
            });
        }
        self.forward_dit(values, expand_bits);
        Ok(())
    }

    /// Match normalized `interpolate_ntt::<Fp, Fp>` native ordering.
    /// Natural evaluations produce binary bit-reversed coefficients.
    pub fn inverse_to_bit_reversed(&self, values: &mut [Fp]) -> Result<(), TransformError> {
        self.0.check_length(values)?;
        self.inverse_dif(values);
        Ok(())
    }

    fn forward_dit(&self, values: &mut [Fp], expand_bits: usize) {
        let mut half = 1 << expand_bits;
        while half < self.length() {
            let stage = &self.0.forward_twiddles[half - 1..2 * half - 1];
            for block in values.chunks_exact_mut(2 * half) {
                let (left, right) = block.split_at_mut(half);
                let a = left[0];
                let b = right[0];
                left[0] = a + b;
                right[0] = a - b;
                for ((left, right), &w) in
                    left[1..].iter_mut().zip(&mut right[1..]).zip(&stage[1..])
                {
                    let a = *left;
                    let b = *right * w;
                    *left = a + b;
                    *right = a - b;
                }
            }
            half *= 2;
        }
    }

    fn inverse_dif(&self, values: &mut [Fp]) {
        let mut half = self.length() / 2;
        while half > 1 {
            let stage = &self.0.inverse_twiddles[half - 1..2 * half - 1];
            for block in values.chunks_exact_mut(2 * half) {
                let (left, right) = block.split_at_mut(half);
                let a = left[0];
                let b = right[0];
                left[0] = a + b;
                right[0] = a - b;
                for ((left, right), &w) in
                    left[1..].iter_mut().zip(&mut right[1..]).zip(&stage[1..])
                {
                    let a = *left;
                    let b = *right;
                    *left = a + b;
                    *right = (a - b) * w;
                }
            }
            half /= 2;
        }
        if self.length() > 1 {
            for block in values.as_chunks_mut::<2>().0 {
                let a = block[0];
                let b = block[1];
                block[0] = (a + b) * self.0.inverse_size;
                block[1] = (a - b) * self.0.inverse_size;
            }
        }
    }
}

impl Radix4Ntt {
    pub fn new(n: usize) -> Result<Self, TransformError> {
        validate(n)?;
        let log_n = n.ilog2() as usize;
        let mut forward_twiddles = Vec::with_capacity(n - 1);
        let mut inverse_twiddles = Vec::with_capacity(n - 1);
        for log_width in 1..=log_n {
            let half = 1 << (log_width - 1);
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
        }
        Ok(Self {
            n,
            log_n,
            forward_twiddles,
            inverse_twiddles,
            inverse_size: Fp::from_u64(n as u64).inv(),
        })
    }

    pub fn length(&self) -> usize {
        self.n
    }

    /// Retained field-buffer payload for both directions: 8(n-1) bytes.
    /// Excludes Vec headers, scalar metadata and allocator overhead.
    pub fn plan_payload_bytes(&self) -> usize {
        (self.forward_twiddles.len() + self.inverse_twiddles.len()) * size_of::<Fp>()
    }

    /// Natural-order input and output; includes the input permutation.
    pub fn forward(&self, values: &mut [Fp]) -> Result<(), TransformError> {
        self.check_length(values)?;
        if self.n > 1 {
            bit_reverse(values);
            self.forward_dit(values, 0);
        }
        Ok(())
    }

    /// Normalized natural-order inverse; includes the output permutation.
    pub fn inverse(&self, values: &mut [Fp]) -> Result<(), TransformError> {
        self.check_length(values)?;
        if self.n > 1 {
            self.inverse_dif(values);
            bit_reverse(values);
        }
        Ok(())
    }

    /// Match `evaluate_ntt::<Fp, Fp>(values, expand_bits)` native ordering.
    ///
    /// With zero expansion, input coefficients are in binary bit-reversed
    /// order and output evaluations are in natural order. With e expansion
    /// bits, the caller repeats each shorter bit-reversed coefficient 2^e
    /// times before this call, matching upstream's expansion contract. This
    /// method skips the first e small stages; it neither expands nor verifies
    /// that layout. A length or expansion error is reported before mutation.
    pub fn forward_from_bit_reversed(
        &self,
        values: &mut [Fp],
        expand_bits: usize,
    ) -> Result<(), TransformError> {
        self.check_length(values)?;
        if expand_bits > self.log_n {
            return Err(TransformError::UnsupportedExpansion {
                log_n: self.log_n,
                expand_bits,
            });
        }
        self.forward_dit(values, expand_bits);
        Ok(())
    }

    /// Match normalized `interpolate_ntt::<Fp, Fp>` native ordering.
    /// Natural-order evaluations produce binary bit-reversed coefficients.
    /// Normalization is fused into the last stage, with no separate array pass.
    pub fn inverse_to_bit_reversed(&self, values: &mut [Fp]) -> Result<(), TransformError> {
        self.check_length(values)?;
        self.inverse_dif(values);
        Ok(())
    }

    fn check_length(&self, values: &[Fp]) -> Result<(), TransformError> {
        if values.len() != self.n {
            return Err(TransformError::BufferLength {
                expected: self.n,
                actual: values.len(),
            });
        }
        Ok(())
    }

    fn forward_dit(&self, values: &mut [Fp], expand_bits: usize) {
        let mut half = 1 << expand_bits;
        if (self.log_n - expand_bits) % 2 == 1 {
            let stage = &self.forward_twiddles[half - 1..2 * half - 1];
            for block in values.chunks_exact_mut(2 * half) {
                let (left, right) = block.split_at_mut(half);
                let a = left[0];
                let b = right[0];
                left[0] = a + b;
                right[0] = a - b;
                for ((left, right), &w) in
                    left[1..].iter_mut().zip(&mut right[1..]).zip(&stage[1..])
                {
                    let a = *left;
                    let b = *right * w;
                    *left = a + b;
                    *right = a - b;
                }
            }
            half *= 2;
        }
        while half < self.n {
            let small = &self.forward_twiddles[half - 1..2 * half - 1];
            let large = &self.forward_twiddles[2 * half - 1..4 * half - 1];
            let (large_first, large_second) = large.split_at(half);
            for block in values.chunks_exact_mut(4 * half) {
                let (ab, cd) = block.split_at_mut(2 * half);
                let (a, b) = ab.split_at_mut(half);
                let (c, d) = cd.split_at_mut(half);

                // Three unit twiddles disappear; the remaining one is a
                // primitive fourth root, just as in the unfused stages.
                let ab_sum = a[0] + b[0];
                let ab_difference = a[0] - b[0];
                let cd_sum = c[0] + d[0];
                let cd_difference = (c[0] - d[0]) * large_second[0];
                a[0] = ab_sum + cd_sum;
                b[0] = ab_difference + cd_difference;
                c[0] = ab_sum - cd_sum;
                d[0] = ab_difference - cd_difference;

                let rows = a[1..]
                    .iter_mut()
                    .zip(&mut b[1..])
                    .zip(&mut c[1..])
                    .zip(&mut d[1..]);
                let twiddles = small[1..]
                    .iter()
                    .zip(&large_first[1..])
                    .zip(&large_second[1..]);
                for ((((a, b), c), d), ((&small, &large), &large_i)) in rows.zip(twiddles) {
                    let av = *a;
                    let bv = *b * small;
                    let cv = *c;
                    let dv = *d * small;
                    let ab_sum = av + bv;
                    let ab_difference = av - bv;
                    let cd_sum = (cv + dv) * large;
                    let cd_difference = (cv - dv) * large_i;
                    *a = ab_sum + cd_sum;
                    *b = ab_difference + cd_difference;
                    *c = ab_sum - cd_sum;
                    *d = ab_difference - cd_difference;
                }
            }
            half *= 4;
        }
    }

    fn inverse_dif(&self, values: &mut [Fp]) {
        let mut width = self.n;
        while width >= 4 {
            let quarter = width / 4;
            let small = &self.inverse_twiddles[quarter - 1..2 * quarter - 1];
            let large = &self.inverse_twiddles[2 * quarter - 1..4 * quarter - 1];
            let (large_first, large_second) = large.split_at(quarter);
            if quarter == 1 {
                for block in values.as_chunks_mut::<4>().0 {
                    let u = block[0] + block[2];
                    let v = block[0] - block[2];
                    let s = block[1] + block[3];
                    let t = (block[1] - block[3]) * large_second[0];
                    block[0] = (u + s) * self.inverse_size;
                    block[1] = (u - s) * self.inverse_size;
                    block[2] = (v + t) * self.inverse_size;
                    block[3] = (v - t) * self.inverse_size;
                }
            } else {
                for block in values.chunks_exact_mut(width) {
                    let (ab, cd) = block.split_at_mut(2 * quarter);
                    let (a, b) = ab.split_at_mut(quarter);
                    let (c, d) = cd.split_at_mut(quarter);
                    let u = a[0] + c[0];
                    let v = a[0] - c[0];
                    let s = b[0] + d[0];
                    let t = (b[0] - d[0]) * large_second[0];
                    a[0] = u + s;
                    b[0] = u - s;
                    c[0] = v + t;
                    d[0] = v - t;

                    let rows = a[1..]
                        .iter_mut()
                        .zip(&mut b[1..])
                        .zip(&mut c[1..])
                        .zip(&mut d[1..]);
                    let twiddles = small[1..]
                        .iter()
                        .zip(&large_first[1..])
                        .zip(&large_second[1..]);
                    for ((((a, b), c), d), ((&small, &large), &large_i)) in rows.zip(twiddles) {
                        let av = *a;
                        let bv = *b;
                        let cv = *c;
                        let dv = *d;
                        let u = av + cv;
                        let v = (av - cv) * large;
                        let s = bv + dv;
                        let t = (bv - dv) * large_i;
                        *a = u + s;
                        *b = (u - s) * small;
                        *c = v + t;
                        *d = (v - t) * small;
                    }
                }
            }
            width /= 4;
        }
        if width == 2 {
            for block in values.as_chunks_mut::<2>().0 {
                let a = block[0];
                let b = block[1];
                block[0] = (a + b) * self.inverse_size;
                block[1] = (a - b) * self.inverse_size;
            }
        }
    }
}
