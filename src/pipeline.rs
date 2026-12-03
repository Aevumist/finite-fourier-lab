use crate::{validate, FieldElem, Fp, NativeNtt, Radix4Ntt, TransformError};
use risc0_zkp::core::ntt::bit_reverse;

#[derive(Clone, Copy)]
pub enum PolynomialSchedule {
    Radix2,
    FusedRadix4,
}

enum Kernel {
    Radix2(NativeNtt),
    Fused(Radix4Ntt),
}

impl Kernel {
    fn new(n: usize, schedule: PolynomialSchedule) -> Result<Self, TransformError> {
        match schedule {
            PolynomialSchedule::Radix2 => Ok(Self::Radix2(NativeNtt::new(n)?)),
            PolynomialSchedule::FusedRadix4 => Ok(Self::Fused(Radix4Ntt::new(n)?)),
        }
    }
    fn length(&self) -> usize {
        match self {
            Self::Radix2(p) => p.length(),
            Self::Fused(p) => p.length(),
        }
    }
    fn payload(&self) -> usize {
        match self {
            Self::Radix2(p) => p.plan_payload_bytes(),
            Self::Fused(p) => p.plan_payload_bytes(),
        }
    }
    fn forward(&self, values: &mut [Fp], e: usize) -> Result<(), TransformError> {
        match self {
            Self::Radix2(p) => p.forward_from_bit_reversed(values, e),
            Self::Fused(p) => p.forward_from_bit_reversed(values, e),
        }
    }
    fn inverse(&self, values: &mut [Fp]) -> Result<(), TransformError> {
        match self {
            Self::Radix2(p) => p.inverse_to_bit_reversed(values),
            Self::Fused(p) => p.inverse_to_bit_reversed(values),
        }
    }
}

/// Reusable BabyBear trace-to-polynomial/codeword plan for the CPU prover's
/// interpolation, coset shift, expansion, evaluation and coefficient reorder.
///
/// The input contains natural-order subgroup evaluations. The outputs are
/// natural-order coefficients of f(3X) and natural-order evaluations of f(3X)
/// on the expanded subgroup. This matches the arithmetic up to (but excludes)
/// the Merkle commitment in the pinned prover's make_coeffs / PolyGroup path.
pub struct PolynomialPlan {
    input_ntt: Kernel,
    output_ntt: Kernel,
    coset_bit_reversed: Vec<Fp>,
    expand_bits: usize,
}

impl PolynomialPlan {
    pub fn new(n: usize, expand_bits: usize) -> Result<Self, TransformError> {
        Self::new_with_schedule(n, expand_bits, PolynomialSchedule::Radix2)
    }

    pub fn new_with_schedule(
        n: usize,
        expand_bits: usize,
        schedule: PolynomialSchedule,
    ) -> Result<Self, TransformError> {
        validate(n)?;
        if expand_bits > 27 - n.ilog2() as usize {
            return Err(TransformError::ExpandedLengthTooLarge {
                input_length: n,
                expand_bits,
            });
        }
        let mut coset_bit_reversed = Vec::with_capacity(n);
        let mut power = Fp::ONE;
        let generator = Fp::from_u64(3);
        for _ in 0..n {
            coset_bit_reversed.push(power);
            power *= generator;
        }
        if n > 1 {
            bit_reverse(&mut coset_bit_reversed);
        }
        Ok(Self {
            input_ntt: Kernel::new(n, schedule)?,
            output_ntt: Kernel::new(n << expand_bits, schedule)?,
            coset_bit_reversed,
            expand_bits,
        })
    }

    pub fn input_length(&self) -> usize {
        self.input_ntt.length()
    }

    pub fn output_length(&self) -> usize {
        self.output_ntt.length()
    }

    /// Owned field-buffer payload only, excluding headers, allocator overhead,
    /// normalization scalars, and caller-owned input/output/workspace buffers.
    pub fn plan_payload_bytes(&self) -> usize {
        self.input_ntt.payload()
            + self.output_ntt.payload()
            + self.coset_bit_reversed.len() * size_of::<Fp>()
    }

    /// Apply one row without allocating. Validate every buffer before mutation.
    pub fn apply(
        &self,
        input: &[Fp],
        coefficients: &mut [Fp],
        expanded: &mut [Fp],
    ) -> Result<(), TransformError> {
        for (actual, expected) in [
            (input.len(), self.input_length()),
            (coefficients.len(), self.input_length()),
            (expanded.len(), self.output_length()),
        ] {
            if actual != expected {
                return Err(TransformError::BufferLength { expected, actual });
            }
        }
        coefficients.copy_from_slice(input);
        self.input_ntt.inverse(coefficients)?;
        for (value, &power) in coefficients.iter_mut().zip(&self.coset_bit_reversed) {
            *value *= power;
        }
        for (out, &value) in expanded
            .chunks_exact_mut(1 << self.expand_bits)
            .zip(coefficients.iter())
        {
            out.fill(value);
        }
        self.output_ntt.forward(expanded, self.expand_bits)?;
        if self.input_length() > 1 {
            bit_reverse(coefficients);
        }
        Ok(())
    }
}
