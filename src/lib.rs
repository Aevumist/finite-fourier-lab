//! Exact BabyBear transforms and a bounded Newton–Toeplitz research control.
pub mod paper;
mod paper_routing;
mod planned;
pub use planned::PlannedNtt;
mod radix4;
pub use radix4::{NativeNtt, Radix4Ntt};
mod pipeline;
pub use pipeline::{PolynomialPlan, PolynomialSchedule};

pub use risc0_zkp::field::{baby_bear::Elem as Fp, Elem as FieldElem, RootsOfUnity};

use risc0_zkp::core::ntt::{bit_reverse, evaluate_ntt, interpolate_ntt};
use std::{error::Error, fmt, mem::size_of};

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum TransformError {
    UnsupportedLength(usize),
    ControlLengthTooLarge(usize),
    BufferLength {
        expected: usize,
        actual: usize,
    },
    UnsupportedExpansion {
        log_n: usize,
        expand_bits: usize,
    },
    ExpandedLengthTooLarge {
        input_length: usize,
        expand_bits: usize,
    },
}

impl fmt::Display for TransformError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::UnsupportedLength(n) => {
                write!(f, "length {n} must be a power of two in 1..=2^27")
            }
            Self::ControlLengthTooLarge(n) => write!(
                f,
                "Newton length {n} exceeds 2^26: its convolution needs a 2n-th root"
            ),
            Self::BufferLength { expected, actual } => {
                write!(f, "buffer length {actual}, expected {expected}")
            }
            Self::UnsupportedExpansion { log_n, expand_bits } => {
                write!(
                    f,
                    "expansion {expand_bits} exceeds transform log length {log_n}"
                )
            }
            Self::ExpandedLengthTooLarge {
                input_length,
                expand_bits,
            } => {
                write!(
                    f,
                    "expanded length {input_length} * 2^{expand_bits} exceeds 2^27"
                )
            }
        }
    }
}

impl Error for TransformError {}

fn validate(n: usize) -> Result<(), TransformError> {
    if !n.is_power_of_two() || n > (1 << 27) {
        return Err(TransformError::UnsupportedLength(n));
    }
    Ok(())
}

/// Upstream serial NTT, with natural-order input and natural-order output.
/// The adapter's bit reversal is part of the operation.
pub fn forward(values: &mut [Fp]) -> Result<(), TransformError> {
    validate(values.len())?;
    // Upstream bit_reverse shifts a u32 by 32 for a singleton.
    if values.len() > 1 {
        bit_reverse(values);
        evaluate_ntt::<Fp, Fp>(values, 0);
    }
    Ok(())
}

/// Normalized upstream inverse, with natural-order input and output.
pub fn inverse(values: &mut [Fp]) -> Result<(), TransformError> {
    validate(values.len())?;
    if values.len() > 1 {
        interpolate_ntt::<Fp, Fp>(values);
        bit_reverse(values);
    }
    Ok(())
}

/// A classical O(n log n) realization of the geometric Newton factorization.
///
/// This is a research control, not the paper's saving recursive algorithm.
/// For n > 1, each application uses four conventional NTTs of length 2n.
/// See docs/method.md for the identity, attribution, and counting convention.
pub struct NewtonToeplitzPlan {
    n: usize,
    h_products: Vec<Fp>,
    middle_diagonal: Vec<Fp>,
    kernel_spectrum: Vec<Fp>,
}

impl NewtonToeplitzPlan {
    pub fn new(n: usize) -> Result<Self, TransformError> {
        validate(n)?;
        if n > (1 << 26) {
            return Err(TransformError::ControlLengthTooLarge(n));
        }
        if n == 1 {
            return Ok(Self {
                n,
                h_products: vec![],
                middle_diagonal: vec![],
                kernel_spectrum: vec![],
            });
        }

        let log_n = n.ilog2() as usize;
        let q = Fp::ROU_FWD[log_n];
        let q_inverse = Fp::ROU_REV[log_n];
        let mut h_products = vec![Fp::ONE; n];
        let mut power = Fp::ONE;
        for i in 1..n {
            power *= q;
            h_products[i] = h_products[i - 1] * (Fp::ONE - power);
        }

        // H_i^-1 from one inversion and the recurrence H_i = H_(i-1)(1-q^i).
        let mut kernel_spectrum = vec![Fp::ZERO; 2 * n];
        kernel_spectrum[n - 1] = h_products[n - 1].inv();
        for i in (1..n).rev() {
            kernel_spectrum[i - 1] = kernel_spectrum[i] * (Fp::ONE - power);
            power *= q_inverse;
        }

        let mut middle_diagonal = Vec::with_capacity(n);
        let mut c = Fp::ONE;
        power = Fp::ONE;
        for &h_inverse in &kernel_spectrum[..n] {
            middle_diagonal.push(c * h_inverse);
            c = -(c * power);
            power *= q;
        }
        forward(&mut kernel_spectrum)?;
        Ok(Self {
            n,
            h_products,
            middle_diagonal,
            kernel_spectrum,
        })
    }

    pub fn length(&self) -> usize {
        self.n
    }

    /// Exact number of field elements required by apply's reusable workspace.
    pub fn workspace_len(&self) -> usize {
        self.kernel_spectrum.len()
    }

    /// Retained field-buffer payload only; excludes Vec headers and allocator overhead.
    pub fn plan_payload_bytes(&self) -> usize {
        (self.h_products.len() + self.middle_diagonal.len() + self.kernel_spectrum.len())
            * size_of::<Fp>()
    }

    /// Applies the natural-order forward transform without allocating.
    /// Validation precedes mutation; workspace contents are arbitrary on entry.
    pub fn apply(&self, values: &mut [Fp], workspace: &mut [Fp]) -> Result<(), TransformError> {
        for (actual, expected) in [
            (values.len(), self.n),
            (workspace.len(), self.workspace_len()),
        ] {
            if actual != expected {
                return Err(TransformError::BufferLength { expected, actual });
            }
        }
        if self.n == 1 {
            return Ok(());
        }
        scale(values, &self.h_products);
        values.reverse();
        self.lower_toeplitz(values, workspace)?;
        values.reverse();
        scale(values, &self.middle_diagonal);
        self.lower_toeplitz(values, workspace)?;
        scale(values, &self.h_products);
        Ok(())
    }

    fn lower_toeplitz(
        &self,
        values: &mut [Fp],
        workspace: &mut [Fp],
    ) -> Result<(), TransformError> {
        workspace[..self.n].copy_from_slice(values);
        workspace[self.n..].fill(Fp::ZERO);
        forward(workspace)?;
        scale(workspace, &self.kernel_spectrum);
        inverse(workspace)?;
        values.copy_from_slice(&workspace[..self.n]);
        Ok(())
    }
}

fn scale(values: &mut [Fp], diagonal: &[Fp]) {
    for (value, &factor) in values.iter_mut().zip(diagonal) {
        *value *= factor;
    }
}
