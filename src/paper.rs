//! Exact five-query predictors with fused field-specific correction.
//!
//! The routed comparator includes shared endpoints. The symmetric controls
//! use ordinary commuting kernels, with a common partial basis by default.
//! None satisfies the finite saving inequality. This is neither a
//! cyclic NTT nor an implementation of the paper's full saving recursion.
//! Source: openai/math, revision 3344da59991ed94f9ba711217b29c1d760badfa6,
//! November 24, 2026 finite Fourier manuscript, repair.tex and kernel.tex.

use crate::paper_routing::{KernelBasis, FIVE_QUERY_COUNT as M, FIVE_QUERY_ROWS as ROWS, LABELS};
pub use crate::paper_routing::{RoutedPencil, RoutingCounters, RoutingError};
use crate::{FieldElem, Fp};
use serde::Serialize;
use std::{error::Error, fmt, mem::size_of};

const AXES: usize = 2 * (M + 1);
const INPUT_LIMIT: usize = 1 << 20;

#[derive(Debug)]
pub enum PaperError {
    InputBudget {
        child_width: usize,
    },
    BufferLength {
        buffer: &'static str,
        expected: usize,
        actual: usize,
    },
    Routing(RoutingError),
}

impl fmt::Display for PaperError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InputBudget { child_width } => write!(
                f,
                "child width {child_width} exceeds the bounded template input budget (1..={INPUT_LIMIT} field entries)"
            ),
            Self::BufferLength { buffer, expected, actual } => {
                write!(f, "{buffer} has {actual} entries; expected {expected}")
            }
            Self::Routing(error) => error.fmt(f),
        }
    }
}
impl Error for PaperError {}
impl From<RoutingError> for PaperError {
    fn from(value: RoutingError) -> Self {
        Self::Routing(value)
    }
}

/// Executed field arithmetic outside kernel routines. Array movement is separate.
#[derive(Clone, Debug, Default, Serialize)]
pub struct Arithmetic {
    pub additions_or_subtractions: u64,
    pub constant_multiplications: u64,
    pub negations: u64,
}

impl Arithmetic {
    pub fn operations(&self) -> u64 {
        self.additions_or_subtractions + self.constant_multiplications + self.negations
    }
}

#[derive(Clone, Debug, Default, Serialize)]
pub struct TemplateReport {
    pub predictor_strategy: PredictionStrategy,
    pub pencil_applications: u64,
    pub routing: RoutingCounters,
    pub symmetric_predictor: RoutingCounters,
    pub check_kernels: RoutingCounters,
    pub correction: RoutingCounters,
    pub basis_changes: RoutingCounters,
    pub predictor_arithmetic: Arithmetic,
    pub repair_arithmetic: Arithmetic,
    pub monomial_arithmetic: Arithmetic,
    pub direct_axis_calls: u64,
    pub direct_field_additions: u64,
    pub workspace_field_entries: usize,
    pub total_live_field_entries: usize,
    /// Direct field-element copies outside routed pencils, excluding arithmetic assignments.
    pub ordinary_copied_elements: u64,
    pub wrapper_index_permutations: u64,
}

impl TemplateReport {
    pub fn axis_calls_total(&self) -> u64 {
        self.routing.axis_calls
            + self.symmetric_predictor.axis_calls
            + self.check_kernels.axis_calls
            + self.correction.axis_calls
            + self.basis_changes.axis_calls
    }

    pub fn field_operations_total(&self) -> u64 {
        self.routing.field_operations()
            + self.symmetric_predictor.field_operations()
            + self.check_kernels.field_operations()
            + self.correction.field_operations()
            + self.basis_changes.field_operations()
            + self.predictor_arithmetic.operations()
            + self.repair_arithmetic.operations()
            + self.monomial_arithmetic.operations()
    }

    /// A necessary condition for ANY exponent theta<1, before padding costs.
    pub fn has_strict_call_saving(&self) -> bool {
        self.axis_calls_total() < self.direct_axis_calls
    }
}

/// Exact evaluations of the same five-query predictor.
/// The symmetric controls, with or without a common partial basis, do not
/// execute the paper's shared-rectangle mechanism.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum PredictionStrategy {
    Routed,
    Symmetric,
    #[default]
    Partial,
}

impl PredictionStrategy {
    fn basis(self) -> KernelBasis {
        match self {
            Self::Partial => KernelBasis::Partial,
            Self::Routed | Self::Symmetric => KernelBasis::Ordinary,
        }
    }
}

/// Four routing labels, sixteen independent shift representatives per label.
///
/// The fixed input cap admits f=1 (64 rows of length 4096). Validation precedes
/// allocation and output mutation. The loop structure is width-parametric, but
/// a larger instance requires a separate, explicit resource-budget decision.
pub struct FiveQueryTemplate {
    strategy: PredictionStrategy,
    pencil: RoutedPencil,
    coefficients: Vec<Fp>,
    predictor_scales: Vec<Fp>,
    inverse_sixteen: Fp,
    walsh_scales: [Fp; 2],
}

impl FiveQueryTemplate {
    pub fn new(child_width: usize) -> Result<Self, PaperError> {
        Self::with_predictor(child_width, PredictionStrategy::default())
    }

    pub fn with_predictor(
        child_width: usize,
        strategy: PredictionStrategy,
    ) -> Result<Self, PaperError> {
        let bits = AXES.checked_mul(child_width);
        let n = bits
            .and_then(|b| u32::try_from(b).ok())
            .and_then(|b| 1usize.checked_shl(b));
        let input = n.and_then(|n| n.checked_mul(ROWS * LABELS));
        if child_width == 0 || input.is_none_or(|n| n > INPUT_LIMIT) {
            return Err(PaperError::InputBudget { child_width });
        }
        let pencil = RoutedPencil::new(M, child_width, ROWS)?;
        let (coefficients, predictor_scales) = match strategy {
            PredictionStrategy::Routed => {
                let inv_six = Fp::from_u64(6).inv();
                let mut coefficients = vec![Fp::ONE; M * ROWS];
                for j in 0..M {
                    for beta in 0..ROWS {
                        if beta >> j & 1 != 0 {
                            coefficients[j * ROWS + beta] = -Fp::ONE;
                        }
                    }
                }
                let predictor_scales = (0..ROWS)
                    .map(|beta| {
                        if beta.count_ones().is_multiple_of(2) {
                            inv_six
                        } else {
                            -inv_six
                        }
                    })
                    .collect();
                (coefficients, predictor_scales)
            }
            PredictionStrategy::Symmetric | PredictionStrategy::Partial => (Vec::new(), Vec::new()),
        };
        // The partial basis has B^-1 = 2^(-4f) B. Absorb its exit
        // normalization into the existing Walsh wrapper's 2^(6f) scale.
        let scale_pairs = M + 1 - strategy.basis().transformed_axis_count();
        let walsh_scale = Fp::from_u64(1u64 << (scale_pairs * child_width));
        Ok(Self {
            strategy,
            pencil,
            coefficients,
            predictor_scales,
            inverse_sixteen: Fp::from_u64(16).inv(),
            walsh_scales: [walsh_scale, -walsh_scale],
        })
    }

    pub fn row_len(&self) -> usize {
        self.pencil.row_len()
    }
    pub fn input_len(&self) -> usize {
        self.pencil.input_len()
    }
    pub fn child_width(&self) -> usize {
        self.pencil.child_width()
    }

    pub fn query_count(&self) -> usize {
        self.pencil.m()
    }

    pub fn predictor_strategy(&self) -> PredictionStrategy {
        self.strategy
    }

    /// One phased batch, two check rows per label, and shared predictor/correction space.
    /// No field-array allocation occurs in apply.
    pub fn workspace_len(&self) -> usize {
        let predictor_space = match self.strategy {
            PredictionStrategy::Routed => 2 * self.input_len() + self.pencil.workspace_len(),
            PredictionStrategy::Symmetric | PredictionStrategy::Partial => {
                self.pencil.symmetric_predictor_workspace_len()
            }
        };
        self.input_len()
            + 2 * LABELS * self.row_len()
            + predictor_space.max(self.pencil.correction_workspace_len())
    }

    pub fn plan_payload_bytes(&self) -> usize {
        self.pencil.plan_payload_bytes()
            + (self.coefficients.len() + self.predictor_scales.len() + 3) * size_of::<Fp>()
    }

    /// One-time field-constant preparation, separate from application counts.
    /// An inversion is recorded as one inversion, not expanded into its
    /// implementation's multiplication chain. Integer indexing is not included.
    pub fn setup_counts(&self) -> RoutingCounters {
        let mut counts = self.pencil.setup_counts();
        counts.field_inversions += 1;
        counts.field_negations += 1;
        if self.strategy == PredictionStrategy::Routed {
            counts.field_inversions += 1;
            counts.field_negations += (0..M)
                .map(|j| (0..ROWS).filter(|beta| beta >> j & 1 != 0).count() as u64)
                .sum::<u64>()
                + (ROWS / 2) as u64;
        }
        counts
    }

    fn parity(&self, index: usize) -> usize {
        let half_bits = (M + 1) * self.child_width();
        let mask = (1usize << half_bits) - 1;
        ((index & mask) & (index >> half_bits)).count_ones() as usize % 2
    }

    fn exchange_halves(&self, index: usize) -> usize {
        let half_bits = (M + 1) * self.child_width();
        let mask = (1usize << half_bits) - 1;
        ((index & mask) << half_bits) | (index >> half_bits)
    }

    fn routed_predictor(
        &self,
        input: &[Fp],
        output: &mut [Fp],
        first: &mut [Fp],
        second: &mut [Fp],
        routing_workspace: &mut [Fp],
        report: &mut TemplateReport,
    ) -> Result<(), PaperError> {
        for counts in [
            self.pencil
                .apply_diagonal(input, &self.coefficients, first, routing_workspace)?,
            self.pencil
                .apply_diagonal(first, &self.coefficients, second, routing_workspace)?,
            self.pencil
                .apply_diagonal(second, &self.coefficients, output, routing_workspace)?,
        ] {
            report.routing.accumulate(&counts);
            report.pencil_applications += 1;
        }
        let seven = Fp::from_u64(7);
        for (row_index, (out, sx)) in output
            .chunks_exact_mut(self.row_len())
            .zip(first.chunks_exact(self.row_len()))
            .enumerate()
        {
            let scale = self.predictor_scales[row_index % ROWS];
            for (out, &sx) in out.iter_mut().zip(sx) {
                *out = (seven * sx - *out) * scale;
            }
        }
        report.predictor_arithmetic.additions_or_subtractions += self.input_len() as u64;
        report.predictor_arithmetic.constant_multiplications += 2 * self.input_len() as u64;
        Ok(())
    }

    /// Apply the unnormalized Walsh transform independently to all 64 rows.
    /// The direct transform is used only by external verification, never here.
    /// Product kernels on the eight check rows and both common basis boundaries
    /// are charged separately. The correction shares derived rows per label;
    /// all original input rows remain independent.
    pub fn apply(
        &self,
        input: &[Fp],
        output: &mut [Fp],
        workspace: &mut [Fp],
    ) -> Result<TemplateReport, PaperError> {
        for (buffer, actual, expected) in [
            ("input", input.len(), self.input_len()),
            ("output", output.len(), self.input_len()),
            ("workspace", workspace.len(), self.workspace_len()),
        ] {
            if actual != expected {
                return Err(PaperError::BufferLength {
                    buffer,
                    expected,
                    actual,
                });
            }
        }
        let batch = self.input_len();
        let n = self.row_len();
        let (phased, rest) = workspace.split_at_mut(batch);
        let (checks, shared_workspace) = rest.split_at_mut(2 * LABELS * n);
        let mut report = TemplateReport {
            predictor_strategy: self.strategy,
            direct_axis_calls: (LABELS * ROWS * AXES) as u64,
            direct_field_additions: (batch * AXES * self.child_width()) as u64,
            workspace_field_entries: self.workspace_len(),
            total_live_field_entries: self.workspace_len()
                + 2 * batch
                + self.plan_payload_bytes() / size_of::<Fp>(),
            ..TemplateReport::default()
        };

        // F = 2^(-d*f) D R H D, hence H = 2^(d*f) D R F D.
        for (i, (dst, &src)) in phased.iter_mut().zip(input).enumerate() {
            *dst = if self.parity(i % n) == 0 {
                report.ordinary_copied_elements += 1;
                src
            } else {
                report.monomial_arithmetic.negations += 1;
                -src
            };
        }
        let basis = self.strategy.basis();
        if basis == KernelBasis::Partial {
            for row in phased.chunks_exact_mut(n) {
                self.pencil
                    .apply_basis_change(row, &mut report.basis_changes);
            }
        }
        match self.strategy {
            PredictionStrategy::Routed => {
                let (scratch_one, rest) = shared_workspace.split_at_mut(batch);
                let (scratch_two, routing_workspace) = rest.split_at_mut(batch);
                self.routed_predictor(
                    phased,
                    output,
                    scratch_one,
                    scratch_two,
                    &mut routing_workspace[..self.pencil.workspace_len()],
                    &mut report,
                )?;
            }
            PredictionStrategy::Symmetric | PredictionStrategy::Partial => {
                report.symmetric_predictor = self.pencil.apply_five_query_predictor(
                    phased,
                    output,
                    &mut shared_workspace[..self.pencil.symmetric_predictor_workspace_len()],
                    basis,
                )?;
            }
        }

        // H_check=(1,...,1), so each label has two check rows.
        for label in 0..LABELS {
            let check_offset = 2 * label * n;
            let (hx, hp) = checks[check_offset..check_offset + 2 * n].split_at_mut(n);
            let begin = label * ROWS * n;
            hx.copy_from_slice(&phased[begin..begin + n]);
            hp.copy_from_slice(&output[begin..begin + n]);
            report.ordinary_copied_elements += (2 * n) as u64;
            for r in 1..ROWS {
                for i in 0..n {
                    hx[i] += phased[begin + r * n + i];
                    hp[i] += output[begin + r * n + i];
                }
            }
            report.repair_arithmetic.additions_or_subtractions += (2 * (ROWS - 1) * n) as u64;
            // At each frequency p=z except once, where p=-15z. Thus
            // a=(hx-F hp)/16 is the exceptional input, and fa=F a.
            // Compute F only on these two check rows. This replaces the
            // forward-table-inverse spectral circuit with ordinary kernels.
            let (fhx, fhp) = shared_workspace[..2 * n].split_at_mut(n);
            fhx.copy_from_slice(hx);
            fhp.copy_from_slice(hp);
            report.ordinary_copied_elements += (2 * n) as u64;
            self.pencil
                .apply_product_kernel(fhx, basis, &mut report.check_kernels);
            self.pencil
                .apply_product_kernel(fhp, basis, &mut report.check_kernels);
            for i in 0..n {
                let a = (hx[i] - fhp[i]) * self.inverse_sixteen;
                let fa = (fhx[i] - hp[i]) * self.inverse_sixteen;
                hx[i] = fa;
                hp[i] = a;
            }
            report.repair_arithmetic.additions_or_subtractions += (2 * n) as u64;
            report.repair_arithmetic.constant_multiplications += (2 * n) as u64;
        }

        // Synthesize Fa-P_beta a together across the sixteen derived rows.
        report.correction = self.pencil.apply_five_query_correction(
            checks,
            phased,
            &mut shared_workspace[..self.pencil.correction_workspace_len()],
            basis,
        )?;
        for (value, &correction) in output.iter_mut().zip(phased.iter()) {
            *value += correction;
        }
        report.repair_arithmetic.additions_or_subtractions += batch as u64;
        if basis == KernelBasis::Partial {
            for row in output.chunks_exact_mut(n) {
                self.pencil
                    .apply_basis_change(row, &mut report.basis_changes);
            }
        }

        // Reuse the now-dead phased input for the final monomial map.
        for (dst, src) in phased.chunks_exact_mut(n).zip(output.chunks_exact(n)) {
            for (i, dst) in dst.iter_mut().enumerate() {
                *dst = src[self.exchange_halves(i)] * self.walsh_scales[self.parity(i)];
            }
        }
        report.monomial_arithmetic.constant_multiplications += batch as u64;
        report.wrapper_index_permutations += batch as u64;
        output.copy_from_slice(phased);
        report.ordinary_copied_elements += batch as u64;
        Ok(report)
    }
}
