//! An executable, fully routed five-query instance of the paper's Hermite repair.
//!
//! This bounded reference implements one Walsh template, including the shared
//! endpoints. It does not satisfy the finite saving inequality. It is neither a
//! cyclic NTT nor an implementation of the paper's full saving recursion.
//! Source: openai/math, revision 3344da59991ed94f9ba711217b29c1d760badfa6,
//! November 24, 2026 finite Fourier manuscript, repair.tex and kernel.tex.

use crate::paper_routing::{walsh_stage, LABELS};
pub use crate::paper_routing::{RoutedPencil, RoutingCounters, RoutingError};
use crate::{FieldElem, Fp};
use serde::Serialize;
use std::{error::Error, fmt, mem::size_of};

const M: usize = 5;
const ROWS: usize = 16;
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

/// Executed field arithmetic outside routed pencils. Array movement is separate.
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
    pub pencil_applications: u64,
    pub routing: RoutingCounters,
    pub predictor_arithmetic: Arithmetic,
    pub repair_arithmetic: Arithmetic,
    pub spectral_arithmetic: Arithmetic,
    pub monomial_arithmetic: Arithmetic,
    pub spectral_conversions: u64,
    pub spectral_axis_calls: u64,
    pub spectral_axis_fibers: u64,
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
        self.routing.axis_calls + self.spectral_axis_calls
    }

    pub fn field_operations_total(&self) -> u64 {
        self.routing.field_operations()
            + self.predictor_arithmetic.operations()
            + self.repair_arithmetic.operations()
            + self.spectral_arithmetic.operations()
            + self.monomial_arithmetic.operations()
    }

    /// A necessary condition for ANY exponent theta<1, before padding costs.
    pub fn has_strict_call_saving(&self) -> bool {
        self.axis_calls_total() < self.direct_axis_calls
    }
}

/// Four routing labels, sixteen independent shift representatives per label.
///
/// The fixed input cap admits f=1 (64 rows of length 4096). Validation precedes
/// allocation and output mutation. The loop structure is width-parametric, but
/// a larger instance requires a separate, explicit resource-budget decision.
pub struct FiveQueryTemplate {
    pencil: RoutedPencil,
    coefficients: Vec<Fp>,
    predictor_scales: [Fp; ROWS],
    inv_two: Fp,
    inv_n: Fp,
    table_scale: Fp,
    walsh_scales: [Fp; 2],
}

impl FiveQueryTemplate {
    pub fn new(child_width: usize) -> Result<Self, PaperError> {
        let bits = AXES.checked_mul(child_width);
        let n = bits
            .and_then(|b| u32::try_from(b).ok())
            .and_then(|b| 1usize.checked_shl(b));
        let input = n.and_then(|n| n.checked_mul(ROWS * LABELS));
        if child_width == 0 || input.is_none_or(|n| n > INPUT_LIMIT) {
            return Err(PaperError::InputBudget { child_width });
        }
        let pencil = RoutedPencil::new(M, child_width, ROWS)?;
        let inv_two = Fp::from_u64(2).inv();
        let inv_six = Fp::from_u64(6).inv();
        let mut coefficients = vec![Fp::ONE; M * ROWS];
        for j in 0..M {
            for beta in 0..ROWS {
                if beta >> j & 1 != 0 {
                    coefficients[j * ROWS + beta] = -Fp::ONE;
                }
            }
        }
        let predictor_scales = std::array::from_fn(|beta| {
            if beta.count_ones() % 2 == 0 {
                inv_six
            } else {
                -inv_six
            }
        });
        let walsh_scale = Fp::from_u64(1u64 << ((M + 1) * child_width));
        Ok(Self {
            inv_n: Fp::from_u64(pencil.row_len() as u64).inv(),
            pencil,
            coefficients,
            predictor_scales,
            inv_two,
            table_scale: Fp::from_u64(13) * inv_two,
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

    /// Six complete batches, two check rows per label, and routing workspace.
    /// No field-array allocation occurs in apply.
    pub fn workspace_len(&self) -> usize {
        6 * self.input_len() + 2 * LABELS * self.row_len() + self.pencil.workspace_len()
    }

    pub fn plan_payload_bytes(&self) -> usize {
        self.pencil.plan_payload_bytes() + (self.coefficients.len() + ROWS + 5) * size_of::<Fp>()
    }

    /// One-time field-constant preparation, separate from application counts.
    /// An inversion is recorded as one inversion, not expanded into its
    /// implementation's multiplication chain. Integer indexing is not included.
    pub fn setup_counts(&self) -> RoutingCounters {
        let mut counts = self.pencil.setup_counts();
        counts.field_inversions += 3;
        counts.field_multiplications += 1;
        counts.field_negations += (0..M)
            .map(|j| (0..ROWS).filter(|beta| beta >> j & 1 != 0).count() as u64)
            .sum::<u64>()
            + (ROWS / 2 + 1) as u64;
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

    fn predictor(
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

    fn spectral(&self, row: &mut [Fp], inverse: bool, report: &mut TemplateReport) {
        let mut stride = 1;
        while stride < row.len() {
            walsh_stage(row, stride);
            report.spectral_arithmetic.additions_or_subtractions += row.len() as u64;
            stride *= 2;
        }
        if inverse {
            for value in row.iter_mut() {
                *value *= self.inv_n;
            }
            report.spectral_arithmetic.constant_multiplications += row.len() as u64;
        }
        report.spectral_conversions += 1;
        report.spectral_axis_calls += AXES as u64;
        report.spectral_axis_fibers += (AXES * row.len() / (1 << self.child_width())) as u64;
    }

    /// Apply the unnormalized Walsh transform independently to all 64 rows.
    /// The direct transform is used only by external verification, never here.
    /// The check-row spectral conversions are part of the paper repair and are
    /// charged as shorter-axis calls, including inverse normalization.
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
        let (first, rest) = rest.split_at_mut(batch);
        let (power, rest) = rest.split_at_mut(batch);
        let (lift, rest) = rest.split_at_mut(batch);
        let (scratch_one, rest) = rest.split_at_mut(batch);
        let (scratch_two, rest) = rest.split_at_mut(batch);
        let (checks, routing_workspace) = rest.split_at_mut(2 * LABELS * n);
        let mut report = TemplateReport {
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
        self.predictor(
            phased,
            first,
            scratch_one,
            scratch_two,
            routing_workspace,
            &mut report,
        )?;

        // H_check=(1,...,1), so each label has two check rows.
        for label in 0..LABELS {
            let check_offset = 2 * label * n;
            let (hx, hp) = checks[check_offset..check_offset + 2 * n].split_at_mut(n);
            let begin = label * ROWS * n;
            hx.copy_from_slice(&phased[begin..begin + n]);
            hp.copy_from_slice(&first[begin..begin + n]);
            report.ordinary_copied_elements += (2 * n) as u64;
            for r in 1..ROWS {
                for i in 0..n {
                    hx[i] += phased[begin + r * n + i];
                    hp[i] += first[begin + r * n + i];
                }
            }
            report.repair_arithmetic.additions_or_subtractions += (2 * (ROWS - 1) * n) as u64;
            self.spectral(hx, false, &mut report);
            self.spectral(hp, false, &mut report);
            for i in 0..n {
                let negative = self.parity(i) != 0;
                let z_hp = if negative { -hp[i] } else { hp[i] };
                let a = (z_hp - hx[i]) * self.table_scale;
                hp[i] = a;
                hx[i] = if negative { -a } else { a };
                report.repair_arithmetic.negations += if negative { 2 } else { 0 };
            }
            report.repair_arithmetic.additions_or_subtractions += n as u64;
            report.repair_arithmetic.constant_multiplications += n as u64;
            self.spectral(hx, true, &mut report);
            self.spectral(hp, true, &mut report);
        }

        self.predictor(
            first,
            power,
            scratch_one,
            scratch_two,
            routing_workspace,
            &mut report,
        )?;
        self.predictor(
            power,
            output,
            scratch_one,
            scratch_two,
            routing_workspace,
            &mut report,
        )?;
        let three = Fp::from_u64(3);
        for (dst, &px) in output.iter_mut().zip(first.iter()) {
            *dst = (three * px - *dst) * self.inv_two;
        }
        report.repair_arithmetic.additions_or_subtractions += batch as u64;
        report.repair_arithmetic.constant_multiplications += (2 * batch) as u64;

        for label in 0..LABELS {
            let a = &checks[(2 * label + 1) * n..(2 * label + 2) * n];
            for r in 0..ROWS {
                lift[(label * ROWS + r) * n..(label * ROWS + r + 1) * n].copy_from_slice(a);
            }
        }
        report.ordinary_copied_elements += batch as u64;
        self.predictor(
            lift,
            power,
            scratch_one,
            scratch_two,
            routing_workspace,
            &mut report,
        )?;
        for label in 0..LABELS {
            let fz = &checks[2 * label * n..(2 * label + 1) * n];
            for r in 0..ROWS {
                let begin = (label * ROWS + r) * n;
                for i in 0..n {
                    output[begin + i] = output[begin + i] - power[begin + i] + fz[i];
                }
            }
        }
        report.repair_arithmetic.additions_or_subtractions += (2 * batch) as u64;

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
