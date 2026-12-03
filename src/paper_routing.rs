//! Executable binary endpoint/rectangle routing for the four labels in `{0,1}^2`.
//!
//! Source: `kernel.tex`, "Sharing the queries of a pencil" and "The endpoint
//! Fourier transforms", in the November 24, 2026 finite Fourier preprint, pinned
//! at <https://github.com/openai/math/tree/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026>.
//! This bounded specialization executes the routing identity in ordinary array
//! coordinates. Its Walsh calls act only on individual width-`f` axes. It does
//! not evaluate the pencil by a full-row spectral conversion.

use crate::{FieldElem, Fp};
use serde::Serialize;
use std::{error::Error, fmt, mem::size_of};

pub(crate) const LABELS: usize = 4;
const MAX_ARRAY_BITS: usize = 24;

/// Errors are checked before any output or workspace entry is changed.
#[derive(Clone, Debug, Eq, PartialEq)]
pub enum RoutingError {
    InvalidParameters {
        queries: usize,
        child_width: usize,
        rows: usize,
    },
    ArrayTooLarge {
        bits: usize,
        maximum: usize,
    },
    SizeOverflow,
    BufferLength {
        buffer: &'static str,
        expected: usize,
        actual: usize,
    },
}

impl fmt::Display for RoutingError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidParameters {
                queries,
                child_width,
                rows,
            } => write!(
                formatter,
                "routing requires positive odd m, positive child width and rows; got m={queries}, f={child_width}, rows={rows}"
            ),
            Self::ArrayTooLarge { bits, maximum } => write!(
                formatter,
                "routing array has {bits} bits, exceeding the bounded implementation cap of {maximum}"
            ),
            Self::SizeOverflow => write!(formatter, "routing size or operation count overflow"),
            Self::BufferLength {
                buffer,
                expected,
                actual,
            } => write!(
                formatter,
                "routing {buffer} length {actual}, expected {expected}"
            ),
        }
    }
}

impl Error for RoutingError {}

/// Exact counts of the operations actually executed by this implementation.
///
/// An axis call applies the unnormalized width-`f` Walsh transform to every
/// fiber of one work row. Its arithmetic is included in `axis_field_additions`;
/// calls and fibers are descriptive counts, not additional field operations.
/// Subtractions count as additions. `field_multiplications` includes all
/// normalization and row-coefficient multiplications, even multiplication by
/// zero or one. Negations count separately. Applying a plan uses no inversions.
///
/// `index_permutations` counts evaluations of an address permutation, including
/// fixed addresses, rather than machine instructions. `copied_elements` counts
/// field entries copied or moved by swaps; arithmetic assignments and zero
/// fills are excluded. `workspace_elements` is the reusable workspace payload,
/// excluding caller-owned input, output and coefficient buffers and plan data.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq, Serialize)]
pub struct RoutingCounters {
    pub charged_axis_calls: u64,
    pub free_source_axis_calls: u64,
    pub free_destination_axis_calls: u64,
    pub axis_calls: u64,
    pub axis_fibers: u64,
    pub axis_field_additions: u64,
    pub pointwise_field_additions: u64,
    pub field_multiplications: u64,
    pub field_negations: u64,
    pub field_inversions: u64,
    pub index_permutations: u64,
    pub copied_elements: u64,
    pub zeroed_elements: u64,
    pub workspace_elements: usize,
}

impl RoutingCounters {
    pub fn total_field_additions(&self) -> u64 {
        self.axis_field_additions + self.pointwise_field_additions
    }

    /// Each addition/subtraction, multiplication, negation or inversion is one
    /// operation here. This is a ledger, not an equal-cost timing model.
    pub fn field_operations(&self) -> u64 {
        self.total_field_additions()
            + self.field_multiplications
            + self.field_negations
            + self.field_inversions
    }

    /// Sums execution counts and takes the maximum workspace payload, for
    /// successive applications that reuse their workspace.
    pub fn accumulate(&mut self, other: &Self) {
        self.charged_axis_calls += other.charged_axis_calls;
        self.free_source_axis_calls += other.free_source_axis_calls;
        self.free_destination_axis_calls += other.free_destination_axis_calls;
        self.axis_calls += other.axis_calls;
        self.axis_fibers += other.axis_fibers;
        self.axis_field_additions += other.axis_field_additions;
        self.pointwise_field_additions += other.pointwise_field_additions;
        self.field_multiplications += other.field_multiplications;
        self.field_negations += other.field_negations;
        self.field_inversions += other.field_inversions;
        self.index_permutations += other.index_permutations;
        self.copied_elements += other.copied_elements;
        self.zeroed_elements += other.zeroed_elements;
        self.workspace_elements = self.workspace_elements.max(other.workspace_elements);
    }
}

#[derive(Clone, Copy)]
enum Endpoint {
    Charged,
    FreeSource,
    FreeDestination,
}

/// A diagonal-row pencil `sum_j B_j tensor Q_j` on four independent labels.
///
/// Each label has `rows` arrays. An array has `A=2(m+1)` axes: the first half
/// `X_0,...,X_m`, then `Z_0,...,Z_m`. Axis `m` in each half is the shared
/// auxiliary axis. Every axis occupies `f` consecutive address bits, with the
/// first axis least significant. The row length is `2^(A*f)`; buffers are
/// label-major, then row-major, then address-major. Coefficients are query-major
/// (`coefficients[j*rows+r]`). They may differ on every row but are the same at
/// all four labels.
///
/// `Q_j` has spectral multiplier
/// `(-1)^(dot(X_j,Z_j)+dot(X_m,Z_m))`. Labels have directions
/// `d_v=e_parity(v)`, whose Gram matrix is `1-HammingDistance(v,w) mod 2`.
/// Four charged rectangles fix one coordinate bit, each with weight `1/2`.
/// Eight ordered distance-one singleton rectangles have weight `-1/2`.
/// Their weighted incidence matrices sum to the identity on labels.
///
/// For opposite-parity labels, the ordinary transfer is
/// `Q_aux * swap(j,aux) * Q_aux`. The source and destination `Q_aux` each use
/// two auxiliary-axis calls, independent of `j`. This implementation also
/// shares those endpoints across the two free rectangles incident to a label:
/// four source endpoints and four destination endpoints are executed per row.
/// Actual calls are `16*m*rows` charged plus `16*rows` free. Executing each
/// free rectangle separately would instead use `32*rows` free calls.
///
/// This is a small, exact instance of the paper's routing mechanism. The fixed
/// `L=q=2` choice does not itself establish a saving recursive template.
pub struct RoutedPencil {
    m: usize,
    f: usize,
    rows: usize,
    axes: usize,
    row_len: usize,
    label_len: usize,
    input_len: usize,
    coefficient_len: usize,
    workspace_len: usize,
    axis_mask: usize,
    half: Fp,
    inverse_axis_len: Fp,
    negative_inverse_axis_len: Fp,
}

impl RoutedPencil {
    pub fn new(m: usize, f: usize, rows: usize) -> Result<Self, RoutingError> {
        if m == 0 || m.is_multiple_of(2) || f == 0 || rows == 0 {
            return Err(RoutingError::InvalidParameters {
                queries: m,
                child_width: f,
                rows,
            });
        }
        let axes = m
            .checked_add(1)
            .and_then(|half_axes| half_axes.checked_mul(2))
            .ok_or(RoutingError::SizeOverflow)?;
        let bits = axes.checked_mul(f).ok_or(RoutingError::SizeOverflow)?;
        if bits > MAX_ARRAY_BITS {
            return Err(RoutingError::ArrayTooLarge {
                bits,
                maximum: MAX_ARRAY_BITS,
            });
        }
        let row_len = 1usize << bits;
        let label_len = rows
            .checked_mul(row_len)
            .ok_or(RoutingError::SizeOverflow)?;
        let input_len = LABELS
            .checked_mul(label_len)
            .ok_or(RoutingError::SizeOverflow)?;
        let coefficient_len = m.checked_mul(rows).ok_or(RoutingError::SizeOverflow)?;
        let workspace_len = (LABELS + 1)
            .checked_mul(label_len)
            .and_then(|arrays| coefficient_len.checked_mul(2)?.checked_add(arrays))
            .ok_or(RoutingError::SizeOverflow)?;
        // The bound covers each individual ledger count and their field sum.
        // Checking it here keeps the counter updates inside apply infallible.
        if (label_len as u128) * 256 * (m as u128 + 1) * (f as u128 + 1) > u64::MAX as u128 {
            return Err(RoutingError::SizeOverflow);
        }
        let half = Fp::new(2).inv();
        let mut inverse_axis_len = Fp::ONE;
        for _ in 0..f {
            inverse_axis_len *= half;
        }
        let negative_inverse_axis_len = -inverse_axis_len;
        Ok(Self {
            m,
            f,
            rows,
            axes,
            row_len,
            label_len,
            input_len,
            coefficient_len,
            workspace_len,
            axis_mask: (1usize << f) - 1,
            half,
            inverse_axis_len,
            negative_inverse_axis_len,
        })
    }

    pub fn m(&self) -> usize {
        self.m
    }

    pub fn child_width(&self) -> usize {
        self.f
    }

    pub fn rows(&self) -> usize {
        self.rows
    }

    pub fn axes(&self) -> usize {
        self.axes
    }

    pub fn row_len(&self) -> usize {
        self.row_len
    }

    pub fn input_len(&self) -> usize {
        self.input_len
    }

    pub fn coefficient_len(&self) -> usize {
        self.coefficient_len
    }

    /// Four cached source endpoints, one temporary label, and two coefficient
    /// tables of `m*rows` entries. There are no allocations inside apply.
    pub fn workspace_len(&self) -> usize {
        self.workspace_len
    }

    /// Retained field constants only; excludes scalar metadata and allocator
    /// overhead. The plan has no heap allocations or retained array tables.
    pub fn plan_payload_bytes(&self) -> usize {
        3 * size_of::<Fp>()
    }

    pub fn setup_counts(&self) -> RoutingCounters {
        RoutingCounters {
            field_multiplications: self.f as u64,
            field_negations: 1,
            field_inversions: 1,
            ..RoutingCounters::default()
        }
    }

    pub fn charged_axis_calls(&self) -> u64 {
        16 * self.m as u64 * self.rows as u64
    }

    pub fn free_endpoint_axis_calls(&self) -> u64 {
        16 * self.rows as u64
    }

    pub fn literal_free_axis_calls(&self) -> u64 {
        32 * self.rows as u64
    }

    /// Overwrites the output with the pencil result, preserving input and
    /// coefficients. Workspace contents are arbitrary on entry and unspecified
    /// on return. All buffer validation precedes every mutation.
    pub fn apply_diagonal(
        &self,
        input: &[Fp],
        coefficients: &[Fp],
        output: &mut [Fp],
        workspace: &mut [Fp],
    ) -> Result<RoutingCounters, RoutingError> {
        for (buffer, actual, expected) in [
            ("input", input.len(), self.input_len),
            ("coefficients", coefficients.len(), self.coefficient_len),
            ("output", output.len(), self.input_len),
            ("workspace", workspace.len(), self.workspace_len),
        ] {
            if actual != expected {
                return Err(RoutingError::BufferLength {
                    buffer,
                    expected,
                    actual,
                });
            }
        }

        let mut counts = RoutingCounters {
            workspace_elements: self.workspace_len,
            ..RoutingCounters::default()
        };
        let (source_cache, rest) = workspace.split_at_mut(self.input_len);
        let (temporary, scaled_coefficients) = rest.split_at_mut(self.label_len);
        let (charged_coefficients, free_coefficients) =
            scaled_coefficients.split_at_mut(self.coefficient_len);
        for ((charged, free), coefficient) in charged_coefficients
            .iter_mut()
            .zip(free_coefficients.iter_mut())
            .zip(coefficients)
        {
            *charged = self.half * *coefficient;
            *free = -*charged;
        }
        counts.field_multiplications += self.coefficient_len as u64;
        counts.field_negations += self.coefficient_len as u64;
        output.fill(Fp::ZERO);
        counts.zeroed_elements += self.input_len as u64;

        self.charged_rectangles(input, charged_coefficients, output, temporary, &mut counts);
        self.free_rectangles(
            input,
            free_coefficients,
            output,
            source_cache,
            temporary,
            &mut counts,
        );
        Ok(counts)
    }

    fn charged_rectangles(
        &self,
        input: &[Fp],
        coefficients: &[Fp],
        output: &mut [Fp],
        temporary: &mut [Fp],
        counts: &mut RoutingCounters,
    ) {
        for bit in 0..2 {
            for value in 0..2 {
                // Fixing bit 0 gives {0,2} or {1,3}; fixing bit 1 gives
                // {0,1} or {2,3}. Each set has both direction parities.
                let first = value << bit;
                let second = first | (1 << (1 - bit));
                let labels = [first, second];
                for query in 0..self.m {
                    for row in 0..self.rows {
                        let row_offset = row * self.row_len;
                        let work = &mut temporary[row_offset..row_offset + self.row_len];
                        for (source_number, &source) in labels.iter().enumerate() {
                            let input_offset = source * self.label_len + row_offset;
                            let source_row = &input[input_offset..input_offset + self.row_len];
                            let odd = label_parity(source) != 0;
                            for (address, &element) in source_row.iter().enumerate() {
                                let common = if odd {
                                    self.swap_query_auxiliary(address, query)
                                } else {
                                    address
                                };
                                if source_number == 0 {
                                    work[common] = element;
                                } else {
                                    work[common] += element;
                                }
                            }
                            if odd {
                                counts.index_permutations += self.row_len as u64;
                            }
                        }
                        counts.copied_elements += self.row_len as u64;
                        counts.pointwise_field_additions += self.row_len as u64;

                        // K is the tensor product of the pair kernels in the
                        // distinguished and auxiliary common directions.
                        self.pair_kernel(work, query, Endpoint::Charged, counts);
                        self.pair_kernel(work, self.m, Endpoint::Charged, counts);

                        let coefficient = coefficients[query * self.rows + row];
                        for &destination in &labels {
                            let output_offset = destination * self.label_len + row_offset;
                            let destination_row =
                                &mut output[output_offset..output_offset + self.row_len];
                            let odd = label_parity(destination) != 0;
                            for (address, element) in destination_row.iter_mut().enumerate() {
                                let common = if odd {
                                    self.swap_query_auxiliary(address, query)
                                } else {
                                    address
                                };
                                *element += coefficient * work[common];
                            }
                            counts.field_multiplications += self.row_len as u64;
                            counts.pointwise_field_additions += self.row_len as u64;
                            if odd {
                                counts.index_permutations += self.row_len as u64;
                            }
                        }
                    }
                }
            }
        }
    }

    fn free_rectangles(
        &self,
        input: &[Fp],
        coefficients: &[Fp],
        output: &mut [Fp],
        source_cache: &mut [Fp],
        temporary: &mut [Fp],
        counts: &mut RoutingCounters,
    ) {
        // Both outgoing free rectangles of a source have the same endpoint.
        // Cache it once for every label and repair row, before the query loop.
        source_cache.copy_from_slice(input);
        counts.copied_elements += self.input_len as u64;
        for source_row in source_cache.chunks_exact_mut(self.row_len) {
            self.pair_kernel(source_row, self.m, Endpoint::FreeSource, counts);
        }

        for destination in 0..LABELS {
            temporary.fill(Fp::ZERO);
            counts.zeroed_elements += self.label_len as u64;
            for bit in 0..2 {
                let source = destination ^ (1 << bit);
                for query in 0..self.m {
                    for row in 0..self.rows {
                        let row_offset = row * self.row_len;
                        let input_offset = source * self.label_len + row_offset;
                        let source_row = &source_cache[input_offset..input_offset + self.row_len];
                        let work = &mut temporary[row_offset..row_offset + self.row_len];
                        let coefficient = coefficients[query * self.rows + row];
                        // This monomial transfer exchanges distinguished and
                        // auxiliary directions in both halves. Spectators keep
                        // their addresses. B_j is applied between endpoints.
                        for (address, element) in work.iter_mut().enumerate() {
                            let from = self.swap_query_auxiliary(address, query);
                            *element += coefficient * source_row[from];
                        }
                        counts.index_permutations += self.row_len as u64;
                        counts.field_multiplications += self.row_len as u64;
                        counts.pointwise_field_additions += self.row_len as u64;
                    }
                }
            }
            // Sum every incident free rectangle and every query before the
            // destination endpoint. Its two auxiliary transforms are shared.
            for work in temporary.chunks_exact_mut(self.row_len) {
                self.pair_kernel(work, self.m, Endpoint::FreeDestination, counts);
            }
            let start = destination * self.label_len;
            for (element, &contribution) in output[start..start + self.label_len]
                .iter_mut()
                .zip(temporary.iter())
            {
                *element += contribution;
            }
            counts.pointwise_field_additions += self.label_len as u64;
        }
    }

    /// In ordinary coordinates the one-pair kernel is
    /// `2^-f (-1)^dot(x-s,t-y)`. Factoring its initial and final chirps gives
    /// `2^-f D_chirp * swap_halves * (Walsh_X tensor Walsh_Z) * D_chirp`.
    /// Only the specified pair of axes is touched; the other axes are fibers.
    fn pair_kernel(
        &self,
        values: &mut [Fp],
        pair: usize,
        endpoint: Endpoint,
        counts: &mut RoutingCounters,
    ) {
        let x_axis = pair;
        let z_axis = self.m + 1 + pair;
        let x_shift = x_axis * self.f;
        let z_shift = z_axis * self.f;
        for (address, element) in values.iter_mut().enumerate() {
            if self.pair_phase(address, x_shift, z_shift) {
                *element = -*element;
                counts.field_negations += 1;
            }
        }
        self.axis_transform(values, x_axis, endpoint, counts);
        self.axis_transform(values, z_axis, endpoint, counts);
        for address in 0..self.row_len {
            let exchanged = swap_axis_fields(address, x_shift, z_shift, self.axis_mask);
            if address < exchanged {
                values.swap(address, exchanged);
                counts.copied_elements += 2;
            }
        }
        counts.index_permutations += self.row_len as u64;
        for (address, element) in values.iter_mut().enumerate() {
            let factor = if self.pair_phase(address, x_shift, z_shift) {
                self.negative_inverse_axis_len
            } else {
                self.inverse_axis_len
            };
            *element *= factor;
        }
        counts.field_multiplications += self.row_len as u64;
    }

    fn pair_phase(&self, address: usize, x_shift: usize, z_shift: usize) -> bool {
        let x = (address >> x_shift) & self.axis_mask;
        let z = (address >> z_shift) & self.axis_mask;
        !(x & z).count_ones().is_multiple_of(2)
    }

    fn axis_transform(
        &self,
        values: &mut [Fp],
        axis: usize,
        endpoint: Endpoint,
        counts: &mut RoutingCounters,
    ) {
        for bit in axis * self.f..(axis + 1) * self.f {
            let stride = 1usize << bit;
            walsh_stage(values, stride);
        }
        counts.axis_calls += 1;
        counts.axis_fibers += (self.row_len / (self.axis_mask + 1)) as u64;
        counts.axis_field_additions += (self.row_len * self.f) as u64;
        match endpoint {
            Endpoint::Charged => counts.charged_axis_calls += 1,
            Endpoint::FreeSource => counts.free_source_axis_calls += 1,
            Endpoint::FreeDestination => counts.free_destination_axis_calls += 1,
        }
    }

    fn swap_query_auxiliary(&self, address: usize, query: usize) -> usize {
        let first = swap_axis_fields(address, query * self.f, self.m * self.f, self.axis_mask);
        swap_axis_fields(
            first,
            (self.m + 1 + query) * self.f,
            (2 * self.m + 1) * self.f,
            self.axis_mask,
        )
    }
}

fn label_parity(label: usize) -> u32 {
    label.count_ones() % 2
}

/// One production butterfly stage. Independent test oracles do not use it.
pub(crate) fn walsh_stage(values: &mut [Fp], stride: usize) {
    for block in values.chunks_exact_mut(2 * stride) {
        let (low, high) = block.split_at_mut(stride);
        for (left, right) in low.iter_mut().zip(high) {
            let a = *left;
            let b = *right;
            *left = a + b;
            *right = a - b;
        }
    }
}

fn swap_axis_fields(address: usize, first: usize, second: usize, mask: usize) -> usize {
    let difference = ((address >> first) ^ (address >> second)) & mask;
    address ^ (difference << first) ^ (difference << second)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn synthetic(length: usize, seed: u64) -> Vec<Fp> {
        let mut state = seed;
        (0..length)
            .map(|_| {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                Fp::from_u64(state)
            })
            .collect()
    }

    // Independent full-row Walsh oracle. It deliberately uses neither the
    // production pair kernel nor its chirps, address permutations or axis calls.
    fn oracle_walsh(values: &mut [Fp]) {
        let mut half = 1;
        while half < values.len() {
            for start in (0..values.len()).step_by(2 * half) {
                for offset in 0..half {
                    let left = values[start + offset];
                    let right = values[start + offset + half];
                    values[start + offset] = left + right;
                    values[start + offset + half] = left - right;
                }
            }
            half *= 2;
        }
    }

    fn spectral_reference(plan: &RoutedPencil, input: &[Fp], coefficients: &[Fp]) -> Vec<Fp> {
        let mut result = vec![Fp::ZERO; input.len()];
        let inverse_n = Fp::from_u64(plan.row_len as u64).inv();
        for label in 0..LABELS {
            for row in 0..plan.rows {
                let start = label * plan.label_len + row * plan.row_len;
                let mut spectrum = input[start..start + plan.row_len].to_vec();
                oracle_walsh(&mut spectrum);
                for (frequency, value) in spectrum.iter_mut().enumerate() {
                    let mut multiplier = Fp::ZERO;
                    for query in 0..plan.m {
                        let mut exponent = 0;
                        for column in 0..plan.f {
                            for pair in [query, plan.m] {
                                let x_bit = (frequency >> (pair * plan.f + column)) & 1;
                                let z_bit =
                                    (frequency >> ((plan.m + 1 + pair) * plan.f + column)) & 1;
                                exponent ^= x_bit & z_bit;
                            }
                        }
                        let coefficient = coefficients[query * plan.rows + row];
                        multiplier += if exponent == 0 {
                            coefficient
                        } else {
                            -coefficient
                        };
                    }
                    *value *= multiplier;
                }
                oracle_walsh(&mut spectrum);
                for (destination, value) in
                    result[start..start + plan.row_len].iter_mut().zip(spectrum)
                {
                    *destination = value * inverse_n;
                }
            }
        }
        result
    }

    #[test]
    fn four_charged_and_eight_free_rectangles_sum_to_label_identity() {
        let half = Fp::new(2).inv();
        let mut free_rectangles = 0;
        for source in 0usize..LABELS {
            for destination in 0usize..LABELS {
                let mut incidence = Fp::ZERO;
                for bit in 0..2 {
                    if ((source >> bit) & 1) == ((destination >> bit) & 1) {
                        incidence += half;
                    }
                }
                let distance = (source ^ destination).count_ones();
                if distance == 1 {
                    incidence -= half;
                    free_rectangles += 1;
                    assert_ne!(label_parity(source), label_parity(destination));
                }
                let gram = u32::from(label_parity(source) == label_parity(destination));
                assert_eq!(gram, 1 ^ (distance % 2));
                assert_eq!(
                    incidence,
                    if source == destination {
                        Fp::ONE
                    } else {
                        Fp::ZERO
                    }
                );
            }
        }
        assert_eq!(free_rectangles, 8);
    }

    #[test]
    fn every_small_basis_input_has_exact_label_cancellation() {
        let plan = RoutedPencil::new(1, 1, 1).unwrap();
        let coefficients = [Fp::new(7)];
        let mut workspace = vec![Fp::ONE; plan.workspace_len()];
        for position in 0..plan.input_len() {
            let mut input = vec![Fp::ZERO; plan.input_len()];
            input[position] = Fp::ONE;
            let mut output = vec![Fp::ONE; plan.input_len()];
            plan.apply_diagonal(&input, &coefficients, &mut output, &mut workspace)
                .unwrap();
            assert_eq!(
                output,
                spectral_reference(&plan, &input, &coefficients),
                "basis position {position}"
            );
        }
    }

    #[test]
    fn routed_diagonal_pencils_match_independent_spectral_oracle() {
        for (m, f, rows) in [(1, 2, 2), (1, 3, 1), (3, 1, 3), (5, 1, 2)] {
            let plan = RoutedPencil::new(m, f, rows).unwrap();
            let mut workspace = vec![Fp::ONE; plan.workspace_len()];
            for seed in [0, 37] {
                let input = synthetic(plan.input_len(), seed);
                let coefficients = synthetic(plan.coefficient_len(), seed + 3);
                let expected = spectral_reference(&plan, &input, &coefficients);
                let mut output = vec![Fp::ONE; plan.input_len()];
                plan.apply_diagonal(&input, &coefficients, &mut output, &mut workspace)
                    .unwrap();
                assert_eq!(output, expected, "m={m}, f={f}, rows={rows}, seed={seed}");
            }
        }
    }

    #[test]
    fn zero_and_distinct_row_coefficients_do_not_mix_repair_rows() {
        let plan = RoutedPencil::new(3, 1, 2).unwrap();
        let input = synthetic(plan.input_len(), 19);
        let mut coefficients = vec![Fp::ZERO; plan.coefficient_len()];
        coefficients[3] = -Fp::ONE;
        let mut output = vec![Fp::ONE; plan.input_len()];
        let mut workspace = vec![Fp::ONE; plan.workspace_len()];
        plan.apply_diagonal(&input, &coefficients, &mut output, &mut workspace)
            .unwrap();
        assert_eq!(output, spectral_reference(&plan, &input, &coefficients));
        for label in 0..LABELS {
            let start = label * plan.label_len;
            assert!(output[start..start + plan.row_len]
                .iter()
                .all(|value| *value == Fp::ZERO));
        }
    }

    #[test]
    fn operation_ledger_matches_executed_loops_and_endpoint_reuse() {
        for (m, f, rows) in [(1, 2, 2), (3, 1, 2), (5, 1, 1)] {
            let plan = RoutedPencil::new(m, f, rows).unwrap();
            let input = synthetic(plan.input_len(), 23);
            let coefficients = synthetic(plan.coefficient_len(), 29);
            let mut output = vec![Fp::ZERO; plan.input_len()];
            let mut workspace = vec![Fp::ZERO; plan.workspace_len()];
            let actual = plan
                .apply_diagonal(&input, &coefficients, &mut output, &mut workspace)
                .unwrap();
            let m = m as u64;
            let r = rows as u64;
            let n = plan.row_len as u64;
            let width = 1u64 << f;
            let pair_kernels = 8 * r * (m + 1);
            assert_eq!(actual.charged_axis_calls, 16 * m * r);
            assert_eq!(actual.free_source_axis_calls, 8 * r);
            assert_eq!(actual.free_destination_axis_calls, 8 * r);
            assert_eq!(actual.axis_calls, 16 * r * (m + 1));
            assert_eq!(actual.axis_fibers, actual.axis_calls * n / width);
            assert_eq!(
                actual.axis_field_additions,
                actual.axis_calls * n * f as u64
            );
            assert_eq!(actual.pointwise_field_additions, (20 * m + 4) * r * n);
            assert_eq!(actual.field_multiplications, (24 * m + 8) * r * n + m * r);
            assert_eq!(
                actual.field_negations,
                pair_kernels * (n / 2 - n / (2 * width)) + m * r
            );
            assert_eq!(actual.field_inversions, 0);
            assert_eq!(actual.index_permutations, (24 * m + 8) * r * n);
            assert_eq!(
                actual.copied_elements,
                4 * r * (m + 1) * n + pair_kernels * (n - n / width)
            );
            assert_eq!(actual.zeroed_elements, 8 * r * n);
            assert_eq!(
                actual.workspace_elements,
                5 * rows * plan.row_len + 2 * m as usize * rows
            );
            assert_eq!(actual.charged_axis_calls, plan.charged_axis_calls());
            assert_eq!(
                actual.free_source_axis_calls + actual.free_destination_axis_calls,
                plan.free_endpoint_axis_calls()
            );
            assert_eq!(
                plan.literal_free_axis_calls(),
                2 * plan.free_endpoint_axis_calls()
            );

            let mut aggregate = actual;
            aggregate.accumulate(&actual);
            assert_eq!(aggregate.axis_calls, 2 * actual.axis_calls);
            assert_eq!(aggregate.field_operations(), 2 * actual.field_operations());
            assert_eq!(aggregate.workspace_elements, actual.workspace_elements);
            let setup = plan.setup_counts();
            assert_eq!(setup.field_inversions, 1);
            assert_eq!(setup.field_multiplications, f as u64);
            assert_eq!(setup.field_negations, 1);
        }
    }

    #[test]
    fn invalid_parameters_and_lengths_are_rejected_before_mutation() {
        for parameters in [(0, 1, 1), (2, 1, 1), (1, 0, 1), (1, 1, 0)] {
            assert!(RoutedPencil::new(parameters.0, parameters.1, parameters.2).is_err());
        }
        assert!(RoutedPencil::new(13, 1, 1).is_err());
        assert!(RoutedPencil::new(usize::MAX, 1, 1).is_err());
        assert!(RoutedPencil::new(1, 1, usize::MAX).is_err());
        let plan = RoutedPencil::new(1, 1, 1).unwrap();
        let input = synthetic(plan.input_len(), 7);
        let coefficients = vec![Fp::new(3); plan.coefficient_len()];
        let mut output = vec![Fp::new(5); plan.input_len()];
        let mut workspace = vec![Fp::new(11); plan.workspace_len()];
        let saved_output = output.clone();
        let saved_workspace = workspace.clone();
        for invalid in 0..4 {
            let input_length = input.len() - usize::from(invalid == 0);
            let coefficient_length = coefficients.len() - usize::from(invalid == 1);
            let output_length = output.len() - usize::from(invalid == 2);
            let workspace_length = workspace.len() - usize::from(invalid == 3);
            assert!(plan
                .apply_diagonal(
                    &input[..input_length],
                    &coefficients[..coefficient_length],
                    &mut output[..output_length],
                    &mut workspace[..workspace_length],
                )
                .is_err());
            assert_eq!(output, saved_output);
            assert_eq!(workspace, saved_workspace);
        }
    }
}
