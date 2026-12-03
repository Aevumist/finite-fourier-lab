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
pub(crate) const FIVE_QUERY_COUNT: usize = 5;
pub(crate) const FIVE_QUERY_ROWS: usize = 1 << (FIVE_QUERY_COUNT - 1);
const MAX_ARRAY_BITS: usize = 24;
const PARTIAL_PAIR_MASK: usize = 0b10_1110;
const QUERY_SUBSET_MASK: usize = (1 << FIVE_QUERY_COUNT) - 1;
const AUXILIARY_PAIR_BIT: usize = 1 << FIVE_QUERY_COUNT;
const PARTIAL_QUERY_MASK: usize = PARTIAL_PAIR_MASK & QUERY_SUBSET_MASK;

/// The fixed partial basis transforms X_1, X_2, X_3 and X_5.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(crate) enum KernelBasis {
    Ordinary,
    Partial,
}

impl KernelBasis {
    pub(crate) fn transformed_axis_count(self) -> usize {
        match self {
            Self::Ordinary => 0,
            Self::Partial => PARTIAL_PAIR_MASK.count_ones() as usize,
        }
    }

    fn converts(self, pair: usize) -> bool {
        self == Self::Partial && PARTIAL_PAIR_MASK & (1 << pair) != 0
    }
}

/// Errors are checked before any output or workspace entry is changed.
#[derive(Clone, Debug, Eq, PartialEq)]
pub enum RoutingError {
    InvalidParameters {
        queries: usize,
        child_width: usize,
        rows: usize,
    },
    InvalidLiftParameters {
        queries: usize,
        rows: usize,
    },
    InvalidPredictorParameters {
        queries: usize,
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
            Self::InvalidLiftParameters { queries, rows } => write!(
                formatter,
                "five-query correction requires m=5 and 16 rows; got m={queries}, rows={rows}"
            ),
            Self::InvalidPredictorParameters { queries, rows } => write!(
                formatter,
                "symmetric predictor requires m=5 and 16 rows; got m={queries}, rows={rows}"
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
    /// Axis calls outside charged/free rectangles, including common basis changes.
    pub derived_axis_calls: u64,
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
        self.derived_axis_calls += other.derived_axis_calls;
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
    Derived,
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
/// Two charged rectangles use the pairs `{0,1}` and `{2,3}`, each with weight
/// `1`. Four ordered off-diagonal singleton rectangles within those pairs have
/// weight `-1`. Their incidence matrices sum to the identity on labels. This
/// specialized decomposition is not the manuscript's symmetric distance sum.
///
/// For opposite-parity labels, the ordinary transfer is
/// `Q_aux * swap(j,aux) * Q_aux`. The source and destination `Q_aux` each use
/// two auxiliary-axis calls, independent of `j`. Four source endpoints and four
/// destination endpoints are shared across queries for each repair row. Each
/// label has only one incident free rectangle, so there is no additional
/// across-rectangle endpoint saving. Actual calls are `8*m*rows` charged plus
/// `16*rows` free.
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
            .and_then(|arrays| coefficient_len.checked_add(arrays))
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

    /// Four cached source endpoints, one temporary label, and one negated
    /// coefficient table of `m*rows` entries. Apply does not allocate.
    pub fn workspace_len(&self) -> usize {
        self.workspace_len
    }

    /// Retained field constants only; excludes scalar metadata and allocator
    /// overhead. The plan has no heap allocations or retained array tables.
    pub fn plan_payload_bytes(&self) -> usize {
        2 * size_of::<Fp>()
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
        8 * self.m as u64 * self.rows as u64
    }

    pub fn free_endpoint_axis_calls(&self) -> u64 {
        16 * self.rows as u64
    }

    pub fn literal_free_axis_calls(&self) -> u64 {
        self.free_endpoint_axis_calls()
    }

    /// Three row buffers for the elementary-symmetric predictor recurrence.
    /// The caller's output holds the accumulated degree-one/degree-three sum.
    pub(crate) fn symmetric_predictor_workspace_len(&self) -> usize {
        3 * self.row_len
    }

    /// Apply the same five-query cubic predictor using its multilinear form.
    /// All 64 original input rows remain independent. No rectangle route or
    /// full-row spectral conversion is used by this ordinary-kernel control.
    ///
    /// Let `e_k` be the elementary symmetric operators in `sigma_j K_j`.
    /// Since `Q_j=U K_j` are commuting involutions, the cubic is
    /// `P_beta=-t_beta U(e_1+e_3)`. Scaled states
    /// `A=sigma_0 e_1 X`, `B=sigma_0 sigma_1 e_2 X`, and
    /// `C=sigma_0(e_1+e_3)X` avoid applying signs to copied rows. States that
    /// can no longer reach C are discarded. The five distinguished kernels
    /// occur 1, 2, 3, 2, and 1 times, followed by one auxiliary kernel.
    /// The schedule is uniform in the child width. In the ordinary basis each
    /// pair pays two width-f axis calls; a conjugated pair is a permutation.
    pub(crate) fn apply_five_query_predictor(
        &self,
        input: &[Fp],
        output: &mut [Fp],
        workspace: &mut [Fp],
        basis: KernelBasis,
    ) -> Result<RoutingCounters, RoutingError> {
        if self.m != FIVE_QUERY_COUNT || self.rows != FIVE_QUERY_ROWS {
            return Err(RoutingError::InvalidPredictorParameters {
                queries: self.m,
                rows: self.rows,
            });
        }
        for (buffer, actual, expected) in [
            ("predictor input", input.len(), self.input_len),
            ("predictor output", output.len(), self.input_len),
            (
                "predictor workspace",
                workspace.len(),
                self.symmetric_predictor_workspace_len(),
            ),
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
            workspace_elements: self.symmetric_predictor_workspace_len(),
            ..RoutingCounters::default()
        };
        let (first, rest) = workspace.split_at_mut(self.row_len);
        let (second, work) = rest.split_at_mut(self.row_len);
        for (row_index, (source, accumulated)) in input
            .chunks_exact(self.row_len)
            .zip(output.chunks_exact_mut(self.row_len))
            .enumerate()
        {
            let beta = row_index % self.rows;
            let sign_product_is_negative =
                |left: usize, right: usize| ((beta >> left) ^ (beta >> right)) & 1 != 0;
            let gamma_negative = sign_product_is_negative(0, 1);

            self.derived_pair_from(source, first, 0, basis, &mut counts);
            self.derived_pair_from(first, second, 1, basis, &mut counts);
            self.derived_pair_from(source, work, 1, basis, &mut counts);
            self.add_signed_row(first, work, gamma_negative, &mut counts);
            accumulated.copy_from_slice(first);
            counts.copied_elements += self.row_len as u64;

            for query in 2..FIVE_QUERY_COUNT {
                // C must see the old B, and B must see the old A.
                for ((destination, &x), &b) in work.iter_mut().zip(source).zip(second.iter()) {
                    *destination = if gamma_negative { x - b } else { x + b };
                }
                counts.pointwise_field_additions += self.row_len as u64;
                self.basis_pair_kernel(work, query, basis, &mut counts);
                self.add_signed_row(
                    accumulated,
                    work,
                    sign_product_is_negative(0, query),
                    &mut counts,
                );
                if query + 1 < FIVE_QUERY_COUNT {
                    self.derived_pair_from(first, work, query, basis, &mut counts);
                    self.add_signed_row(
                        second,
                        work,
                        sign_product_is_negative(1, query),
                        &mut counts,
                    );
                }
                if query + 2 < FIVE_QUERY_COUNT {
                    self.derived_pair_from(source, work, query, basis, &mut counts);
                    self.add_signed_row(
                        first,
                        work,
                        sign_product_is_negative(0, query),
                        &mut counts,
                    );
                }
            }

            self.basis_pair_kernel(accumulated, self.m, basis, &mut counts);
            // -t_beta*sigma_0 depends only on the remaining four signs.
            if (beta >> 1).count_ones().is_multiple_of(2) {
                for value in accumulated {
                    *value = -*value;
                }
                counts.field_negations += self.row_len as u64;
            }
        }
        Ok(counts)
    }

    fn add_signed_row(
        &self,
        destination: &mut [Fp],
        source: &[Fp],
        negative: bool,
        counts: &mut RoutingCounters,
    ) {
        if negative {
            for (destination, &source) in destination.iter_mut().zip(source) {
                *destination -= source;
            }
        } else {
            for (destination, &source) in destination.iter_mut().zip(source) {
                *destination += source;
            }
        }
        counts.pointwise_field_additions += self.row_len as u64;
    }

    /// Two reusable rows for correction monomials. Coefficients are written
    /// directly into output rows; no input row is used as scratch.
    pub(crate) fn correction_workspace_len(&self) -> usize {
        2 * self.row_len
    }

    /// Apply `F=product_j Q_j=K_0 ... K_m` to one derived check row.
    /// The odd query count makes the common auxiliary kernel occur once.
    pub(crate) fn apply_product_kernel(
        &self,
        values: &mut [Fp],
        basis: KernelBasis,
        counts: &mut RoutingCounters,
    ) {
        assert_eq!(values.len(), self.row_len);
        for pair in 0..=self.m {
            self.basis_pair_kernel(values, pair, basis, counts);
        }
    }

    /// Unnormalized change of basis B on the fixed four X axes. Entry and
    /// exit are both charged; the caller absorbs B^-1 = 2^(-4f) B into its
    /// final scale. Only the five-query template uses this wrapper.
    pub(crate) fn apply_basis_change(&self, values: &mut [Fp], counts: &mut RoutingCounters) {
        assert_eq!(self.m, FIVE_QUERY_COUNT);
        assert_eq!(values.len(), self.row_len);
        for pair in 0..=self.m {
            if KernelBasis::Partial.converts(pair) {
                self.axis_transform(values, pair, Endpoint::Derived, counts);
            }
        }
    }

    /// Compute `Fa-P_beta a` for every representative from checks `[Fa, a]`.
    /// The caller supplies Fa=F(a) in the chosen basis. Original independent
    /// input rows are never identified with these derived correction rows.
    ///
    /// For every singleton or triple T, v(T)=15 xor (T & 15) enumerates 1..15.
    /// P_beta a=-sum_v (-1)^(beta dot v) U K_T a, so placing Fa in row zero
    /// and positive monomials in rows v(T), followed by a fixed 16-row Walsh
    /// synthesis, produces the whole correction. Its four stages mix rows at
    /// each fixed address: every addition is charged as pointwise arithmetic.
    pub(crate) fn apply_five_query_correction(
        &self,
        checks: &[Fp],
        output: &mut [Fp],
        workspace: &mut [Fp],
        basis: KernelBasis,
    ) -> Result<RoutingCounters, RoutingError> {
        if self.m != FIVE_QUERY_COUNT || self.rows != FIVE_QUERY_ROWS {
            return Err(RoutingError::InvalidLiftParameters {
                queries: self.m,
                rows: self.rows,
            });
        }
        for (buffer, actual, expected) in [
            ("correction checks", checks.len(), 2 * LABELS * self.row_len),
            ("correction output", output.len(), self.input_len),
            (
                "correction workspace",
                workspace.len(),
                self.correction_workspace_len(),
            ),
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
            workspace_elements: self.correction_workspace_len(),
            ..RoutingCounters::default()
        };
        let (base, cache) = workspace.split_at_mut(self.row_len);
        for (check_pair, coefficients) in checks
            .chunks_exact(2 * self.row_len)
            .zip(output.chunks_exact_mut(self.label_len))
        {
            let (fa, a) = check_pair.split_at(self.row_len);
            coefficients[..self.row_len].copy_from_slice(fa);
            counts.copied_elements += self.row_len as u64;
            match basis {
                KernelBasis::Ordinary => {
                    self.ordinary_correction_coefficients(
                        a,
                        fa,
                        coefficients,
                        base,
                        cache,
                        &mut counts,
                    );
                }
                KernelBasis::Partial => {
                    self.partial_correction_coefficients(
                        a,
                        fa,
                        coefficients,
                        base,
                        cache,
                        &mut counts,
                    );
                }
            }
            for row_bit in 0..FIVE_QUERY_COUNT - 1 {
                walsh_stage(coefficients, self.row_len << row_bit);
                counts.pointwise_field_additions += self.label_len as u64;
            }
        }
        Ok(counts)
    }

    /// The supplied full monomial Fa supplies seven triples via two quartets.
    /// Together with Ua, five singletons, a cached pair, and its three triples,
    /// this uses nineteen pair kernels per label.
    fn ordinary_correction_coefficients(
        &self,
        a: &[Fp],
        fa: &[Fp],
        output: &mut [Fp],
        base: &mut [Fp],
        cache: &mut [Fp],
        counts: &mut RoutingCounters,
    ) {
        self.derived_pair_from(a, base, self.m, KernelBasis::Ordinary, counts);
        for query in 0..FIVE_QUERY_COUNT {
            let row = self.coefficient_row(output, 1 << query);
            self.derived_pair_from(base, row, query, KernelBasis::Ordinary, counts);
            if query == 0 {
                self.derived_pair_from(row, cache, 1, KernelBasis::Ordinary, counts);
            }
        }
        for query in 2..FIVE_QUERY_COUNT {
            let row = self.coefficient_row(output, 3 | (1 << query));
            self.derived_pair_from(cache, row, query, KernelBasis::Ordinary, counts);
        }
        for omitted in 0..2 {
            self.derived_pair_from(fa, cache, omitted, KernelBasis::Ordinary, counts);
            for removed in omitted + 1..FIVE_QUERY_COUNT {
                let subset = QUERY_SUBSET_MASK ^ (1 << omitted) ^ (1 << removed);
                let row = self.coefficient_row(output, subset);
                self.derived_pair_from(cache, row, removed, KernelBasis::Ordinary, counts);
            }
        }
    }

    fn partial_correction_coefficients(
        &self,
        a: &[Fp],
        fa: &[Fp],
        output: &mut [Fp],
        k0a: &mut [Fp],
        k4a: &mut [Fp],
        counts: &mut RoutingCounters,
    ) {
        self.derived_pair_from(a, k0a, 0, KernelBasis::Partial, counts);
        self.derived_pair_from(a, k4a, 4, KernelBasis::Partial, counts);
        for subset in 1..=QUERY_SUBSET_MASK {
            if !matches!(subset.count_ones(), 1 | 3) {
                continue;
            }
            let converted_queries = subset & PARTIAL_QUERY_MASK;
            let (source, permutation) = match subset & 0b1_0001 {
                0 => (a, AUXILIARY_PAIR_BIT | converted_queries),
                1 => (&*k0a, AUXILIARY_PAIR_BIT | converted_queries),
                16 => (&*k4a, AUXILIARY_PAIR_BIT | converted_queries),
                17 => (fa, PARTIAL_QUERY_MASK ^ converted_queries),
                _ => unreachable!(),
            };
            let row = self.coefficient_row(output, subset);
            let x_lanes = self.converted_x_lanes(permutation);
            for (address, value) in row.iter_mut().enumerate() {
                *value = source[self.converted_pair_address(address, x_lanes)];
            }
            counts.index_permutations += self.row_len as u64;
            counts.copied_elements += self.row_len as u64;
        }
    }

    fn coefficient_row<'a>(&self, output: &'a mut [Fp], subset: usize) -> &'a mut [Fp] {
        let row_mask = FIVE_QUERY_ROWS - 1;
        let row = row_mask ^ (subset & row_mask);
        &mut output[row * self.row_len..(row + 1) * self.row_len]
    }

    fn derived_pair_from(
        &self,
        input: &[Fp],
        output: &mut [Fp],
        pair: usize,
        basis: KernelBasis,
        counts: &mut RoutingCounters,
    ) {
        output.copy_from_slice(input);
        counts.copied_elements += self.row_len as u64;
        self.basis_pair_kernel(output, pair, basis, counts);
    }

    fn basis_pair_kernel(
        &self,
        values: &mut [Fp],
        pair: usize,
        basis: KernelBasis,
        counts: &mut RoutingCounters,
    ) {
        if basis.converts(pair) {
            let x_lanes = self.axis_mask << (pair * self.f);
            for address in 0..self.row_len {
                let partner = self.converted_pair_address(address, x_lanes);
                if address < partner {
                    values.swap(address, partner);
                    counts.copied_elements += 2;
                }
            }
            counts.index_permutations += self.row_len as u64;
        } else {
            self.pair_kernel(values, pair, Endpoint::Derived, counts);
        }
    }

    fn converted_x_lanes(&self, pairs: usize) -> usize {
        let mut lanes = 0;
        for pair in 0..=self.m {
            if pairs & (1 << pair) != 0 {
                lanes |= self.axis_mask << (pair * self.f);
            }
        }
        lanes
    }

    fn converted_pair_address(&self, address: usize, x_lanes: usize) -> usize {
        address ^ ((address & x_lanes) << ((self.m + 1) * self.f))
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
        let (temporary, free_coefficients) = rest.split_at_mut(self.label_len);
        for (free, &coefficient) in free_coefficients.iter_mut().zip(coefficients) {
            *free = -coefficient;
        }
        counts.field_negations += self.coefficient_len as u64;
        output.fill(Fp::ZERO);
        counts.zeroed_elements += self.input_len as u64;

        self.charged_rectangles(input, coefficients, output, temporary, &mut counts);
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
        for value in 0..2 {
            // Each pair {0,1} or {2,3} contains both direction parities.
            // Its opposite-parity blocks are cancelled by the free transfers.
            let first = value << 1;
            let second = first | 1;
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

    fn free_rectangles(
        &self,
        input: &[Fp],
        coefficients: &[Fp],
        output: &mut [Fp],
        source_cache: &mut [Fp],
        temporary: &mut [Fp],
        counts: &mut RoutingCounters,
    ) {
        // Cache each source endpoint once for every label and repair row,
        // outside the query loop. There is one outgoing free rectangle.
        source_cache.copy_from_slice(input);
        counts.copied_elements += self.input_len as u64;
        for source_row in source_cache.chunks_exact_mut(self.row_len) {
            self.pair_kernel(source_row, self.m, Endpoint::FreeSource, counts);
        }

        for destination in 0..LABELS {
            temporary.fill(Fp::ZERO);
            counts.zeroed_elements += self.label_len as u64;
            let source = destination ^ 1;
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
            // Sum every query before the destination endpoint. Its two
            // auxiliary transforms are shared across those queries.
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
            Endpoint::Derived => counts.derived_axis_calls += 1,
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
fn walsh_stage(values: &mut [Fp], stride: usize) {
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

    fn product_spectral_reference(plan: &RoutedPencil, input: &[Fp]) -> Vec<Fp> {
        let mut result = input.to_vec();
        oracle_walsh(&mut result);
        for (frequency, value) in result.iter_mut().enumerate() {
            let mut exponent = 0;
            for pair in 0..=plan.m {
                for column in 0..plan.f {
                    let x = (frequency >> (pair * plan.f + column)) & 1;
                    let z = (frequency >> ((plan.m + 1 + pair) * plan.f + column)) & 1;
                    exponent ^= x & z;
                }
            }
            if exponent != 0 {
                *value = -*value;
            }
        }
        oracle_walsh(&mut result);
        let inverse_n = Fp::from_u64(plan.row_len as u64).inv();
        for value in &mut result {
            *value *= inverse_n;
        }
        result
    }

    fn predictor_spectral_reference(plan: &RoutedPencil, input: &[Fp]) -> Vec<Fp> {
        let mut result = input.to_vec();
        let inverse_n = Fp::from_u64(plan.row_len as u64).inv();
        let inverse_six = Fp::new(6).inv();
        for (row_index, row) in result.chunks_exact_mut(plan.row_len).enumerate() {
            let beta = row_index % plan.rows;
            oracle_walsh(row);
            for (frequency, value) in row.iter_mut().enumerate() {
                let mut sum = Fp::ZERO;
                for query in 0..plan.m {
                    let mut exponent = (beta >> query) & 1;
                    for pair in [query, plan.m] {
                        for column in 0..plan.f {
                            let x = (frequency >> (pair * plan.f + column)) & 1;
                            let z = (frequency >> ((plan.m + 1 + pair) * plan.f + column)) & 1;
                            exponent ^= x & z;
                        }
                    }
                    sum += if exponent == 0 { Fp::ONE } else { -Fp::ONE };
                }
                let mut multiplier = (Fp::new(7) * sum - sum * sum * sum) * inverse_six;
                if !beta.count_ones().is_multiple_of(2) {
                    multiplier = -multiplier;
                }
                *value *= multiplier;
            }
            oracle_walsh(row);
            for value in row {
                *value *= inverse_n;
            }
        }
        result
    }

    // Direct finite character sum, independent of the production butterfly
    // stages and conjugated address permutations.
    fn oracle_axis(plan: &RoutedPencil, values: &mut [Fp], axis: usize) {
        let original = values.to_vec();
        let shift = axis * plan.f;
        let width = 1usize << plan.f;
        for (address, value) in values.iter_mut().enumerate() {
            let output_axis = (address >> shift) & (width - 1);
            *value = Fp::ZERO;
            for input_axis in 0..width {
                let source = (address & !((width - 1) << shift)) | (input_axis << shift);
                if (input_axis & output_axis).count_ones().is_multiple_of(2) {
                    *value += original[source];
                } else {
                    *value -= original[source];
                }
            }
        }
    }

    fn oracle_basis(plan: &RoutedPencil, values: &mut [Fp]) {
        assert_eq!(plan.m, 5);
        for row in values.chunks_exact_mut(plan.row_len) {
            for axis in [1, 2, 3, 5] {
                oracle_axis(plan, row, axis);
            }
        }
    }

    #[test]
    fn five_query_symmetric_predictor_matches_cubic_oracle_and_ledger() {
        let plan = RoutedPencil::new(5, 1, 16).unwrap();
        let n = plan.row_len();
        let mut workspace = vec![-Fp::ONE; plan.symmetric_predictor_workspace_len()];
        for dense in [true, false] {
            let original_input = if dense {
                synthetic(plan.input_len(), 83)
            } else {
                let mut input = vec![Fp::ZERO; plan.input_len()];
                for (row_index, row) in input.chunks_exact_mut(n).enumerate() {
                    if row_index % 3 != 0 {
                        row[(row_index * 67 + 5) % n] = if row_index % 2 == 0 {
                            Fp::ONE
                        } else {
                            -Fp::ONE
                        };
                    }
                }
                input
            };
            let ordinary_expected = predictor_spectral_reference(&plan, &original_input);
            for basis in [KernelBasis::Ordinary, KernelBasis::Partial] {
                let partial = basis == KernelBasis::Partial;
                let mut input = original_input.clone();
                let mut expected = ordinary_expected.clone();
                if partial {
                    // P' B x = B P x; B is invertible, so this checks every
                    // changed-basis input without a production inverse helper.
                    oracle_basis(&plan, &mut input);
                    oracle_basis(&plan, &mut expected);
                }
                let original = input.clone();
                let mut output: Vec<_> = expected.iter().map(|value| *value + Fp::ONE).collect();
                let counts = plan
                    .apply_five_query_predictor(&input, &mut output, &mut workspace, basis)
                    .unwrap();
                assert_eq!(input, original);
                assert_eq!(output, expected, "dense={dense}, basis={basis:?}");
                // Sixty-four independent rows each pay ten pair operations,
                // ten scalar sums and seven explicit copies. Eight pairs
                // become permutations in the partial basis; swap counts stay.
                assert_eq!(
                    counts,
                    RoutingCounters {
                        derived_axis_calls: if partial { 256 } else { 1_280 },
                        axis_calls: if partial { 256 } else { 1_280 },
                        axis_fibers: if partial { 524_288 } else { 2_621_440 },
                        axis_field_additions: if partial { 1_048_576 } else { 5_242_880 },
                        pointwise_field_additions: 2_621_440,
                        field_multiplications: if partial { 524_288 } else { 2_621_440 },
                        field_negations: if partial { 262_144 } else { 786_432 },
                        index_permutations: 2_621_440,
                        copied_elements: 3_145_728,
                        workspace_elements: 12_288,
                        ..RoutingCounters::default()
                    }
                );
                assert_eq!(
                    counts.field_operations(),
                    if partial { 4_456_448 } else { 11_272_192 }
                );
            }
        }
    }

    #[test]
    fn invalid_symmetric_predictor_arguments_are_rejected_before_mutation() {
        for (m, rows) in [(3, 16), (5, 15)] {
            let plan = RoutedPencil::new(m, 1, rows).unwrap();
            let mut output = vec![Fp::ONE; plan.input_len()];
            let mut workspace = vec![-Fp::ONE; plan.symmetric_predictor_workspace_len()];
            assert!(matches!(
                plan.apply_five_query_predictor(
                    &[],
                    &mut output,
                    &mut workspace,
                    KernelBasis::Partial
                ),
                Err(RoutingError::InvalidPredictorParameters { .. })
            ));
            assert!(output.iter().all(|value| *value == Fp::ONE));
            assert!(workspace.iter().all(|value| *value == -Fp::ONE));
        }
        let plan = RoutedPencil::new(5, 1, 16).unwrap();
        let length = plan.input_len();
        let scratch_length = plan.symmetric_predictor_workspace_len();
        let input = synthetic(length + 1, 101);
        let mut output = vec![Fp::ONE; length + 1];
        let mut workspace = vec![-Fp::ONE; scratch_length + 1];
        for (input_len, output_len, workspace_len) in [
            (length - 1, length, scratch_length),
            (length + 1, length, scratch_length),
            (length, length - 1, scratch_length),
            (length, length + 1, scratch_length),
            (length, length, scratch_length - 1),
            (length, length, scratch_length + 1),
        ] {
            assert!(matches!(
                plan.apply_five_query_predictor(
                    &input[..input_len],
                    &mut output[..output_len],
                    &mut workspace[..workspace_len],
                    KernelBasis::Partial,
                ),
                Err(RoutingError::BufferLength { .. })
            ));
            assert!(output.iter().all(|value| *value == Fp::ONE));
            assert!(workspace.iter().all(|value| *value == -Fp::ONE));
        }
    }

    #[test]
    fn derived_product_kernel_matches_spectral_oracle_and_ledger() {
        for (m, f) in [(1, 2), (3, 1), (5, 1)] {
            let plan = RoutedPencil::new(m, f, 1).unwrap();
            let input = synthetic(plan.row_len(), 41);
            let expected = product_spectral_reference(&plan, &input);
            let mut actual = input;
            let mut counts = RoutingCounters::default();
            plan.apply_product_kernel(&mut actual, KernelBasis::Ordinary, &mut counts);
            assert_eq!(actual, expected, "m={m}, f={f}");
            let kernels = (m + 1) as u64;
            let n = plan.row_len() as u64;
            let width = 1u64 << f;
            assert_eq!(counts.axis_calls, 2 * kernels);
            assert_eq!(counts.derived_axis_calls, counts.axis_calls);
            assert_eq!(counts.axis_fibers, 2 * kernels * n / width);
            assert_eq!(counts.axis_field_additions, 2 * kernels * n * f as u64);
            assert_eq!(counts.field_multiplications, kernels * n);
            assert_eq!(counts.field_negations, kernels * (n / 2 - n / (2 * width)));
            assert_eq!(counts.index_permutations, kernels * n);
            assert_eq!(counts.copied_elements, kernels * (n - n / width));
            assert_eq!(counts.charged_axis_calls, 0);
            assert_eq!(counts.free_source_axis_calls, 0);
            assert_eq!(counts.free_destination_axis_calls, 0);
            assert_eq!(counts.pointwise_field_additions, 0);
            assert_eq!(counts.field_inversions, 0);
            assert_eq!(counts.zeroed_elements, 0);
            assert_eq!(counts.workspace_elements, 0);
        }
    }

    #[test]
    fn changed_basis_pair_matches_independent_conjugation_for_multiple_widths() {
        for f in [1, 2] {
            let plan = RoutedPencil::new(1, f, 1).unwrap();
            let pair = 1;
            let input = synthetic(plan.row_len(), 113 + f as u64);
            // Independent spectral definition of one ordinary pair kernel.
            let mut expected = input.clone();
            oracle_walsh(&mut expected);
            for (frequency, value) in expected.iter_mut().enumerate() {
                let mut exponent = 0;
                for column in 0..f {
                    let x = (frequency >> (pair * f + column)) & 1;
                    let z = (frequency >> ((plan.m + 1 + pair) * f + column)) & 1;
                    exponent ^= x & z;
                }
                if exponent != 0 {
                    *value = -*value;
                }
            }
            oracle_walsh(&mut expected);
            let inverse_n = Fp::from_u64(plan.row_len() as u64).inv();
            for value in &mut expected {
                *value *= inverse_n;
            }
            oracle_axis(&plan, &mut expected, pair);
            let mut actual = input;
            oracle_axis(&plan, &mut actual, pair);
            let mut counts = RoutingCounters::default();
            plan.basis_pair_kernel(&mut actual, pair, KernelBasis::Partial, &mut counts);
            assert_eq!(actual, expected, "f={f}");
            let n = plan.row_len() as u64;
            assert_eq!(
                counts,
                RoutingCounters {
                    index_permutations: n,
                    copied_elements: n - n / (1u64 << f),
                    ..RoutingCounters::default()
                }
            );
        }
    }

    #[test]
    fn five_query_correction_matches_cubic_oracle_and_complete_ledger() {
        let plan = RoutedPencil::new(5, 1, 16).unwrap();
        let n = plan.row_len();
        let mut ordinary_checks = vec![Fp::ZERO; 2 * LABELS * n];
        let mut repeated_inputs = vec![Fp::ZERO; plan.input_len()];
        for label in 0..LABELS {
            let a = if label == 2 {
                vec![Fp::ZERO; n]
            } else {
                synthetic(n, 73 + label as u64)
            };
            let fa = product_spectral_reference(&plan, &a);
            ordinary_checks[2 * label * n..(2 * label + 1) * n].copy_from_slice(&fa);
            ordinary_checks[(2 * label + 1) * n..(2 * label + 2) * n].copy_from_slice(&a);
            for row in repeated_inputs[label * plan.label_len..(label + 1) * plan.label_len]
                .chunks_exact_mut(n)
            {
                row.copy_from_slice(&a);
            }
        }
        let mut ordinary_expected = predictor_spectral_reference(&plan, &repeated_inputs);
        for (row_index, row) in ordinary_expected.chunks_exact_mut(n).enumerate() {
            let label = row_index / 16;
            let fa = &ordinary_checks[2 * label * n..(2 * label + 1) * n];
            for (value, &image) in row.iter_mut().zip(fa) {
                *value = image - *value;
            }
        }
        let mut workspace = vec![-Fp::ONE; plan.correction_workspace_len()];
        for basis in [KernelBasis::Ordinary, KernelBasis::Partial] {
            let partial = basis == KernelBasis::Partial;
            let mut checks = ordinary_checks.clone();
            let mut expected = ordinary_expected.clone();
            if partial {
                oracle_basis(&plan, &mut checks);
                oracle_basis(&plan, &mut expected);
            }
            let original_checks = checks.clone();
            let mut output: Vec<_> = expected.iter().map(|value| *value + Fp::ONE).collect();
            let counts = plan
                .apply_five_query_correction(&checks, &mut output, &mut workspace, basis)
                .unwrap();
            assert_eq!(checks, original_checks);
            assert_eq!(output, expected, "basis={basis:?}");
            // Ordinary: 19 pair kernels/label, direct coefficient writes.
            // Partial: two ordinary kernels/label plus 15 composed gathers.
            // Both synthesize all 16 corrections in four row-Walsh stages.
            assert_eq!(
                counts,
                RoutingCounters {
                    derived_axis_calls: if partial { 16 } else { 152 },
                    axis_calls: if partial { 16 } else { 152 },
                    axis_fibers: if partial { 32_768 } else { 311_296 },
                    axis_field_additions: if partial { 65_536 } else { 622_592 },
                    pointwise_field_additions: 1_048_576,
                    field_multiplications: if partial { 32_768 } else { 311_296 },
                    field_negations: if partial { 8_192 } else { 77_824 },
                    index_permutations: if partial { 278_528 } else { 311_296 },
                    copied_elements: if partial { 311_296 } else { 483_328 },
                    workspace_elements: 8_192,
                    ..RoutingCounters::default()
                }
            );
            assert_eq!(
                counts.field_operations(),
                if partial { 1_155_072 } else { 2_060_288 }
            );
        }
    }

    #[test]
    fn invalid_five_query_correction_arguments_are_rejected_before_mutation() {
        for basis in [KernelBasis::Ordinary, KernelBasis::Partial] {
            for (m, rows) in [(3, 16), (5, 15)] {
                let plan = RoutedPencil::new(m, 1, rows).unwrap();
                let mut output = vec![Fp::ONE; plan.input_len()];
                let mut workspace = vec![-Fp::ONE; plan.correction_workspace_len()];
                assert!(matches!(
                    plan.apply_five_query_correction(&[], &mut output, &mut workspace, basis),
                    Err(RoutingError::InvalidLiftParameters { .. })
                ));
                assert!(output.iter().all(|value| *value == Fp::ONE));
                assert!(workspace.iter().all(|value| *value == -Fp::ONE));
            }
            let plan = RoutedPencil::new(5, 1, 16).unwrap();
            let checks = synthetic(2 * LABELS * plan.row_len(), 97);
            let mut output = vec![Fp::ONE; plan.input_len()];
            let mut workspace = vec![-Fp::ONE; plan.correction_workspace_len()];
            for invalid in 0..3 {
                let checks_len = checks.len() - usize::from(invalid == 0);
                let output_len = output.len() - usize::from(invalid == 1);
                let workspace_len = workspace.len() - usize::from(invalid == 2);
                assert!(plan
                    .apply_five_query_correction(
                        &checks[..checks_len],
                        &mut output[..output_len],
                        &mut workspace[..workspace_len],
                        basis,
                    )
                    .is_err());
                assert!(output.iter().all(|value| *value == Fp::ONE));
                assert!(workspace.iter().all(|value| *value == -Fp::ONE));
            }
        }
    }

    #[test]
    fn two_charged_and_four_free_rectangles_sum_to_label_identity() {
        let mut free_rectangles = 0;
        for source in 0usize..LABELS {
            for destination in 0usize..LABELS {
                let mut incidence = if source >> 1 == destination >> 1 {
                    Fp::ONE
                } else {
                    Fp::ZERO
                };
                let distance = (source ^ destination).count_ones();
                if source == (destination ^ 1) {
                    incidence -= Fp::ONE;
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
        assert_eq!(free_rectangles, 4);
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
        let mut output = vec![Fp::ONE; plan.input_len()];
        let mut workspace = vec![Fp::ONE; plan.workspace_len()];
        for query in 0..plan.m {
            coefficients.fill(Fp::ZERO);
            coefficients[query * plan.rows + 1] = -Fp::ONE;
            plan.apply_diagonal(&input, &coefficients, &mut output, &mut workspace)
                .unwrap();
            assert_eq!(
                output,
                spectral_reference(&plan, &input, &coefficients),
                "active query {query}"
            );
            for label in 0..LABELS {
                let start = label * plan.label_len;
                assert!(output[start..start + plan.row_len]
                    .iter()
                    .all(|value| *value == Fp::ZERO));
            }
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
            let pair_kernels = 4 * r * (m + 2);
            assert_eq!(actual.charged_axis_calls, 8 * m * r);
            assert_eq!(actual.free_source_axis_calls, 8 * r);
            assert_eq!(actual.free_destination_axis_calls, 8 * r);
            assert_eq!(actual.derived_axis_calls, 0);
            assert_eq!(actual.axis_calls, 8 * r * (m + 2));
            assert_eq!(actual.axis_fibers, actual.axis_calls * n / width);
            assert_eq!(
                actual.axis_field_additions,
                actual.axis_calls * n * f as u64
            );
            assert_eq!(actual.pointwise_field_additions, (10 * m + 4) * r * n);
            assert_eq!(actual.field_multiplications, (12 * m + 8) * r * n);
            assert_eq!(
                actual.field_negations,
                pair_kernels * (n / 2 - n / (2 * width)) + m * r
            );
            assert_eq!(actual.field_inversions, 0);
            assert_eq!(actual.index_permutations, (12 * m + 8) * r * n);
            assert_eq!(
                actual.copied_elements,
                (2 * m + 4) * r * n + pair_kernels * (n - n / width)
            );
            assert_eq!(actual.zeroed_elements, 8 * r * n);
            assert_eq!(
                actual.workspace_elements,
                5 * rows * plan.row_len + m as usize * rows
            );
            assert_eq!(actual.charged_axis_calls, plan.charged_axis_calls());
            assert_eq!(
                actual.free_source_axis_calls + actual.free_destination_axis_calls,
                plan.free_endpoint_axis_calls()
            );
            assert_eq!(
                plan.literal_free_axis_calls(),
                plan.free_endpoint_axis_calls()
            );
            assert_eq!(plan.plan_payload_bytes(), 2 * size_of::<Fp>());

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
