//! A CPU HAL with explicit conventional transform and point-evaluation candidates.
#[path = "linear.rs"]
mod linear;

use finite_fourier_lab::{NativeNtt, Radix4Ntt, TransformError};
use rayon::prelude::*;
use risc0_zkp::{
    core::{digest::Digest, hash::HashSuite, ntt::bit_reverse},
    field::{
        baby_bear::{BabyBear, Elem as Fp, ExtElem as Fp4},
        Elem,
    },
    hal::{
        cpu::{CpuBuffer, CpuHal},
        Buffer, Hal,
    },
};
use serde::Serialize;
use std::{
    collections::BTreeMap,
    fmt::Debug,
    str::FromStr,
    sync::{Arc, Mutex},
};

#[derive(Clone, Copy, Debug, Eq, PartialEq, Serialize)]
#[serde(rename_all = "kebab-case")]
pub enum CandidateSchedule {
    Native,
    Fused,
    CosetOnly,
    SharedPowers,
    ParallelMix,
    FriPowers,
    LinearPasses,
}

impl CandidateSchedule {
    pub fn description(self) -> &'static str {
        match self {
            Self::Native => "Delegating CpuHal with cached NativeNtt radix-2 native transforms and cached bit-reversed powers of three; all other HAL operations unchanged",
            Self::Fused => "Delegating CpuHal with cached Radix4Ntt fused native transforms and cached bit-reversed powers of three; all other HAL operations unchanged",
            Self::CosetOnly => "Delegating CpuHal with cached bit-reversed powers of three only; native transforms and every other HAL operation use the unmodified CpuHal implementation",
            Self::SharedPowers => "Cached NativeNtt transforms and coset factors with conventional shared powers for equal-point evaluation and Horner fallback; local table uses 16n temporary bytes, not retained across calls; not the paper's saving recursion",
            Self::ParallelMix => "Shared-powers HAL with conventional coefficient-tiled polynomial mixing; unchanged upstream FRI fold; not the paper's saving recursion",
            Self::FriPowers => "Shared-powers HAL with conventional shared FRI challenge powers and parallel output chunks; unchanged upstream polynomial mixing; not the paper's saving recursion",
            Self::LinearPasses => "Shared-powers HAL with conventional coefficient-tiled polynomial mixing and shared FRI challenge powers with parallel output chunks; not the paper's saving recursion",
        }
    }

    fn uses_shared_powers(self) -> bool {
        matches!(
            self,
            Self::SharedPowers | Self::ParallelMix | Self::FriPowers | Self::LinearPasses
        )
    }
}

impl FromStr for CandidateSchedule {
    type Err = &'static str;

    fn from_str(value: &str) -> Result<Self, Self::Err> {
        match value {
            "native" => Ok(Self::Native),
            "fused" => Ok(Self::Fused),
            "coset-only" => Ok(Self::CosetOnly),
            "shared-powers" => Ok(Self::SharedPowers),
            "parallel-mix" => Ok(Self::ParallelMix),
            "fri-powers" => Ok(Self::FriPowers),
            "linear-passes" => Ok(Self::LinearPasses),
            _ => Err(
                "schedule must be native, fused, or coset-only; experimental options: shared-powers, parallel-mix, fri-powers, linear-passes",
            ),
        }
    }
}

enum NttPlan {
    Native(NativeNtt),
    Fused(Radix4Ntt),
}

impl NttPlan {
    fn new(schedule: CandidateSchedule, n: usize) -> Result<Self, TransformError> {
        match schedule {
            CandidateSchedule::Native
            | CandidateSchedule::SharedPowers
            | CandidateSchedule::ParallelMix
            | CandidateSchedule::FriPowers
            | CandidateSchedule::LinearPasses => NativeNtt::new(n).map(Self::Native),
            CandidateSchedule::Fused => Radix4Ntt::new(n).map(Self::Fused),
            CandidateSchedule::CosetOnly => unreachable!("coset-only delegates all transforms"),
        }
    }

    fn plan_payload_bytes(&self) -> usize {
        match self {
            Self::Native(plan) => plan.plan_payload_bytes(),
            Self::Fused(plan) => plan.plan_payload_bytes(),
        }
    }

    fn inverse_to_bit_reversed(&self, values: &mut [Fp]) -> Result<(), TransformError> {
        match self {
            Self::Native(plan) => plan.inverse_to_bit_reversed(values),
            Self::Fused(plan) => plan.inverse_to_bit_reversed(values),
        }
    }

    fn forward_from_bit_reversed(
        &self,
        values: &mut [Fp],
        expand_bits: usize,
    ) -> Result<(), TransformError> {
        match self {
            Self::Native(plan) => plan.forward_from_bit_reversed(values, expand_bits),
            Self::Fused(plan) => plan.forward_from_bit_reversed(values, expand_bits),
        }
    }
}

pub struct PlannedCpuHal {
    base: CpuHal<BabyBear>,
    schedule: CandidateSchedule,
    plans: Mutex<BTreeMap<usize, Arc<NttPlan>>>,
    cosets: Mutex<BTreeMap<usize, Arc<Vec<Fp>>>>,
}

impl PlannedCpuHal {
    pub fn new(suite: HashSuite<BabyBear>, schedule: CandidateSchedule) -> Self {
        Self {
            base: CpuHal::new(suite),
            schedule,
            plans: Mutex::new(BTreeMap::new()),
            cosets: Mutex::new(BTreeMap::new()),
        }
    }

    fn plan(&self, n: usize) -> Arc<NttPlan> {
        self.plans
            .lock()
            .unwrap()
            .entry(n)
            .or_insert_with(|| {
                Arc::new(NttPlan::new(self.schedule, n).expect("validated transform length"))
            })
            .clone()
    }

    fn coset(&self, n: usize) -> Arc<Vec<Fp>> {
        self.cosets
            .lock()
            .unwrap()
            .entry(n)
            .or_insert_with(|| {
                let mut powers = Vec::with_capacity(n);
                let mut power = Fp::ONE;
                let three = Fp::from_u64(3);
                for _ in 0..n {
                    powers.push(power);
                    power *= three;
                }
                if n > 1 {
                    bit_reverse(&mut powers);
                }
                Arc::new(powers)
            })
            .clone()
    }

    /// Only retained field-buffer payload; excludes map/Arc/allocator overhead.
    pub fn cache_payload_bytes(&self) -> usize {
        self.plans
            .lock()
            .unwrap()
            .values()
            .map(|p| p.plan_payload_bytes())
            .sum::<usize>()
            + self
                .cosets
                .lock()
                .unwrap()
                .values()
                .map(|p| p.len() * 4)
                .sum::<usize>()
    }
}

macro_rules! delegate {
    ($(fn $name:ident($($arg:ident: $ty:ty),* $(,)?) $(-> $ret:ty)?;)*) => {$ (
        #[allow(clippy::too_many_arguments)]
        fn $name(&self, $($arg: $ty),*) $(-> $ret)? {
            self.base.$name($($arg),*)
        }
    )*};
}

impl Hal for PlannedCpuHal {
    type Field = BabyBear;
    type Elem = Fp;
    type ExtElem = Fp4;
    type Buffer<T: Clone + Debug + PartialEq> = CpuBuffer<T>;

    fn batch_interpolate_ntt(&self, io: &CpuBuffer<Fp>, count: usize) {
        if self.schedule == CandidateSchedule::CosetOnly {
            self.base.batch_interpolate_ntt(io, count);
            return;
        }
        assert!(count > 0 && io.size().is_multiple_of(count));
        let n = io.size() / count;
        let plan = self.plan(n);
        io.as_slice_mut().par_chunks_exact_mut(n).for_each(|row| {
            plan.inverse_to_bit_reversed(row)
                .expect("validated native inverse");
        });
    }

    fn batch_expand_into_evaluate_ntt(
        &self,
        output: &CpuBuffer<Fp>,
        input: &CpuBuffer<Fp>,
        count: usize,
        expand_bits: usize,
    ) {
        if self.schedule == CandidateSchedule::CosetOnly {
            self.base
                .batch_expand_into_evaluate_ntt(output, input, count, expand_bits);
            return;
        }
        assert!(
            count > 0 && input.size().is_multiple_of(count) && output.size().is_multiple_of(count)
        );
        let input_n = input.size() / count;
        let output_n = output.size() / count;
        assert!(input_n.is_power_of_two() && expand_bits <= 27);
        assert_eq!(input_n.checked_shl(expand_bits as u32), Some(output_n));
        let plan = self.plan(output_n);
        // Match CpuHal's two separate row-parallel stages and lock lifetimes.
        {
            let mut output = output.as_slice_mut();
            let input = input.as_slice();
            output
                .par_chunks_exact_mut(output_n)
                .zip(input.par_chunks_exact(input_n))
                .for_each(|(out, values)| {
                    for (i, value) in out.iter_mut().enumerate() {
                        *value = values[i >> expand_bits];
                    }
                });
        }
        output
            .as_slice_mut()
            .par_chunks_exact_mut(output_n)
            .for_each(|row| {
                plan.forward_from_bit_reversed(row, expand_bits)
                    .expect("validated native forward");
            });
    }

    fn zk_shift(&self, io: &CpuBuffer<Fp>, count: usize) {
        assert!(count > 0 && io.size().is_multiple_of(count));
        let n = io.size() / count;
        assert!(n.is_power_of_two());
        let factors = self.coset(n);
        io.as_slice_mut()
            .par_iter_mut()
            .enumerate()
            .for_each(|(i, value)| {
                *value *= factors[i & (n - 1)];
            });
    }

    fn batch_evaluate_any(
        &self,
        coeffs: &CpuBuffer<Fp>,
        poly_count: usize,
        which: &CpuBuffer<u32>,
        xs: &CpuBuffer<Fp4>,
        out: &CpuBuffer<Fp4>,
    ) {
        if !self.schedule.uses_shared_powers() {
            self.base
                .batch_evaluate_any(coeffs, poly_count, which, xs, out);
            return;
        }
        assert!(poly_count > 0 && coeffs.size().is_multiple_of(poly_count));
        let n = coeffs.size() / poly_count;
        assert!(n.is_power_of_two());
        assert_eq!(xs.size(), which.size());
        assert_eq!(out.size(), which.size());
        let which = which.as_slice();
        assert!(which.iter().all(|&id| (id as usize) < poly_count));
        let coeffs = coeffs.as_slice();
        let xs = xs.as_slice();

        // This is classical reuse of the common point, not a Fourier saving
        // template. The fixed size threshold bounds setup overhead for short
        // polynomials. Independent coefficient rows remain independent.
        if which.len() >= 2 && n >= 1024 && xs.iter().all(|&x| x == xs[0]) {
            let x = xs[0];
            // Exactly 16n bytes of temporary field payload, released in this
            // call. Parallel chunks avoid a serial power-generation bottleneck.
            let mut powers = vec![Fp4::ZERO; n];
            let workers = rayon::current_num_threads().min(n / 1024);
            let chunk_len = n.div_ceil(workers);
            powers
                .par_chunks_mut(chunk_len)
                .enumerate()
                .for_each(|(chunk_index, chunk)| {
                    let mut power = x.pow(chunk_index * chunk_len);
                    chunk[0] = power;
                    for value in &mut chunk[1..] {
                        power *= x;
                        *value = power;
                    }
                });
            let mut out = out.as_slice_mut();
            which
                .par_iter()
                .zip(out.par_iter_mut())
                .for_each(|(&id, out)| {
                    let start = n * id as usize;
                    let local = &coeffs[start..start + n];
                    let mut total = Fp4::from(local[0]);
                    for (&coefficient, &power) in local[1..].iter().zip(&powers[1..]) {
                        total += power * coefficient;
                    }
                    *out = total;
                });
        } else {
            let mut out = out.as_slice_mut();
            (&which[..], &xs[..], &mut out[..])
                .into_par_iter()
                .for_each(|(&id, &x, out)| {
                    let start = n * id as usize;
                    let local = &coeffs[start..start + n];
                    let mut total = Fp4::from(local[n - 1]);
                    for &coefficient in local[..n - 1].iter().rev() {
                        total = total * x + coefficient;
                    }
                    *out = total;
                });
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn mix_poly_coeffs(
        &self,
        out: &CpuBuffer<Fp4>,
        mix_start: &Fp4,
        mix: &Fp4,
        input: &CpuBuffer<Fp>,
        combos: &CpuBuffer<u32>,
        input_size: usize,
        count: usize,
    ) {
        if matches!(
            self.schedule,
            CandidateSchedule::ParallelMix | CandidateSchedule::LinearPasses
        ) {
            let combos = combos.as_slice();
            let input = input.as_slice();
            linear::mix_poly_coeffs(
                &mut out.as_slice_mut(),
                mix_start,
                mix,
                &input,
                &combos,
                input_size,
                count,
            );
        } else {
            self.base
                .mix_poly_coeffs(out, mix_start, mix, input, combos, input_size, count);
        }
    }

    fn fri_fold(&self, output: &CpuBuffer<Fp>, input: &CpuBuffer<Fp>, mix: &Fp4) {
        if matches!(
            self.schedule,
            CandidateSchedule::FriPowers | CandidateSchedule::LinearPasses
        ) {
            linear::fri_fold(&mut output.as_slice_mut(), &input.as_slice(), mix);
        } else {
            self.base.fri_fold(output, input, mix);
        }
    }

    delegate! {
        fn has_unified_memory() -> bool;
        fn get_hash_suite() -> &HashSuite<BabyBear>;
        fn alloc_digest(name: &'static str, size: usize) -> CpuBuffer<Digest>;
        fn alloc_elem(name: &'static str, size: usize) -> CpuBuffer<Fp>;
        fn alloc_extelem(name: &'static str, size: usize) -> CpuBuffer<Fp4>;
        fn alloc_u32(name: &'static str, size: usize) -> CpuBuffer<u32>;
        fn copy_from_digest(name: &'static str, values: &[Digest]) -> CpuBuffer<Digest>;
        fn copy_from_elem(name: &'static str, values: &[Fp]) -> CpuBuffer<Fp>;
        fn copy_from_extelem(name: &'static str, values: &[Fp4]) -> CpuBuffer<Fp4>;
        fn copy_from_u32(name: &'static str, values: &[u32]) -> CpuBuffer<u32>;
        fn batch_bit_reverse(io: &CpuBuffer<Fp>, count: usize);
        fn eltwise_add_elem(output: &CpuBuffer<Fp>, input1: &CpuBuffer<Fp>, input2: &CpuBuffer<Fp>);
        fn eltwise_sum_extelem(output: &CpuBuffer<Fp>, input: &CpuBuffer<Fp4>);
        fn eltwise_copy_elem(output: &CpuBuffer<Fp>, input: &CpuBuffer<Fp>);
        fn eltwise_copy_elem_slice(into: &CpuBuffer<Fp>, from: &[Fp], from_rows: usize, from_cols: usize, from_offset: usize, from_stride: usize, into_offset: usize, into_stride: usize);
        fn eltwise_zeroize_elem(elems: &CpuBuffer<Fp>);
        fn hash_rows(output: &CpuBuffer<Digest>, matrix: &CpuBuffer<Fp>);
        fn hash_fold(io: &CpuBuffer<Digest>, input_size: usize, output_size: usize);
        fn gather_sample(dst: &CpuBuffer<Fp>, src: &CpuBuffer<Fp>, idx: usize, size: usize, stride: usize);
        fn scatter(into: &CpuBuffer<Fp>, index: &[u32], offsets: &[u32], values: &[Fp]);
        fn prefix_products(io: &CpuBuffer<Fp4>);
        fn combos_prepare(combos: &CpuBuffer<Fp4>, coeff_u: &[Fp4], combo_count: usize, cycles: usize, reg_sizes: &[u32], reg_combo_ids: &[u32], mix: &Fp4);
        fn combos_divide(combos: &CpuBuffer<Fp4>, chunks: Vec<(usize, Vec<Fp4>)>, cycles: usize);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rayon::ThreadPoolBuilder;
    use risc0_zkp::core::hash::sha::Sha256HashSuite;
    use std::panic::{catch_unwind, AssertUnwindSafe};

    fn fixture(n: usize) -> Vec<Fp> {
        let mut state = 73u64;
        (0..n)
            .map(|_| {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                Fp::from_u64(state)
            })
            .collect()
    }

    fn extension_point() -> Fp4 {
        Fp4::from([
            Fp::from_u64(3),
            Fp::from_u64(5),
            Fp::from_u64(7),
            Fp::from_u64(11),
        ])
    }

    fn compare_points(
        baseline: &CpuHal<BabyBear>,
        candidate: &PlannedCpuHal,
        n: usize,
        indices: &[u32],
        points: &[Fp4],
    ) {
        let coefficients = fixture(16 * n);
        let coeffs = baseline.copy_from_elem("coeffs", &coefficients);
        let which = baseline.copy_from_u32("which", indices);
        let xs = baseline.copy_from_extelem("xs", points);
        let expected = baseline.alloc_extelem("expected", indices.len());
        let actual = baseline.copy_from_extelem("actual", &vec![-Fp4::ONE; indices.len()]);
        baseline.batch_evaluate_any(&coeffs, 16, &which, &xs, &expected);
        candidate.batch_evaluate_any(&coeffs, 16, &which, &xs, &actual);
        assert_eq!(&*actual.as_slice(), &*expected.as_slice(), "n={n}");
        assert_eq!(&*coeffs.as_slice(), coefficients.as_slice());
        assert_eq!(&*which.as_slice(), indices);
        assert_eq!(&*xs.as_slice(), points);
    }

    #[test]
    fn shared_powers_match_upstream_across_points_and_thread_counts() {
        for threads in [1, 4] {
            let pool = ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap();
            pool.install(|| {
                let suite = Sha256HashSuite::<BabyBear>::new_suite();
                let baseline = CpuHal::new(suite.clone());
                let candidate = PlannedCpuHal::new(suite, CandidateSchedule::SharedPowers);
                let indices = [15, 0, 8, 3, 12, 1, 14, 5, 10, 7, 4, 11, 2, 13, 6, 9, 15, 0];
                for n in [1024, 4096] {
                    for x in [Fp4::ZERO, Fp4::ONE, -Fp4::ONE, extension_point()] {
                        compare_points(&baseline, &candidate, n, &indices, &vec![x; indices.len()]);
                    }
                }
                assert_eq!(candidate.cache_payload_bytes(), 0);
            });
        }
    }

    #[test]
    fn shared_power_fallbacks_match_upstream() {
        let suite = Sha256HashSuite::<BabyBear>::new_suite();
        let baseline = CpuHal::new(suite.clone());
        let candidate = PlannedCpuHal::new(suite, CandidateSchedule::SharedPowers);
        let x = extension_point();
        for n in [1, 64, 1024, 4096] {
            compare_points(&baseline, &candidate, n, &[], &[]);
            compare_points(&baseline, &candidate, n, &[15], &[x]);
            compare_points(&baseline, &candidate, n, &[4, 0, 4], &[x, -x, x]);
            if n < 1024 {
                compare_points(&baseline, &candidate, n, &[15, 0, 15], &[x; 3]);
            }
        }
        assert_eq!(candidate.cache_payload_bytes(), 0);
    }

    #[test]
    fn point_evaluation_rejects_invalid_inputs_before_writing_output() {
        let candidate = PlannedCpuHal::new(
            Sha256HashSuite::<BabyBear>::new_suite(),
            CandidateSchedule::SharedPowers,
        );
        for (coefficient_count, poly_count, indices, point_count, output_count) in [
            (4, 0, vec![0], 1, 1),
            (5, 2, vec![0], 1, 1),
            (6, 2, vec![0], 1, 1),
            (0, 2, vec![0], 1, 1),
            (4, 2, vec![0, 1], 1, 2),
            (4, 2, vec![0, 1], 2, 1),
            (4, 2, vec![0, 2], 2, 2),
        ] {
            let coeffs = candidate.copy_from_elem("coeffs", &fixture(coefficient_count));
            let which = candidate.copy_from_u32("which", &indices);
            let xs = candidate.copy_from_extelem("xs", &vec![Fp4::ONE; point_count]);
            let original = vec![-Fp4::ONE; output_count];
            let out = candidate.copy_from_extelem("out", &original);
            let result = catch_unwind(AssertUnwindSafe(|| {
                candidate.batch_evaluate_any(&coeffs, poly_count, &which, &xs, &out);
            }));
            assert!(result.is_err());
            assert_eq!(&*out.as_slice(), original.as_slice());
        }
    }

    #[test]
    fn linear_schedules_preserve_complete_proofs_and_rejections() {
        use crate::circuit::{expected_code_root, prove, verify_seal, Witness};

        for threads in [1, 4] {
            ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap()
                .install(|| {
                    let suite = Sha256HashSuite::<BabyBear>::new_suite();
                    let baseline = CpuHal::new(suite.clone());
                    let witness = Witness::new(10, 20261203);
                    let expected_root = expected_code_root(&suite, &witness);
                    let expected = prove(&baseline, &witness);
                    verify_seal(&suite, &expected, 10, &expected_root).unwrap();
                    let mut invalid = Witness::new(10, 20261204);
                    let wrong_root = expected_code_root(&suite, &invalid);
                    invalid.products[19] += Fp::ONE;
                    let invalid_seal = prove(&baseline, &invalid);
                    for schedule in [
                        CandidateSchedule::ParallelMix,
                        CandidateSchedule::FriPowers,
                        CandidateSchedule::LinearPasses,
                    ] {
                        let candidate = PlannedCpuHal::new(suite.clone(), schedule);
                        let seal = prove(&candidate, &witness);
                        assert_eq!(seal, expected, "{schedule:?}, threads={threads}");
                        verify_seal(&suite, &seal, 10, &expected_root).unwrap();
                        assert!(verify_seal(&suite, &seal, 11, &expected_root).is_err());
                        assert!(verify_seal(&suite, &seal, 10, &wrong_root).is_err());
                        let mut corrupt = seal;
                        let last = corrupt.len() - 1;
                        corrupt[last] ^= 1;
                        assert!(verify_seal(&suite, &corrupt, 10, &expected_root).is_err());
                        let rejected = prove(&candidate, &invalid);
                        assert_eq!(rejected, invalid_seal, "invalid witness: {schedule:?}");
                        assert!(verify_seal(&suite, &rejected, 10, &wrong_root).is_err());
                    }
                });
        }
    }
}
