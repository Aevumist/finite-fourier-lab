//! A CPU HAL that changes only native NTT calls and public coset-factor reuse.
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
}

impl CandidateSchedule {
    pub fn description(self) -> &'static str {
        match self {
            Self::Native => "Delegating CpuHal with cached NativeNtt radix-2 native transforms and cached bit-reversed powers of three; all other HAL operations unchanged",
            Self::Fused => "Delegating CpuHal with cached Radix4Ntt fused native transforms and cached bit-reversed powers of three; all other HAL operations unchanged",
            Self::CosetOnly => "Delegating CpuHal with cached bit-reversed powers of three only; native transforms and every other HAL operation use the unmodified CpuHal implementation",
        }
    }
}

impl FromStr for CandidateSchedule {
    type Err = &'static str;

    fn from_str(value: &str) -> Result<Self, Self::Err> {
        match value {
            "native" => Ok(Self::Native),
            "fused" => Ok(Self::Fused),
            "coset-only" => Ok(Self::CosetOnly),
            _ => Err("schedule must be native, fused, or coset-only"),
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
            CandidateSchedule::Native => NativeNtt::new(n).map(Self::Native),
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
        fn batch_evaluate_any(coeffs: &CpuBuffer<Fp>, poly_count: usize, which: &CpuBuffer<u32>, xs: &CpuBuffer<Fp4>, out: &CpuBuffer<Fp4>);
        fn mix_poly_coeffs(out: &CpuBuffer<Fp4>, mix_start: &Fp4, mix: &Fp4, input: &CpuBuffer<Fp>, combos: &CpuBuffer<u32>, input_size: usize, count: usize);
        fn eltwise_add_elem(output: &CpuBuffer<Fp>, input1: &CpuBuffer<Fp>, input2: &CpuBuffer<Fp>);
        fn eltwise_sum_extelem(output: &CpuBuffer<Fp>, input: &CpuBuffer<Fp4>);
        fn eltwise_copy_elem(output: &CpuBuffer<Fp>, input: &CpuBuffer<Fp>);
        fn eltwise_copy_elem_slice(into: &CpuBuffer<Fp>, from: &[Fp], from_rows: usize, from_cols: usize, from_offset: usize, from_stride: usize, into_offset: usize, into_stride: usize);
        fn eltwise_zeroize_elem(elems: &CpuBuffer<Fp>);
        fn fri_fold(output: &CpuBuffer<Fp>, input: &CpuBuffer<Fp>, mix: &Fp4);
        fn hash_rows(output: &CpuBuffer<Digest>, matrix: &CpuBuffer<Fp>);
        fn hash_fold(io: &CpuBuffer<Digest>, input_size: usize, output_size: usize);
        fn gather_sample(dst: &CpuBuffer<Fp>, src: &CpuBuffer<Fp>, idx: usize, size: usize, stride: usize);
        fn scatter(into: &CpuBuffer<Fp>, index: &[u32], offsets: &[u32], values: &[Fp]);
        fn prefix_products(io: &CpuBuffer<Fp4>);
        fn combos_prepare(combos: &CpuBuffer<Fp4>, coeff_u: &[Fp4], combo_count: usize, cycles: usize, reg_sizes: &[u32], reg_combo_ids: &[u32], mix: &Fp4);
        fn combos_divide(combos: &CpuBuffer<Fp4>, chunks: Vec<(usize, Vec<Fp4>)>, cycles: usize);
    }
}
