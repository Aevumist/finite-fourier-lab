//! Method-level locating profile for the same public synthetic STARK workload.
//!
//! Instrumentation lives in this executable only. Its elapsed times include
//! profiler overhead and must not be used as production benchmark results.

#[path = "../circuit.rs"]
mod circuit;
#[path = "../hal.rs"]
mod hal;

use crate::{
    circuit::{expected_code_root, prove, verify_seal, Witness},
    hal::{CandidateSchedule, PlannedCpuHal},
};
use rayon::ThreadPoolBuilder;
use risc0_zkp::{
    core::{
        digest::Digest,
        hash::{sha::Sha256HashSuite, HashSuite},
    },
    field::baby_bear::{BabyBear, Elem as Fp, ExtElem as Fp4},
    hal::{cpu::CpuHal, Buffer, Hal},
};
use serde::Serialize;
use std::{
    collections::BTreeMap,
    env,
    error::Error,
    fmt::Debug,
    fs::File,
    hint::black_box,
    io::Write,
    mem,
    path::{Path, PathBuf},
    sync::Mutex,
    time::Instant,
};

type Result<T> = std::result::Result<T, Box<dyn Error + Send + Sync>>;

#[derive(PartialEq, Eq, PartialOrd, Ord, Serialize)]
struct PhaseKey {
    method: &'static str,
    polynomial_count: Option<usize>,
    input_length_per_polynomial: Option<usize>,
    output_length_per_polynomial: Option<usize>,
    expand_bits: Option<usize>,
}

impl PhaseKey {
    fn plain(method: &'static str) -> Self {
        Self {
            method,
            polynomial_count: None,
            input_length_per_polynomial: None,
            output_length_per_polynomial: None,
            expand_bits: None,
        }
    }

    fn transform(
        method: &'static str,
        count: usize,
        input_elements: usize,
        output_elements: usize,
        expand_bits: Option<usize>,
    ) -> Self {
        Self {
            method,
            polynomial_count: Some(count),
            input_length_per_polynomial: input_elements.checked_div(count),
            output_length_per_polynomial: output_elements.checked_div(count),
            expand_bits,
        }
    }
}

#[derive(Default)]
struct Counters {
    calls: u64,
    inclusive_ns: u64,
}

#[derive(Serialize)]
struct Phase {
    #[serde(flatten)]
    key: PhaseKey,
    calls: u64,
    inclusive_ns: u64,
}

struct ProfiledHal<H> {
    inner: H,
    counters: Mutex<BTreeMap<PhaseKey, Counters>>,
}

impl<H> ProfiledHal<H> {
    fn new(inner: H) -> Self {
        Self {
            inner,
            counters: Mutex::new(BTreeMap::new()),
        }
    }

    fn measure<T>(&self, key: PhaseKey, operation: impl FnOnce() -> T) -> T {
        let start = Instant::now();
        let value = operation();
        let elapsed = start.elapsed().as_nanos() as u64;
        let mut counters = self.counters.lock().unwrap();
        let entry = counters.entry(key).or_default();
        entry.calls += 1;
        entry.inclusive_ns += elapsed;
        value
    }

    fn take_phases(&self) -> Vec<Phase> {
        mem::take(&mut *self.counters.lock().unwrap())
            .into_iter()
            .map(|(key, counters)| Phase {
                key,
                calls: counters.calls,
                inclusive_ns: counters.inclusive_ns,
            })
            .collect()
    }

    fn clear_phases(&mut self) {
        self.counters.get_mut().unwrap().clear();
    }
}

macro_rules! timed_delegate {
    ($(fn $name:ident($($arg:ident: $ty:ty),* $(,)?) $(-> $ret:ty)?;)*) => {$ (
        #[allow(clippy::too_many_arguments)]
        fn $name(&self, $($arg: $ty),*) $(-> $ret)? {
            self.measure(PhaseKey::plain(stringify!($name)), || {
                self.inner.$name($($arg),*)
            })
        }
    )*};
}

impl<H> Hal for ProfiledHal<H>
where
    H: Hal<Field = BabyBear, Elem = Fp, ExtElem = Fp4>,
{
    type Field = BabyBear;
    type Elem = Fp;
    type ExtElem = Fp4;
    type Buffer<T: Clone + Debug + PartialEq> = H::Buffer<T>;

    const CHECK_SIZE: usize = H::CHECK_SIZE;

    fn batch_interpolate_ntt(&self, io: &H::Buffer<Fp>, count: usize) {
        let key = PhaseKey::transform("batch_interpolate_ntt", count, io.size(), io.size(), None);
        self.measure(key, || self.inner.batch_interpolate_ntt(io, count));
    }

    fn batch_expand_into_evaluate_ntt(
        &self,
        output: &H::Buffer<Fp>,
        input: &H::Buffer<Fp>,
        count: usize,
        expand_bits: usize,
    ) {
        let key = PhaseKey::transform(
            "batch_expand_into_evaluate_ntt",
            count,
            input.size(),
            output.size(),
            Some(expand_bits),
        );
        self.measure(key, || {
            self.inner
                .batch_expand_into_evaluate_ntt(output, input, count, expand_bits)
        });
    }

    fn batch_bit_reverse(&self, io: &H::Buffer<Fp>, count: usize) {
        let key = PhaseKey::transform("batch_bit_reverse", count, io.size(), io.size(), None);
        self.measure(key, || self.inner.batch_bit_reverse(io, count));
    }

    fn zk_shift(&self, io: &H::Buffer<Fp>, count: usize) {
        let key = PhaseKey::transform("zk_shift", count, io.size(), io.size(), None);
        self.measure(key, || self.inner.zk_shift(io, count));
    }

    // Each call delegates to the inner HAL, so any calls it makes internally
    // remain inside its inclusive duration and are not counted a second time.
    // Default allocation helpers are delegated too, avoiding nested timers.
    timed_delegate! {
        fn has_unified_memory() -> bool;
        fn get_hash_suite() -> &HashSuite<BabyBear>;
        fn alloc_digest(name: &'static str, size: usize) -> H::Buffer<Digest>;
        fn alloc_elem(name: &'static str, size: usize) -> H::Buffer<Fp>;
        fn alloc_extelem(name: &'static str, size: usize) -> H::Buffer<Fp4>;
        fn alloc_u32(name: &'static str, size: usize) -> H::Buffer<u32>;
        fn alloc_elem_init(name: &'static str, size: usize, value: Fp) -> H::Buffer<Fp>;
        fn alloc_extelem_zeroed(name: &'static str, size: usize) -> H::Buffer<Fp4>;
        fn copy_from_digest(name: &'static str, values: &[Digest]) -> H::Buffer<Digest>;
        fn copy_from_elem(name: &'static str, values: &[Fp]) -> H::Buffer<Fp>;
        fn copy_from_extelem(name: &'static str, values: &[Fp4]) -> H::Buffer<Fp4>;
        fn copy_from_u32(name: &'static str, values: &[u32]) -> H::Buffer<u32>;
        fn batch_evaluate_any(coeffs: &H::Buffer<Fp>, poly_count: usize, which: &H::Buffer<u32>, xs: &H::Buffer<Fp4>, out: &H::Buffer<Fp4>);
        fn mix_poly_coeffs(out: &H::Buffer<Fp4>, mix_start: &Fp4, mix: &Fp4, input: &H::Buffer<Fp>, combos: &H::Buffer<u32>, input_size: usize, count: usize);
        fn eltwise_add_elem(output: &H::Buffer<Fp>, input1: &H::Buffer<Fp>, input2: &H::Buffer<Fp>);
        fn eltwise_sum_extelem(output: &H::Buffer<Fp>, input: &H::Buffer<Fp4>);
        fn eltwise_copy_elem(output: &H::Buffer<Fp>, input: &H::Buffer<Fp>);
        fn eltwise_copy_elem_slice(into: &H::Buffer<Fp>, from: &[Fp], from_rows: usize, from_cols: usize, from_offset: usize, from_stride: usize, into_offset: usize, into_stride: usize);
        fn eltwise_zeroize_elem(elems: &H::Buffer<Fp>);
        fn fri_fold(output: &H::Buffer<Fp>, input: &H::Buffer<Fp>, mix: &Fp4);
        fn hash_rows(output: &H::Buffer<Digest>, matrix: &H::Buffer<Fp>);
        fn hash_fold(io: &H::Buffer<Digest>, input_size: usize, output_size: usize);
        fn gather_sample(dst: &H::Buffer<Fp>, src: &H::Buffer<Fp>, idx: usize, size: usize, stride: usize);
        fn scatter(into: &H::Buffer<Fp>, index: &[u32], offsets: &[u32], values: &[Fp]);
        fn prefix_products(io: &H::Buffer<Fp4>);
        fn combos_prepare(combos: &H::Buffer<Fp4>, coeff_u: &[Fp4], combo_count: usize, cycles: usize, reg_sizes: &[u32], reg_combo_ids: &[u32], mix: &Fp4);
        fn combos_divide(combos: &H::Buffer<Fp4>, chunks: Vec<(usize, Vec<Fp4>)>, cycles: usize);
    }
}

#[derive(Serialize)]
struct Config {
    log_n: usize,
    repeats: usize,
    threads: usize,
    seed: u64,
    schedule: CandidateSchedule,
    #[serde(skip)]
    output: Option<PathBuf>,
}

#[derive(Serialize)]
struct ProfileSample {
    whole_proof_ns: u64,
    hal_inclusive_ns: u64,
    unattributed_ns: u64,
    phases: Vec<Phase>,
}

#[derive(Serialize)]
struct Report {
    schema: &'static str,
    scope: &'static str,
    candidate: &'static str,
    timing: &'static str,
    config: Config,
    proof_bytes: usize,
    exact_seal_match: bool,
    verified_all_samples: bool,
    candidate_cache_payload_bytes: usize,
    samples: Vec<ProfileSample>,
}

fn parse() -> Result<Option<Config>> {
    let mut config = Config {
        log_n: 13,
        repeats: 3,
        threads: 2,
        seed: 20261203,
        schedule: CandidateSchedule::Native,
        output: None,
    };
    let mut args = env::args().skip(1);
    while let Some(flag) = args.next() {
        if flag == "--help" || flag == "-h" {
            println!("stark-profile [--log 13] [--repeats 3] [--threads 2] [--seed 20261203] [--schedule native|fused|coset-only|shared-powers|parallel-mix|fri-powers|linear-passes] [--output results/profile.json]\n\nLocate costs of the selected HAL in the public synthetic core STARK. Records method-level inclusive wall times, call counts, NTT dimensions, and whole-proof residual. All seals must exactly match an independent upstream proof and pass its verifier. Instrumentation affects elapsed times; use finite-fourier-stark for paired performance measurements.");
            return Ok(None);
        }
        let value = args
            .next()
            .ok_or_else(|| format!("missing value for {flag}"))?;
        match flag.as_str() {
            "--log" => config.log_n = value.parse()?,
            "--repeats" => config.repeats = value.parse()?,
            "--threads" => config.threads = value.parse()?,
            "--seed" => config.seed = value.parse()?,
            "--schedule" => config.schedule = value.parse()?,
            "--output" => config.output = Some(PathBuf::from(value)),
            _ => return Err(format!("unknown argument {flag}").into()),
        }
    }
    if !(10..=16).contains(&config.log_n) {
        return Err("log must be in 10..=16".into());
    }
    if !(1..=7).contains(&config.repeats) {
        return Err("repeats must be in 1..=7".into());
    }
    if !(1..=8).contains(&config.threads) {
        return Err("threads must be in 1..=8".into());
    }
    if let Some(path) = &config.output {
        if path.exists() {
            return Err("output already exists; choose a new filename".into());
        }
        let parent = path
            .parent()
            .filter(|p| !p.as_os_str().is_empty())
            .unwrap_or_else(|| Path::new("."));
        if !parent.is_dir() {
            return Err("output parent must be an existing directory".into());
        }
    }
    Ok(Some(config))
}

fn profile(config: Config) -> Result<Report> {
    let suite = Sha256HashSuite::<BabyBear>::new_suite();
    let witness = Witness::new(config.log_n, config.seed);
    let expected_root = expected_code_root(&suite, &witness);
    let upstream = CpuHal::new(suite.clone());
    let expected_seal = prove(&upstream, &witness);
    verify_seal(&suite, &expected_seal, config.log_n, &expected_root)?;
    let check = |seal: &[u32]| -> Result<()> {
        verify_seal(&suite, seal, config.log_n, &expected_root)?;
        if seal != expected_seal {
            return Err("profiled proof differs from upstream seal".into());
        }
        black_box(seal);
        Ok(())
    };

    let mut hal = ProfiledHal::new(PlannedCpuHal::new(suite.clone(), config.schedule));
    check(&prove(&hal, &witness))?;
    // Populate caches with a complete verified proof, then discard its profile.
    hal.clear_phases();
    let mut samples = Vec::with_capacity(config.repeats);
    for _ in 0..config.repeats {
        let start = Instant::now();
        let seal = prove(&hal, black_box(&witness));
        let whole_proof_ns = start.elapsed().as_nanos() as u64;
        let phases = hal.take_phases();
        let hal_inclusive_ns = phases.iter().map(|phase| phase.inclusive_ns).sum();
        let unattributed_ns = whole_proof_ns
            .checked_sub(hal_inclusive_ns)
            .ok_or("HAL timings overlap or exceed the whole-proof duration")?;
        check(&seal)?;
        samples.push(ProfileSample {
            whole_proof_ns,
            hal_inclusive_ns,
            unattributed_ns,
            phases,
        });
    }
    Ok(Report {
        schema: "finite-fourier-lab/synthetic-stark-profile-v1",
        scope: "Locating profile of the selected HAL on a public synthetic core STARK; instrumented durations are not production benchmark results or evidence of a speedup; no zkVM, recursion, Groth16 wrapping, or zero-knowledge masking claim",
        candidate: config.schedule.description(),
        timing: "One prior complete verified proof warms caches. Each method duration is inclusive wall time inside the underlying HAL call, including any Rayon work; internal HAL calls are not separately instrumented. Counts group identical method and transform dimensions. Whole-proof time includes profiler overhead and all proving work. Unattributed time is whole proof minus the sum of nonoverlapping HAL call durations; it includes circuit evaluation, direct buffer access, transcript work, and profiler bookkeeping. Verification, seal comparison, fixture and expected-root generation, profile extraction, and final HAL/cache and seal drops are outside the proof timer. No cold-cache or speedup claim.",
        proof_bytes: expected_seal.len() * 4,
        exact_seal_match: true,
        verified_all_samples: true,
        candidate_cache_payload_bytes: hal.inner.cache_payload_bytes(),
        samples,
        config,
    })
}

fn run() -> Result<()> {
    let Some(config) = parse()? else {
        return Ok(());
    };
    let pool = ThreadPoolBuilder::new()
        .num_threads(config.threads)
        .build()?;
    let report = pool.install(|| profile(config))?;
    let text = serde_json::to_string_pretty(&report)? + "\n";
    if let Some(path) = &report.config.output {
        File::create_new(path)?.write_all(text.as_bytes())?;
    } else {
        print!("{text}");
    }
    Ok(())
}

fn main() {
    if let Err(error) = run() {
        eprintln!("stark-profile: {error}");
        std::process::exit(1);
    }
}
