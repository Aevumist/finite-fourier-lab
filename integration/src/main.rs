mod circuit;
mod hal;

use crate::{
    circuit::{expected_code_root, prove, verify_seal, Witness},
    hal::{CandidateSchedule, PlannedCpuHal},
};
use rayon::ThreadPoolBuilder;
use risc0_zkp::{
    core::hash::{sha::Sha256HashSuite, HashSuite},
    field::baby_bear::BabyBear,
    hal::cpu::CpuHal,
};
use serde::Serialize;
use std::{
    env,
    error::Error,
    fs::File,
    hint::black_box,
    io::Write,
    path::{Path, PathBuf},
    str::FromStr,
    time::Instant,
};

type Result<T> = std::result::Result<T, Box<dyn Error + Send + Sync>>;

#[derive(Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "kebab-case")]
enum ReferenceKind {
    Upstream,
    Native,
    SharedPowers,
}

impl FromStr for ReferenceKind {
    type Err = &'static str;

    fn from_str(value: &str) -> std::result::Result<Self, Self::Err> {
        match value {
            "upstream" => Ok(Self::Upstream),
            "native" => Ok(Self::Native),
            "shared-powers" => Ok(Self::SharedPowers),
            _ => Err("reference must be upstream or native; additional reference: shared-powers"),
        }
    }
}

// Dispatch only at the proof boundary: the benchmark does not add a HAL wrapper
// or method-level timers to either measured backend.
enum ReferenceHal {
    Upstream(CpuHal<BabyBear>),
    Native(PlannedCpuHal),
    SharedPowers(PlannedCpuHal),
}

impl ReferenceHal {
    fn new(kind: ReferenceKind, suite: HashSuite<BabyBear>) -> Self {
        match kind {
            ReferenceKind::Upstream => Self::Upstream(CpuHal::new(suite)),
            ReferenceKind::Native => {
                Self::Native(PlannedCpuHal::new(suite, CandidateSchedule::Native))
            }
            ReferenceKind::SharedPowers => {
                Self::SharedPowers(PlannedCpuHal::new(suite, CandidateSchedule::SharedPowers))
            }
        }
    }

    fn prove(&self, witness: &Witness) -> Vec<u32> {
        match self {
            Self::Upstream(hal) => prove(hal, witness),
            Self::Native(hal) | Self::SharedPowers(hal) => prove(hal, witness),
        }
    }

    fn description(&self) -> &'static str {
        match self {
            Self::Upstream(_) => "Unmodified CpuHal<BabyBear>, SHA-256, same fixed Rayon pool and exact synthetic witness",
            Self::Native(_) => CandidateSchedule::Native.description(),
            Self::SharedPowers(_) => CandidateSchedule::SharedPowers.description(),
        }
    }
}

#[derive(Serialize)]
struct Config {
    log_n: usize,
    repeats: usize,
    threads: usize,
    seed: u64,
    schedule: CandidateSchedule,
    reference: ReferenceKind,
    #[serde(skip)]
    output: Option<PathBuf>,
}

#[derive(Serialize)]
struct Samples {
    samples_ns: Vec<u64>,
    median_ns: u64,
    p10_ns: u64,
    p90_ns: u64,
}

impl Samples {
    fn new(samples_ns: Vec<u64>) -> Self {
        let mut sorted = samples_ns.clone();
        sorted.sort_unstable();
        let last = sorted.len() - 1;
        Self {
            median_ns: sorted[sorted.len() / 2],
            p10_ns: sorted[last / 10],
            p90_ns: sorted[last * 9 / 10],
            samples_ns,
        }
    }
}

#[derive(Serialize)]
struct Report {
    schema: &'static str,
    scope: &'static str,
    statement: &'static str,
    baseline: &'static str,
    candidate: &'static str,
    timing: &'static str,
    statistics: &'static str,
    memory: &'static str,
    os: &'static str,
    architecture: &'static str,
    rustc: Option<&'static str>,
    debug_assertions: bool,
    config: Config,
    proof_bytes: usize,
    exact_seal_match: bool,
    verified_all_samples: bool,
    baseline_warm_proof: Samples,
    candidate_warm_proof: Samples,
    baseline_cold_proof: Samples,
    candidate_cold_proof: Samples,
    baseline_warm_verification: Samples,
    candidate_warm_verification: Samples,
    baseline_cold_verification: Samples,
    candidate_cold_verification: Samples,
    warm_speedup: Option<f64>,
    cold_speedup: Option<f64>,
    candidate_cache_payload_bytes: usize,
}

fn parse() -> Result<Option<Config>> {
    let mut config = Config {
        log_n: 13,
        repeats: 3,
        threads: 2,
        seed: 20261203,
        schedule: CandidateSchedule::Native,
        reference: ReferenceKind::Upstream,
        output: None,
    };
    let mut args = env::args().skip(1);
    while let Some(flag) = args.next() {
        if flag == "--help" || flag == "-h" {
            println!("finite-fourier-stark [--log 13] [--repeats 3] [--threads 2] [--seed 20261203] [--schedule native|fused|coset-only|shared-powers|parallel-mix|fri-powers|linear-passes] [--reference upstream|native|shared-powers] [--output results/run.json]\n\nReal synthetic core STARK generation and verification using pinned RISC Zero; not a zkVM receipt, Groth16 proof, or production-security claim. All inputs are public deterministic fixtures. The default candidate schedule is native and the default reference is the original upstream CpuHal. Use native or shared-powers as the reference to measure incremental gains over the corresponding optimized implementation. Every seal is checked against an independent upstream proof regardless of the timed reference. Use a release build for timing.");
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
            "--reference" => config.reference = value.parse()?,
            "--output" => config.output = Some(PathBuf::from(value)),
            _ => return Err(format!("unknown argument {flag}").into()),
        }
    }
    if !(10..=16).contains(&config.log_n) {
        return Err("log must be in 10..=16".into());
    }
    if !(3..=11).contains(&config.repeats) || config.repeats.is_multiple_of(2) {
        return Err("repeats must be odd and in 3..=11".into());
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

fn timed<T>(operation: impl FnOnce() -> T) -> (u64, T) {
    let start = Instant::now();
    let value = operation();
    let elapsed = start.elapsed().as_nanos() as u64;
    (elapsed, value)
}

fn benchmark(config: Config) -> Result<Report> {
    let suite = Sha256HashSuite::<BabyBear>::new_suite();
    let witness = Witness::new(config.log_n, config.seed);
    let expected_root = expected_code_root(&suite, &witness);
    let upstream = CpuHal::new(suite.clone());
    let candidate = PlannedCpuHal::new(suite.clone(), config.schedule);
    // The correctness oracle always remains the unmodified upstream HAL, even
    // when the timed reference is the previously optimized Native schedule.
    let expected_seal = prove(&upstream, &witness);
    verify_seal(&suite, &expected_seal, config.log_n, &expected_root)?;
    let baseline = match config.reference {
        ReferenceKind::Upstream => ReferenceHal::Upstream(upstream),
        ReferenceKind::Native | ReferenceKind::SharedPowers => {
            ReferenceHal::new(config.reference, suite.clone())
        }
    };
    let verify_output = |seal: &[u32]| -> Result<u64> {
        let start = Instant::now();
        verify_seal(&suite, seal, config.log_n, &expected_root)?;
        let elapsed = start.elapsed().as_nanos() as u64;
        if seal != expected_seal {
            return Err("candidate or repeated proof differs from upstream seal".into());
        }
        black_box(seal);
        Ok(elapsed)
    };
    // One complete verified proof warms each backend; candidate caches are
    // populated only by actual production HAL calls made during proving.
    // The upstream oracle proof above already warmed the upstream reference.
    if config.reference != ReferenceKind::Upstream {
        verify_output(&baseline.prove(&witness))?;
    }
    verify_output(&prove(&candidate, &witness))?;
    let mut bw = Vec::with_capacity(config.repeats);
    let mut cw = Vec::with_capacity(config.repeats);
    let mut bc = Vec::with_capacity(config.repeats);
    let mut cc = Vec::with_capacity(config.repeats);
    let mut bwv = Vec::with_capacity(config.repeats);
    let mut cwv = Vec::with_capacity(config.repeats);
    let mut bcv = Vec::with_capacity(config.repeats);
    let mut ccv = Vec::with_capacity(config.repeats);
    for repeat in 0..config.repeats {
        for candidate_first in [repeat.is_multiple_of(2), !repeat.is_multiple_of(2)] {
            if candidate_first {
                let (elapsed, seal) = timed(|| prove(&candidate, black_box(&witness)));
                cwv.push(verify_output(&seal)?);
                cw.push(elapsed);
            } else {
                let (elapsed, seal) = timed(|| baseline.prove(black_box(&witness)));
                bwv.push(verify_output(&seal)?);
                bw.push(elapsed);
            }
        }
    }
    for repeat in 0..config.repeats {
        for candidate_first in [!repeat.is_multiple_of(2), repeat.is_multiple_of(2)] {
            if candidate_first {
                let (elapsed, (fresh, seal)) = timed(|| {
                    let fresh = PlannedCpuHal::new(suite.clone(), config.schedule);
                    let seal = prove(&fresh, black_box(&witness));
                    (fresh, seal)
                });
                ccv.push(verify_output(&seal)?);
                cc.push(elapsed);
                black_box(&fresh);
            } else {
                let (elapsed, (fresh, seal)) = timed(|| {
                    let fresh = ReferenceHal::new(config.reference, suite.clone());
                    let seal = fresh.prove(black_box(&witness));
                    (fresh, seal)
                });
                bcv.push(verify_output(&seal)?);
                bc.push(elapsed);
                black_box(&fresh);
            }
        }
    }
    let bw = Samples::new(bw);
    let cw = Samples::new(cw);
    let bc = Samples::new(bc);
    let cc = Samples::new(cc);
    Ok(Report {
        schema: "finite-fourier-lab/synthetic-stark-v3",
        scope: "Complete synthetic core STARK seal generated by risc0-zkp 3.0.6 and accepted by its independent verifier; no zkVM execution, recursion, Groth16 wrapping, or zero-knowledge masking claim",
        statement: "The committed product column equals the rowwise product of two public deterministic operand columns; operand commitment and trace length independently fixed by the verifier; accumulator column is constrained to zero",
        baseline: baseline.description(),
        candidate: config.schedule.description(),
        timing: "ns per complete proof; includes host buffer allocations/copies, commitments, constraint evaluation, DEEP/FRI and seal generation; excludes deterministic fixture generation, expected code-root computation, verification and comparisons; warm uses one prior complete proof per backend; cold includes fresh HAL and on-demand cache construction, excludes final HAL/cache and seal drops; alternating backend order; same Rayon thread count; no cache flushing; separate verification fields time the upstream verifier and fixed-statement check, excluding seal comparisons",
        statistics: "All raw samples retained; medians use the middle sorted sample; p10/p90 use sorted[floor((sample_count-1)*p)] and are descriptive, not confidence intervals; with three samples p90 equals the median; speedups are the baseline median divided by the candidate median within this process",
        memory: "Retained candidate twiddle/coset field-buffer payload only; excludes maps, Arc/Mutex, allocator overhead, proof buffers and process RSS",
        os: env::consts::OS,
        architecture: env::consts::ARCH,
        rustc: option_env!("FINITE_FOURIER_RUSTC_VERSION").filter(|s| !s.is_empty()),
        debug_assertions: cfg!(debug_assertions),
        proof_bytes: expected_seal.len() * 4,
        exact_seal_match: true,
        verified_all_samples: true,
        warm_speedup: (cw.median_ns > 0).then(|| bw.median_ns as f64 / cw.median_ns as f64),
        cold_speedup: (cc.median_ns > 0).then(|| bc.median_ns as f64 / cc.median_ns as f64),
        baseline_warm_proof: bw,
        candidate_warm_proof: cw,
        baseline_cold_proof: bc,
        candidate_cold_proof: cc,
        baseline_warm_verification: Samples::new(bwv),
        candidate_warm_verification: Samples::new(cwv),
        baseline_cold_verification: Samples::new(bcv),
        candidate_cold_verification: Samples::new(ccv),
        candidate_cache_payload_bytes: candidate.cache_payload_bytes(),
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
    let report = pool.install(|| benchmark(config))?;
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
        eprintln!("finite-fourier-stark: {error}");
        std::process::exit(1);
    }
}
