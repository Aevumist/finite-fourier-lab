//! Same-process comparisons of reusable plans and the pinned scalar upstream NTT.
use finite_fourier_lab::{forward, inverse, FieldElem, Fp, PlannedNtt};
use serde::Serialize;
use std::{
    env,
    error::Error,
    fs::File,
    hint::black_box,
    io::Write,
    path::{Path, PathBuf},
    time::Instant,
};

type Result<T> = std::result::Result<T, Box<dyn Error>>;

#[derive(Serialize)]
struct Config {
    min_log: u32,
    max_log: u32,
    repeats: usize,
    batch: usize,
    seed: u64,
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
struct Case {
    n: usize,
    batch: usize,
    exact_forward: bool,
    exact_inverse: bool,
    upstream_forward_batch: Samples,
    planned_forward_batch: Samples,
    upstream_inverse_batch: Samples,
    planned_inverse_batch: Samples,
    one_plan_setup: Samples,
    planned_cold_forward_batch: Samples,
    planned_over_upstream_forward_ratio: Option<f64>,
    planned_over_upstream_inverse_ratio: Option<f64>,
    planned_cold_over_upstream_forward_ratio: Option<f64>,
    estimated_forward_transforms_to_amortize_setup: Option<f64>,
    plan_payload_bytes: usize,
    input_payload_bytes: usize,
}

#[derive(Serialize)]
struct Report<'a> {
    schema: &'static str,
    scope: &'static str,
    attribution: &'static str,
    field: &'static str,
    modulus: u32,
    risc0_zkp_version: &'static str,
    risc0_core_version: &'static str,
    rustc: Option<&'static str>,
    os: &'static str,
    architecture: &'static str,
    debug_assertions: bool,
    worker_threads: usize,
    timing: &'static str,
    memory: &'static str,
    config: &'a Config,
    cases: Vec<Case>,
}

fn parse() -> Result<Option<Config>> {
    let mut c = Config {
        min_log: 10,
        max_log: 20,
        repeats: 11,
        batch: 4,
        seed: 20261203,
        output: None,
    };
    let mut args = env::args().skip(1);
    while let Some(flag) = args.next() {
        if flag == "--help" || flag == "-h" {
            println!("ntt-compare [--min-log 10] [--max-log 20] [--repeats 11] [--batch 4] [--seed 20261203] [--output results/planned-run.json]\n\nExact natural-order forward/inverse BabyBear transforms, one thread. Conventional cached-twiddle plan; no new asymptotic recursion. Use a release build for timing. Reports contain synthetic measurements and allowlisted metadata only.");
            return Ok(None);
        }
        let value = args
            .next()
            .ok_or_else(|| format!("missing value for {flag}"))?;
        match flag.as_str() {
            "--min-log" => c.min_log = value.parse()?,
            "--max-log" => c.max_log = value.parse()?,
            "--repeats" => c.repeats = value.parse()?,
            "--batch" => c.batch = value.parse()?,
            "--seed" => c.seed = value.parse()?,
            "--output" => c.output = Some(PathBuf::from(value)),
            _ => return Err(format!("unknown argument {flag}").into()),
        }
    }
    if c.min_log > c.max_log || c.max_log > 20 {
        return Err("require 0 <= min-log <= max-log <= 20".into());
    }
    if !(3..=51).contains(&c.repeats) || c.repeats.is_multiple_of(2) {
        return Err("repeats must be odd and in 3..=51".into());
    }
    if !(1..=64).contains(&c.batch) {
        return Err("batch must be in 1..=64".into());
    }
    // Four input-sized vectors and two live two-direction plans, in u64 on all hosts.
    if (1u64 << c.max_log) * (4 * c.batch as u64 + 4) * 4 > 512 * 1024 * 1024 {
        return Err("requested benchmark exceeds the 512 MiB field-payload budget".into());
    }
    if let Some(path) = &c.output {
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
    Ok(Some(c))
}

fn fixture(n: usize, seed: u64) -> Vec<Fp> {
    let mut state = seed;
    (0..n)
        .map(|_| {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            Fp::from_u64(state)
        })
        .collect()
}

fn apply_batch(values: &mut [Fp], n: usize, apply: impl Fn(&mut [Fp]) -> Result<()>) -> Result<()> {
    for row in values.chunks_exact_mut(n) {
        apply(row)?;
    }
    Ok(())
}

fn sample(
    input: &[Fp],
    expected: &[Fp],
    working: &mut [Fp],
    apply: impl FnOnce(&mut [Fp]) -> Result<()>,
) -> Result<u64> {
    working.copy_from_slice(input);
    let start = Instant::now();
    apply(black_box(working))?;
    let elapsed = start.elapsed().as_nanos() as u64;
    if working != expected {
        return Err("exact comparison failed".into());
    }
    black_box(working);
    Ok(elapsed)
}

fn ratio(a: u64, b: u64) -> Option<f64> {
    (b > 0).then(|| a as f64 / b as f64)
}

fn benchmark(c: &Config, log_n: u32) -> Result<Case> {
    let n = 1usize << log_n;
    let input = fixture(n * c.batch, c.seed);
    let mut forward_goal = input.clone();
    let mut inverse_goal = input.clone();
    apply_batch(&mut forward_goal, n, |x| Ok(forward(x)?))?;
    apply_batch(&mut inverse_goal, n, |x| Ok(inverse(x)?))?;
    let mut working = input.clone();
    let plan = PlannedNtt::new(n)?;

    let upstream_forward = |working: &mut [Fp]| {
        sample(&input, &forward_goal, working, |x| {
            apply_batch(x, n, |row| Ok(forward(row)?))
        })
    };
    let planned_forward = |working: &mut [Fp]| {
        sample(&input, &forward_goal, working, |x| {
            apply_batch(x, n, |row| Ok(plan.forward(row)?))
        })
    };
    let upstream_inverse = |working: &mut [Fp]| {
        sample(&input, &inverse_goal, working, |x| {
            apply_batch(x, n, |row| Ok(inverse(row)?))
        })
    };
    let planned_inverse = |working: &mut [Fp]| {
        sample(&input, &inverse_goal, working, |x| {
            apply_batch(x, n, |row| Ok(plan.inverse(row)?))
        })
    };
    for _ in 0..2 {
        upstream_forward(&mut working)?;
        planned_forward(&mut working)?;
        upstream_inverse(&mut working)?;
        planned_inverse(&mut working)?;
    }
    let mut uf = Vec::with_capacity(c.repeats);
    let mut pf = Vec::with_capacity(c.repeats);
    let mut ui = Vec::with_capacity(c.repeats);
    let mut pi = Vec::with_capacity(c.repeats);
    for repeat in 0..c.repeats {
        // Alternate both candidate/reference order and which direction is first.
        if repeat.is_multiple_of(2) {
            uf.push(upstream_forward(&mut working)?);
            pf.push(planned_forward(&mut working)?);
            ui.push(upstream_inverse(&mut working)?);
            pi.push(planned_inverse(&mut working)?);
        } else {
            pi.push(planned_inverse(&mut working)?);
            ui.push(upstream_inverse(&mut working)?);
            pf.push(planned_forward(&mut working)?);
            uf.push(upstream_forward(&mut working)?);
        }
    }
    let mut setup = Vec::with_capacity(c.repeats);
    let mut cold = Vec::with_capacity(c.repeats);
    for _ in 0..c.repeats {
        let start = Instant::now();
        let fresh = PlannedNtt::new(n)?;
        setup.push(start.elapsed().as_nanos() as u64);
        black_box(&fresh);
        drop(fresh);

        working.copy_from_slice(&input);
        let start = Instant::now();
        let fresh = PlannedNtt::new(n)?;
        apply_batch(black_box(&mut working), n, |x| Ok(fresh.forward(x)?))?;
        cold.push(start.elapsed().as_nanos() as u64);
        if working != forward_goal {
            return Err("cold exact comparison failed".into());
        }
        black_box(&working);
        black_box(&fresh);
    }
    let uf = Samples::new(uf);
    let pf = Samples::new(pf);
    let ui = Samples::new(ui);
    let pi = Samples::new(pi);
    let setup = Samples::new(setup);
    let cold = Samples::new(cold);
    let amortization = uf
        .median_ns
        .checked_sub(pf.median_ns)
        .filter(|d| *d > 0)
        .map(|saving| setup.median_ns as f64 * c.batch as f64 / saving as f64);
    Ok(Case {
        n,
        batch: c.batch,
        exact_forward: true,
        exact_inverse: true,
        planned_over_upstream_forward_ratio: ratio(pf.median_ns, uf.median_ns),
        planned_over_upstream_inverse_ratio: ratio(pi.median_ns, ui.median_ns),
        planned_cold_over_upstream_forward_ratio: ratio(cold.median_ns, uf.median_ns),
        estimated_forward_transforms_to_amortize_setup: amortization,
        upstream_forward_batch: uf,
        planned_forward_batch: pf,
        upstream_inverse_batch: ui,
        planned_inverse_batch: pi,
        one_plan_setup: setup,
        planned_cold_forward_batch: cold,
        plan_payload_bytes: plan.plan_payload_bytes(),
        input_payload_bytes: input.len() * 4,
    })
}

fn run() -> Result<()> {
    let Some(config) = parse()? else {
        return Ok(());
    };
    let mut cases = Vec::new();
    for log_n in config.min_log..=config.max_log {
        cases.push(benchmark(&config, log_n)?);
    }
    let report = Report {
        schema: "finite-fourier-lab/planned-comparison-v1",
        scope: "one-thread portable Rust core operators, serial synthetic batches; no production HAL, explicit SIMD backend, GPU or full proof",
        attribution: "conventional cached-twiddle NTT engineering; not the finite-Fourier saving recursion",
        field: "BabyBear", modulus: risc0_core::field::baby_bear::P,
        risc0_zkp_version: "3.0.6", risc0_core_version: "3.0.2",
        rustc: option_env!("FINITE_FOURIER_RUSTC_VERSION").filter(|s| !s.is_empty()),
        os: env::consts::OS, architecture: env::consts::ARCH,
        debug_assertions: cfg!(debug_assertions), worker_threads: 1,
        timing: "ns; warm and cold samples cover a complete serial batch; setup covers one two-direction plan; two warmups per warm path; alternating order; input reset and exact checks excluded equally; natural-order permutations and inverse normalization included; cold includes a fresh plan; deallocation excluded; no cache flush",
        memory: "retained field-buffer payload only; excludes Vec headers, allocator overhead, fixture/working copies and RSS; amortization is an estimate from median setup divided by median per-transform warm saving",
        config: &config, cases,
    };
    let text = serde_json::to_string_pretty(&report)? + "\n";
    if let Some(path) = &config.output {
        File::create_new(path)?.write_all(text.as_bytes())?;
    } else {
        print!("{text}");
    }
    Ok(())
}

fn main() {
    if let Err(error) = run() {
        eprintln!("ntt-compare: {error}");
        std::process::exit(1);
    }
}
