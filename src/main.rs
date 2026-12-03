use finite_fourier_lab::{forward, FieldElem, Fp, NewtonToeplitzPlan};
use serde::Serialize;
use std::{
    env, error::Error, fs::File, hint::black_box, io::Write, mem::size_of, path::PathBuf,
    process::Command, time::Instant,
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
    fn from_values(values: Vec<u64>) -> Self {
        let mut sorted = values.clone();
        sorted.sort_unstable();
        let n = sorted.len();
        Self {
            median_ns: sorted[n / 2],
            p10_ns: sorted[(n - 1) / 10],
            p90_ns: sorted[(n - 1) * 9 / 10],
            samples_ns: values,
        }
    }
}

#[derive(Serialize)]
struct Case {
    n: usize,
    batch: usize,
    exact_match: bool,
    upstream_warm_batch: Samples,
    control_warm_batch: Samples,
    control_plan_setup: Samples,
    control_cold_batch: Samples,
    control_over_upstream_warm_ratio: Option<f64>,
    upstream_input_payload_bytes: usize,
    control_input_plan_workspace_payload_bytes: usize,
    control_plan_payload_bytes: usize,
    control_workspace_payload_bytes: usize,
    control_inner_ntt_calls_per_transform: usize,
    control_inner_ntt_length: usize,
    reference_radix2_butterflies_per_transform: usize,
    control_radix2_butterflies_per_transform: usize,
}

#[derive(Serialize)]
struct Report<'a> {
    schema: &'static str,
    package_version: &'static str,
    benchmark_scope: &'static str,
    field: &'static str,
    modulus: u32,
    upstream_sdk_tag: &'static str,
    risc0_zkp_version: &'static str,
    risc0_core_version: &'static str,
    os: &'static str,
    architecture: &'static str,
    rustc: Option<String>,
    debug_assertions: bool,
    worker_threads: usize,
    timing: &'static str,
    memory: &'static str,
    config: &'a Config,
    cases: Vec<Case>,
}

fn parse() -> Result<Option<Config>> {
    let mut c = Config {
        min_log: 4,
        max_log: 12,
        repeats: 11,
        batch: 1,
        seed: 20261203,
        output: None,
    };
    let mut args = env::args().skip(1);
    while let Some(flag) = args.next() {
        if flag == "--help" || flag == "-h" {
            println!("ntt-bench [--min-log 4] [--max-log 12] [--repeats 11] [--batch 1] [--seed 20261203] [--output results/run.json]\n\nExact single-thread BabyBear forward transforms. The Newton-Toeplitz control uses conventional NTTs, not the new asymptotic recursion. Run with --release for timings. Output never includes inputs, hostname, username, paths, environment variables, or Git configuration.");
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
    if c.min_log > c.max_log || c.max_log > 22 {
        return Err(
            "require 0 <= min-log <= max-log <= 22 (the CLI has a practical size cap)".into(),
        );
    }
    if !(3..=1001).contains(&c.repeats) || c.repeats.is_multiple_of(2) {
        return Err("repeats must be odd and in 3..=1001".into());
    }
    if !(1..=256).contains(&c.batch) {
        return Err("batch must be in 1..=256".into());
    }
    // Inputs, oracle and working buffers, plus two simultaneously live control plans/workspaces.
    let estimated_field_bytes =
        (1u64 << c.max_log) * (3 * c.batch as u64 + 12) * size_of::<Fp>() as u64;
    if estimated_field_bytes > 512 * 1024 * 1024 {
        return Err(
            "requested benchmark exceeds the 512 MiB field-payload budget; reduce batch or max-log"
                .into(),
        );
    }
    if c.output.as_ref().is_some_and(|p| p.exists()) {
        return Err("output already exists; choose a new filename".into());
    }
    Ok(Some(c))
}

fn synthetic_input(count: usize, seed: u64) -> Vec<Fp> {
    let mut state = seed;
    (0..count)
        .map(|_| {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            Fp::from_u64(state)
        })
        .collect()
}

fn upstream_batch(values: &mut [Fp], n: usize) -> Result<()> {
    for row in values.chunks_exact_mut(n) {
        forward(row)?;
    }
    Ok(())
}

fn control_batch(values: &mut [Fp], plan: &NewtonToeplitzPlan, workspace: &mut [Fp]) -> Result<()> {
    for row in values.chunks_exact_mut(plan.length()) {
        plan.apply(row, workspace)?;
    }
    Ok(())
}

fn time_apply(
    input: &[Fp],
    working: &mut [Fp],
    apply: impl FnOnce(&mut [Fp]) -> Result<()>,
) -> Result<u64> {
    working.copy_from_slice(input);
    let start = Instant::now();
    apply(black_box(working))?;
    let elapsed = start.elapsed().as_nanos() as u64;
    black_box(working);
    Ok(elapsed)
}

fn benchmark(c: &Config, log_n: u32) -> Result<Case> {
    let n = 1usize << log_n;
    let input = synthetic_input(n * c.batch, c.seed);
    let mut expected = input.clone();
    upstream_batch(&mut expected, n)?;
    let mut working = input.clone();
    let plan = NewtonToeplitzPlan::new(n)?;
    let mut workspace = vec![Fp::ZERO; plan.workspace_len()];
    control_batch(&mut working, &plan, &mut workspace)?;
    if working != expected {
        return Err(format!("exact comparison failed at n={n}").into());
    }

    let sample_upstream =
        |working: &mut [Fp]| time_apply(&input, working, |x| upstream_batch(x, n));
    let mut sample_control = |working: &mut [Fp]| {
        time_apply(&input, working, |x| control_batch(x, &plan, &mut workspace))
    };
    for _ in 0..2 {
        sample_upstream(&mut working)?;
        sample_control(&mut working)?;
    }
    let mut upstream = Vec::with_capacity(c.repeats);
    let mut control = Vec::with_capacity(c.repeats);
    for repeat in 0..c.repeats {
        // Alternate order to reduce systematic first/second measurement bias.
        if repeat.is_multiple_of(2) {
            upstream.push(sample_upstream(&mut working)?);
            control.push(sample_control(&mut working)?);
        } else {
            control.push(sample_control(&mut working)?);
            upstream.push(sample_upstream(&mut working)?);
        }
    }

    let mut setup = Vec::with_capacity(c.repeats);
    let mut cold = Vec::with_capacity(c.repeats);
    for _ in 0..c.repeats {
        let start = Instant::now();
        let new_plan = NewtonToeplitzPlan::new(n)?;
        setup.push(start.elapsed().as_nanos() as u64);
        black_box(&new_plan);
        drop(new_plan);

        working.copy_from_slice(&input);
        let start = Instant::now();
        let new_plan = NewtonToeplitzPlan::new(n)?;
        let mut new_workspace = vec![Fp::ZERO; new_plan.workspace_len()];
        control_batch(black_box(&mut working), &new_plan, &mut new_workspace)?;
        cold.push(start.elapsed().as_nanos() as u64);
        if working != expected {
            return Err(format!("cold exact comparison failed at n={n}").into());
        }
        black_box(&working);
    }

    let upstream = Samples::from_values(upstream);
    let control = Samples::from_values(control);
    let ratio =
        (upstream.median_ns > 0).then(|| control.median_ns as f64 / upstream.median_ns as f64);
    let input_bytes = input.len() * size_of::<Fp>();
    let workspace_bytes = workspace.len() * size_of::<Fp>();
    let plan_bytes = plan.plan_payload_bytes();
    let inner_length = plan.workspace_len();
    let inner_calls = if inner_length == 0 { 0 } else { 4 };
    let inner_butterflies = if inner_length == 0 {
        0
    } else {
        inner_calls * (inner_length / 2) * inner_length.ilog2() as usize
    };
    Ok(Case {
        n,
        batch: c.batch,
        exact_match: true,
        upstream_warm_batch: upstream,
        control_warm_batch: control,
        control_plan_setup: Samples::from_values(setup),
        control_cold_batch: Samples::from_values(cold),
        control_over_upstream_warm_ratio: ratio,
        upstream_input_payload_bytes: input_bytes,
        control_input_plan_workspace_payload_bytes: input_bytes + plan_bytes + workspace_bytes,
        control_plan_payload_bytes: plan_bytes,
        control_workspace_payload_bytes: workspace_bytes,
        control_inner_ntt_calls_per_transform: inner_calls,
        control_inner_ntt_length: inner_length,
        reference_radix2_butterflies_per_transform: n / 2 * log_n as usize,
        control_radix2_butterflies_per_transform: inner_butterflies,
    })
}

fn run() -> Result<()> {
    let Some(c) = parse()? else {
        return Ok(());
    };
    let mut cases = Vec::new();
    for log_n in c.min_log..=c.max_log {
        cases.push(benchmark(&c, log_n)?);
    }
    let rustc = Command::new("rustc")
        .arg("--version")
        .output()
        .ok()
        .filter(|r| r.status.success())
        .and_then(|r| String::from_utf8(r.stdout).ok())
        .map(|s| s.trim().to_owned());
    let report = Report {
        schema: "finite-fourier-lab/benchmark-v1", package_version: env!("CARGO_PKG_VERSION"),
        benchmark_scope: "single-thread core NTT; serial synthetic batch; no HAL, GPU, or zkVM proof",
        field: "BabyBear", modulus: risc0_core::field::baby_bear::P,
        upstream_sdk_tag: "v3.1.0", risc0_zkp_version: "3.0.6", risc0_core_version: "3.0.2",
        os: env::consts::OS, architecture: env::consts::ARCH, rustc,
        debug_assertions: cfg!(debug_assertions), worker_threads: 1,
        timing: "ns per complete serial batch; 2 warmups; alternating warm order; input reset excluded for both; bit reversal and internal copies included; cold includes plan and workspace allocation; deallocation excluded",
        memory: "logical field-buffer payload, not process RSS; excludes allocator overhead, fixture copies and benchmark storage",
        config: &c, cases,
    };
    let json = serde_json::to_string_pretty(&report)? + "\n";
    if let Some(path) = &c.output {
        let mut file = File::create_new(path)?;
        file.write_all(json.as_bytes())?;
    } else {
        print!("{json}");
    }
    Ok(())
}

fn main() {
    if let Err(error) = run() {
        eprintln!("ntt-bench: {error}");
        std::process::exit(1);
    }
}
