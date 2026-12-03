//! Paired serial comparisons of the pinned CPU polynomial arithmetic contract.
use finite_fourier_lab::{
    FieldElem, Fp, NativeNtt, PlannedNtt, PolynomialPlan, PolynomialSchedule, Radix4Ntt,
};
use risc0_zkp::core::ntt::{bit_rev_32, bit_reverse, evaluate_ntt, interpolate_ntt};
use serde::Serialize;
use std::{error::Error, hint::black_box, time::Instant};

type Result<T> = std::result::Result<T, Box<dyn Error>>;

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
            median_ns: sorted[last / 2],
            p10_ns: sorted[last / 10],
            p90_ns: sorted[last * 9 / 10],
            samples_ns,
        }
    }
}

#[derive(Serialize)]
struct Config {
    logs: Vec<u32>,
    repeats: usize,
    batch: usize,
    seed: u64,
}

fn parse() -> Result<Option<Config>> {
    let mut c = Config {
        logs: vec![10, 14, 18],
        repeats: 11,
        batch: 4,
        seed: 20261203,
    };
    let mut args = std::env::args().skip(1);
    while let Some(flag) = args.next() {
        if flag == "--help" {
            println!("ntt-pipeline [--logs 10,14,18] [--repeats 11] [--batch 4] [--seed 20261203]\nSerial synthetic 4x coset-LDE arithmetic; no Merkle commitment or full proof. JSON to stdout. Use a release build.");
            return Ok(None);
        }
        let value = args.next().ok_or("missing argument value")?;
        match flag.as_str() {
            "--logs" => {
                c.logs = value
                    .split(',')
                    .map(str::parse)
                    .collect::<std::result::Result<_, _>>()?
            }
            "--repeats" => c.repeats = value.parse()?,
            "--batch" => c.batch = value.parse()?,
            "--seed" => c.seed = value.parse()?,
            _ => return Err(format!("unknown argument {flag}").into()),
        }
    }
    if c.logs.is_empty() || c.logs.len() > 21 || c.logs.iter().any(|&x| x > 20) {
        return Err("logs must contain 1..=21 values in 0..=20".into());
    }
    if !(3..=51).contains(&c.repeats) || c.repeats.is_multiple_of(2) {
        return Err("repeats must be odd and in 3..=51".into());
    }
    if !(1..=16).contains(&c.batch) {
        return Err("batch must be in 1..=16".into());
    }
    let n = 1u64 << c.logs.iter().max().unwrap();
    // Conservative bound covering fixtures, expected/working outputs, all
    // reference/candidate plans and a fresh cold plan simultaneously.
    if n * (11 * c.batch as u64 + 88) * 4 > 512 * 1024 * 1024 {
        return Err("requested benchmark exceeds the 512 MiB field-payload budget".into());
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

fn upstream_row(input: &[Fp], coefficients: &mut [Fp], expanded: &mut [Fp], powers: Option<&[Fp]>) {
    coefficients.copy_from_slice(input);
    interpolate_ntt::<Fp, Fp>(coefficients);
    let log_n = input.len().ilog2();
    for (index, value) in coefficients.iter_mut().enumerate() {
        let power = match powers {
            Some(p) => p[index],
            None => {
                let exponent = if log_n == 0 {
                    0
                } else {
                    bit_rev_32(index as u32) >> (32 - log_n)
                };
                Fp::from_u64(3).pow(exponent as usize)
            }
        };
        *value *= power;
    }
    for (out, &value) in expanded
        .as_chunks_mut::<4>()
        .0
        .iter_mut()
        .zip(coefficients.iter())
    {
        out.fill(value);
    }
    evaluate_ntt::<Fp, Fp>(expanded, 2);
    if input.len() > 1 {
        bit_reverse(coefficients);
    }
}

struct Plans {
    old_input: PlannedNtt,
    old_output: PlannedNtt,
    fused_input: Radix4Ntt,
    native_input: NativeNtt,
    pipeline: PolynomialPlan,
    fused_pipeline: PolynomialPlan,
    powers: Vec<Fp>,
}

impl Plans {
    fn new(n: usize) -> Result<Self> {
        let mut power = Fp::ONE;
        let mut powers = Vec::with_capacity(n);
        for _ in 0..n {
            powers.push(power);
            power *= Fp::from_u64(3);
        }
        if n > 1 {
            bit_reverse(&mut powers);
        }
        Ok(Self {
            old_input: PlannedNtt::new(n)?,
            old_output: PlannedNtt::new(4 * n)?,
            fused_input: Radix4Ntt::new(n)?,
            native_input: NativeNtt::new(n)?,
            pipeline: PolynomialPlan::new(n, 2)?,
            fused_pipeline: PolynomialPlan::new_with_schedule(
                n,
                2,
                PolynomialSchedule::FusedRadix4,
            )?,
            powers,
        })
    }

    fn row(
        &self,
        variant: usize,
        input: &[Fp],
        coefficients: &mut [Fp],
        expanded: &mut [Fp],
    ) -> Result<()> {
        match variant {
            0 => upstream_row(input, coefficients, expanded, None),
            1 => {
                coefficients.copy_from_slice(input);
                self.old_input.inverse(coefficients)?;
                for (i, value) in coefficients.iter_mut().enumerate() {
                    *value *= Fp::from_u64(3).pow(i);
                }
                expanded.fill(Fp::ZERO);
                expanded[..input.len()].copy_from_slice(coefficients);
                self.old_output.forward(expanded)?;
            }
            2 => upstream_row(input, coefficients, expanded, Some(&self.powers)),
            3 => self.fused_pipeline.apply(input, coefficients, expanded)?,
            4 => self.pipeline.apply(input, coefficients, expanded)?,
            _ => unreachable!(),
        }
        Ok(())
    }
}

fn poison(output: &mut [Fp], expected: &[Fp]) {
    for (value, &expected) in output.iter_mut().zip(expected) {
        *value = expected + Fp::ONE;
    }
    black_box(output);
}

fn case(c: &Config, log_n: u32) -> Result<serde_json::Value> {
    let n = 1 << log_n;
    let m = 4 * n;
    let input = fixture(n * c.batch, c.seed);
    let plans = Plans::new(n)?;
    let mut expected_c = vec![Fp::ZERO; n * c.batch];
    let mut expected_e = vec![Fp::ZERO; m * c.batch];
    // Compute reference rows independently of the measured variant dispatcher.
    for row in 0..c.batch {
        upstream_row(
            &input[row * n..(row + 1) * n],
            &mut expected_c[row * n..(row + 1) * n],
            &mut expected_e[row * m..(row + 1) * m],
            None,
        );
    }
    let mut coefficients = vec![Fp::ZERO; n * c.batch];
    let mut expanded = vec![Fp::ZERO; m * c.batch];
    let mut run = |variant: usize| -> Result<u64> {
        poison(&mut coefficients, &expected_c);
        poison(&mut expanded, &expected_e);
        let start = Instant::now();
        for row in 0..c.batch {
            plans.row(
                variant,
                black_box(&input[row * n..(row + 1) * n]),
                &mut coefficients[row * n..(row + 1) * n],
                &mut expanded[row * m..(row + 1) * m],
            )?;
        }
        let elapsed = start.elapsed().as_nanos() as u64;
        if coefficients != expected_c || expanded != expected_e {
            return Err("pipeline exact comparison failed".into());
        }
        black_box(&coefficients);
        black_box(&expanded);
        Ok(elapsed)
    };
    for _ in 0..2 {
        for variant in 0..5 {
            run(variant)?;
        }
    }
    let mut samples: [Vec<u64>; 5] = std::array::from_fn(|_| Vec::new());
    for repeat in 0..c.repeats {
        for offset in 0..5 {
            let variant = (repeat + offset) % 5;
            samples[variant].push(run(variant)?);
        }
    }
    let mut setup = Vec::new();
    let mut cold = Vec::new();
    for _ in 0..c.repeats {
        let start = Instant::now();
        let fresh = PolynomialPlan::new(n, 2)?;
        setup.push(start.elapsed().as_nanos() as u64);
        black_box(&fresh);
        drop(fresh);
        poison(&mut coefficients, &expected_c);
        poison(&mut expanded, &expected_e);
        let start = Instant::now();
        let fresh = PolynomialPlan::new(n, 2)?;
        for row in 0..c.batch {
            fresh.apply(
                black_box(&input[row * n..(row + 1) * n]),
                &mut coefficients[row * n..(row + 1) * n],
                &mut expanded[row * m..(row + 1) * m],
            )?;
        }
        cold.push(start.elapsed().as_nanos() as u64);
        if coefficients != expected_c || expanded != expected_e {
            return Err("cold exact comparison failed".into());
        }
        black_box(&fresh);
        black_box(&expanded);
    }
    let mut natural: [Vec<u64>; 6] = std::array::from_fn(|_| Vec::new());
    let mut expected_f = input.clone();
    let mut expected_i = input.clone();
    for row in expected_f.chunks_exact_mut(n) {
        finite_fourier_lab::forward(row)?;
    }
    for row in expected_i.chunks_exact_mut(n) {
        finite_fourier_lab::inverse(row)?;
    }
    for repeat in 0..c.repeats + 2 {
        for offset in 0..6 {
            let variant = (repeat + offset) % 6;
            coefficients.copy_from_slice(&input);
            let start = Instant::now();
            for row in black_box(&mut coefficients).chunks_exact_mut(n) {
                match variant {
                    0 => plans.old_input.forward(row)?,
                    1 => plans.fused_input.forward(row)?,
                    2 => plans.native_input.forward(row)?,
                    3 => plans.old_input.inverse(row)?,
                    4 => plans.fused_input.inverse(row)?,
                    5 => plans.native_input.inverse(row)?,
                    _ => unreachable!(),
                }
            }
            let elapsed = start.elapsed().as_nanos() as u64;
            let expected = if variant < 3 {
                &expected_f
            } else {
                &expected_i
            };
            if &coefficients != expected {
                return Err("natural exact comparison failed".into());
            }
            if repeat >= 2 {
                natural[variant].push(elapsed);
            }
            black_box(&coefficients);
        }
    }
    let [upstream, old, cached, fused, native] = samples.map(Samples::new);
    let [old_f, fused_f, native_f, old_i, fused_i, native_i] = natural.map(Samples::new);
    let setup = Samples::new(setup);
    let cold = Samples::new(cold);
    let ratio = |a: u64, b: u64| {
        if b > 0 {
            Some(a as f64 / b as f64)
        } else {
            None
        }
    };
    Ok(
        serde_json::json!({"n":n,"expanded_n":m,"batch":c.batch,"exact_coefficients":true,"exact_codewords":true,"exact_natural_ntt":true,
        "fused_over_upstream_ratio":ratio(fused.median_ns,upstream.median_ns),"fused_over_old_plan_ratio":ratio(fused.median_ns,old.median_ns),
        "natural_forward_ratio":ratio(fused_f.median_ns,old_f.median_ns),"natural_inverse_ratio":ratio(fused_i.median_ns,old_i.median_ns),
        "native_over_upstream_ratio":ratio(native.median_ns,upstream.median_ns),"native_over_old_plan_ratio":ratio(native.median_ns,old.median_ns),"native_over_fused_ratio":ratio(native.median_ns,fused.median_ns),
        "native_natural_forward_ratio":ratio(native_f.median_ns,old_f.median_ns),"native_natural_inverse_ratio":ratio(native_i.median_ns,old_i.median_ns),
        "plan_payload_bytes":plans.pipeline.plan_payload_bytes(),"one_pipeline_plan_setup":setup,"cold_pipeline":cold,
        "upstream_pipeline":upstream,"old_plan_pipeline":old,"cached_coset_only_pipeline":cached,"fused_pipeline":fused,"native_pipeline":native,
        "old_natural_forward":old_f,"fused_natural_forward":fused_f,"native_natural_forward":native_f,"old_natural_inverse":old_i,"fused_natural_inverse":fused_i,"native_natural_inverse":native_i}),
    )
}

fn run() -> Result<()> {
    let Some(config) = parse()? else {
        return Ok(());
    };
    let mut cases = Vec::new();
    for &log_n in &config.logs {
        cases.push(case(&config, log_n)?);
    }
    println!(
        "{}",
        serde_json::to_string_pretty(&serde_json::json!({
            "schema":"finite-fourier-lab/polynomial-pipeline-v2",
            "scope":"one-thread serial public CPU polynomial arithmetic; excludes Rayon scheduling, Merkle commitment and full proofs",
            "contract":"natural trace -> normalized interpolation -> multiply coefficient i by 3^i -> 4x LDE -> natural coefficients and codeword",
            "attribution":"conventional radix fusion, native order, cached coset powers; no new finite-Fourier recursion",
            "timing":"ns for complete batch; every pipeline includes input copy and all output preparation/reorders; setup excluded from warm; cold includes one fresh native radix2 plan; outputs poisoned with expected+ONE before every pipeline timer; destruction, poisoning and exact checks excluded equally; rotating variant order; 2 warmups",
            "memory":"field-buffer payload only; no RSS or allocator overhead; no apply-time allocation",
            "metadata":{"os":std::env::consts::OS,"architecture":std::env::consts::ARCH,"rustc":option_env!("FINITE_FOURIER_RUSTC_VERSION"),"debug_assertions":cfg!(debug_assertions),"risc0_zkp":"3.0.6","risc0_core":"3.0.2"},
            "config":config,"cases":cases
        }))?
    );
    Ok(())
}

fn main() {
    if let Err(e) = run() {
        eprintln!("ntt-pipeline: {e}");
        std::process::exit(1);
    }
}
