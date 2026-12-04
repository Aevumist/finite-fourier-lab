use serde_json::Value;
use std::{
    fs,
    path::Path,
    process::Command,
    time::{SystemTime, UNIX_EPOCH},
};

fn command() -> Command {
    let mut command = Command::new(env!("CARGO_BIN_EXE_finite-fourier-stark"));
    command.args(["--log", "10", "--repeats", "3", "--threads", "1"]);
    command
}

fn check_report(
    original: &[u8],
    path: &Path,
    schedule: &str,
    candidate_label: &str,
    reference: &str,
) -> Value {
    let report: Value = serde_json::from_slice(original).unwrap();
    let mut keys: Vec<_> = report
        .as_object()
        .unwrap()
        .keys()
        .map(String::as_str)
        .collect();
    let mut allowed = [
        "schema",
        "scope",
        "statement",
        "baseline",
        "candidate",
        "timing",
        "statistics",
        "memory",
        "os",
        "architecture",
        "rustc",
        "debug_assertions",
        "config",
        "proof_bytes",
        "exact_seal_match",
        "verified_all_samples",
        "baseline_warm_proof",
        "candidate_warm_proof",
        "baseline_cold_proof",
        "candidate_cold_proof",
        "baseline_warm_verification",
        "candidate_warm_verification",
        "baseline_cold_verification",
        "candidate_cold_verification",
        "warm_speedup",
        "cold_speedup",
        "candidate_cache_payload_bytes",
    ];
    keys.sort_unstable();
    allowed.sort_unstable();
    assert_eq!(keys, allowed);
    assert_eq!(report["schema"], "finite-fourier-lab/synthetic-stark-v3");
    let baseline_label = match reference {
        "upstream" => "Unmodified CpuHal<BabyBear>",
        "native" => "cached NativeNtt radix-2",
        "shared-powers" => "conventional shared powers",
        _ => panic!("unexpected reference"),
    };
    assert!(report["baseline"]
        .as_str()
        .unwrap()
        .contains(baseline_label));
    assert!(report["candidate"]
        .as_str()
        .unwrap()
        .contains(candidate_label));
    assert!(report["statement"]
        .as_str()
        .unwrap()
        .starts_with("The committed product column"));
    assert!(report["statistics"]
        .as_str()
        .unwrap()
        .contains("with three samples p90 equals the median"));
    assert_eq!(report["exact_seal_match"], true);
    assert_eq!(report["verified_all_samples"], true);
    assert!(report["proof_bytes"].as_u64().unwrap() > 0);
    assert_eq!(report["proof_bytes"].as_u64().unwrap() % 4, 0);
    assert!(report["candidate_cache_payload_bytes"].as_u64().unwrap() > 0);
    let config = report["config"].as_object().unwrap();
    assert_eq!(config.len(), 6);
    for key in ["log_n", "repeats", "threads", "seed"] {
        assert!(config[key].is_u64());
    }
    assert_eq!(config["schedule"], schedule);
    assert_eq!(config["reference"], reference);
    assert_eq!(
        report["rustc"],
        Value::from(option_env!("FINITE_FOURIER_RUSTC_VERSION").filter(|s| !s.is_empty()))
    );
    assert!(!std::str::from_utf8(original)
        .unwrap()
        .contains(path.to_str().unwrap()));
    for key in [
        "baseline_warm_proof",
        "candidate_warm_proof",
        "baseline_cold_proof",
        "candidate_cold_proof",
        "baseline_warm_verification",
        "candidate_warm_verification",
        "baseline_cold_verification",
        "candidate_cold_verification",
    ] {
        let item = &report[key];
        let values: Vec<_> = item["samples_ns"]
            .as_array()
            .unwrap()
            .iter()
            .map(|v| v.as_u64().unwrap())
            .collect();
        assert_eq!(values.len(), 3);
        let min = *values.iter().min().unwrap();
        let max = *values.iter().max().unwrap();
        let middle = (values.iter().map(|v| u128::from(*v)).sum::<u128>()
            - u128::from(min)
            - u128::from(max)) as u64;
        assert_eq!(item["median_ns"], middle);
        assert_eq!(item["p10_ns"], min);
        assert_eq!(item["p90_ns"], middle);
    }
    for (speedup, baseline, candidate) in [
        (
            "warm_speedup",
            "baseline_warm_proof",
            "candidate_warm_proof",
        ),
        (
            "cold_speedup",
            "baseline_cold_proof",
            "candidate_cold_proof",
        ),
    ] {
        let expected = report[baseline]["median_ns"].as_f64().unwrap()
            / report[candidate]["median_ns"].as_f64().unwrap();
        assert!((report[speedup].as_f64().unwrap() - expected).abs() <= expected.abs() * 1e-12);
    }
    report
}

#[test]
fn verified_reports_cover_all_schedules_and_only_public_metadata() {
    let nonce = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .unwrap()
        .as_nanos();
    let directory = std::env::temp_dir().join(format!(
        "finite-fourier-synthetic-stark-{}-{nonce}",
        std::process::id()
    ));
    fs::create_dir(&directory).unwrap();
    let mut proof_bytes = None;
    let schedules = [
        ("native", "NativeNtt radix-2"),
        ("fused", "Radix4Ntt fused"),
        ("coset-only", "cached bit-reversed powers of three only"),
        ("shared-powers", "conventional shared powers"),
        (
            "parallel-mix",
            "coefficient-tiled polynomial mixing; unchanged upstream FRI fold",
        ),
        (
            "fri-powers",
            "shared FRI challenge powers and parallel output chunks; unchanged upstream polynomial mixing",
        ),
        (
            "linear-passes",
            "coefficient-tiled polynomial mixing and shared FRI challenge powers",
        ),
    ];
    for &(schedule, label) in &schedules {
        let path = directory.join(format!("{schedule}.json"));
        let mut process = command();
        // Omitting the flag also checks that native is the default schedule.
        if schedule != "native" {
            process.args(["--schedule", schedule]);
        }
        let output = process.arg("--output").arg(&path).output().unwrap();
        assert!(
            output.status.success(),
            "schedule {schedule}: {}",
            String::from_utf8_lossy(&output.stderr)
        );
        assert!(output.stdout.is_empty());
        let original = fs::read(&path).unwrap();
        // The omitted reference flag must retain the original upstream comparison.
        let report = check_report(&original, &path, schedule, label, "upstream");
        let size = report["proof_bytes"].as_u64().unwrap();
        assert_eq!(*proof_bytes.get_or_insert(size), size);
        if schedule == "coset-only" {
            assert_eq!(report["candidate_cache_payload_bytes"], 4 * (1 << 10));
        }
    }
    for (reference, schedule, label) in [
        ("native", "fused", "Radix4Ntt fused"),
        (
            "shared-powers",
            "linear-passes",
            "coefficient-tiled polynomial mixing and shared FRI challenge powers",
        ),
    ] {
        let path = directory.join(format!("{reference}-reference.json"));
        let output = command()
            .args(["--reference", reference, "--schedule", schedule, "--output"])
            .arg(&path)
            .output()
            .unwrap();
        assert!(
            output.status.success(),
            "{reference} reference: {}",
            String::from_utf8_lossy(&output.stderr)
        );
        assert!(output.stdout.is_empty());
        let report = check_report(&fs::read(&path).unwrap(), &path, schedule, label, reference);
        assert_eq!(report["proof_bytes"].as_u64(), proof_bytes);
        fs::remove_file(path).unwrap();
    }
    let path = directory.join("native.json");
    let original = fs::read(&path).unwrap();
    let second = command().arg("--output").arg(&path).output().unwrap();
    assert!(!second.status.success());
    assert!(String::from_utf8_lossy(&second.stderr).contains("output already exists"));
    assert_eq!(fs::read(&path).unwrap(), original);
    let missing = command()
        .arg("--output")
        .arg(directory.join("missing/report.json"))
        .output()
        .unwrap();
    assert!(!missing.status.success());
    assert!(String::from_utf8_lossy(&missing.stderr)
        .contains("output parent must be an existing directory"));
    for (schedule, _) in schedules {
        fs::remove_file(directory.join(format!("{schedule}.json"))).unwrap();
    }
    fs::remove_dir(directory).unwrap();
}

#[test]
fn invalid_cli_arguments_are_rejected() {
    for (args, message) in [
        (
            vec!["--schedule", "unknown"],
            "schedule must be native, fused, or coset-only",
        ),
        (vec!["--schedule"], "missing value for --schedule"),
        (
            vec!["--reference", "unknown"],
            "reference must be upstream or native",
        ),
        (vec!["--reference"], "missing value for --reference"),
        (vec!["--log", "9"], "log must be in 10..=16"),
        (vec!["--log", "17"], "log must be in 10..=16"),
        (vec!["--repeats", "4"], "repeats must be odd and in 3..=11"),
        (vec!["--threads", "0"], "threads must be in 1..=8"),
        (vec!["--threads", "9"], "threads must be in 1..=8"),
    ] {
        let output = command().args(args).output().unwrap();
        assert!(!output.status.success());
        assert!(output.stdout.is_empty());
        assert!(String::from_utf8_lossy(&output.stderr).contains(message));
    }
}
