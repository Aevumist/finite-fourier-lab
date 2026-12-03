use serde_json::Value;
use std::{
    fs,
    process::Command,
    time::{SystemTime, UNIX_EPOCH},
};

fn command() -> Command {
    let mut command = Command::new(env!("CARGO_BIN_EXE_finite-fourier-stark"));
    command.args(["--log", "10", "--repeats", "3", "--threads", "1"]);
    command
}

#[test]
fn verified_report_has_consistent_samples_and_only_public_metadata() {
    let nonce = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .unwrap()
        .as_nanos();
    let directory = std::env::temp_dir().join(format!(
        "finite-fourier-synthetic-stark-{}-{nonce}",
        std::process::id()
    ));
    fs::create_dir(&directory).unwrap();
    let path = directory.join("report.json");
    let output = command().arg("--output").arg(&path).output().unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert!(output.stdout.is_empty());
    let original = fs::read(&path).unwrap();
    let report: Value = serde_json::from_slice(&original).unwrap();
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
    assert_eq!(report["schema"], "finite-fourier-lab/synthetic-stark-v1");
    assert_eq!(report["exact_seal_match"], true);
    assert_eq!(report["verified_all_samples"], true);
    assert!(report["proof_bytes"].as_u64().unwrap() > 0);
    assert_eq!(report["proof_bytes"].as_u64().unwrap() % 4, 0);
    assert!(report["candidate_cache_payload_bytes"].as_u64().unwrap() > 0);
    let config = report["config"].as_object().unwrap();
    assert_eq!(config.len(), 4);
    for key in ["log_n", "repeats", "threads", "seed"] {
        assert!(config[key].is_u64());
    }
    assert_eq!(
        report["rustc"],
        Value::from(option_env!("FINITE_FOURIER_RUSTC_VERSION").filter(|s| !s.is_empty()))
    );
    assert!(!std::str::from_utf8(&original)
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
    fs::remove_file(path).unwrap();
    fs::remove_dir(directory).unwrap();
}
