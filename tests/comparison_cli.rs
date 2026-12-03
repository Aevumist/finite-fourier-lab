use serde_json::Value;
use std::{
    fs,
    process::Command,
    time::{SystemTime, UNIX_EPOCH},
};

fn small_comparison() -> Command {
    let mut command = Command::new(env!("CARGO_BIN_EXE_ntt-compare"));
    command.args([
        "--min-log",
        "0",
        "--max-log",
        "3",
        "--repeats",
        "3",
        "--batch",
        "2",
    ]);
    command
}

fn assert_public_metadata(report: &Value) {
    let mut expected = [
        "schema",
        "scope",
        "attribution",
        "field",
        "modulus",
        "risc0_zkp_version",
        "risc0_core_version",
        "rustc",
        "os",
        "architecture",
        "debug_assertions",
        "worker_threads",
        "timing",
        "memory",
        "config",
        "cases",
    ];
    expected.sort_unstable();
    let mut actual: Vec<_> = report
        .as_object()
        .unwrap()
        .keys()
        .map(String::as_str)
        .collect();
    actual.sort_unstable();
    assert_eq!(actual, expected);

    let config = report["config"].as_object().unwrap();
    assert_eq!(config.len(), 5);
    for name in ["min_log", "max_log", "repeats", "batch", "seed"] {
        assert!(config[name].is_u64(), "{name}");
    }
    assert_eq!(report["schema"], "finite-fourier-lab/planned-comparison-v1");
    assert_eq!(report["worker_threads"], 1);
    assert_eq!(report["field"], "BabyBear");
    assert_eq!(report["modulus"], 2_013_265_921u64);
    assert_eq!(
        report["rustc"],
        Value::from(option_env!("FINITE_FOURIER_RUSTC_VERSION").filter(|s| !s.is_empty()))
    );
}

// With three samples, the published floor-index convention makes p10 the
// minimum and p90 the middle value. Compute that middle without sorting.
fn verify_three_samples(samples: &Value) -> u64 {
    let values: Vec<_> = samples["samples_ns"]
        .as_array()
        .unwrap()
        .iter()
        .map(|v| v.as_u64().unwrap())
        .collect();
    assert_eq!(values.len(), 3);
    let minimum = *values.iter().min().unwrap();
    let maximum = *values.iter().max().unwrap();
    let middle = (values.iter().map(|&v| u128::from(v)).sum::<u128>()
        - u128::from(minimum)
        - u128::from(maximum)) as u64;
    assert_eq!(samples["median_ns"], middle);
    assert_eq!(samples["p10_ns"], minimum);
    assert_eq!(samples["p90_ns"], middle);
    middle
}

fn assert_optional_number(actual: &Value, expected: Option<f64>) {
    match expected {
        None => assert!(actual.is_null()),
        Some(expected) => {
            let actual = actual.as_f64().unwrap();
            assert!((actual - expected).abs() <= expected.abs().max(1.0) * 1e-12);
        }
    }
}

#[test]
fn comparison_report_has_exact_directions_and_consistent_statistics() {
    let output = small_comparison().output().unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let report: Value = serde_json::from_slice(&output.stdout).unwrap();
    assert_public_metadata(&report);
    let timing = report["timing"].as_str().unwrap();
    assert!(timing.contains("complete serial batch"));
    assert!(timing.contains("setup covers one two-direction plan"));
    let cases = report["cases"].as_array().unwrap();
    assert_eq!(
        cases
            .iter()
            .map(|c| c["n"].as_u64().unwrap())
            .collect::<Vec<_>>(),
        [1, 2, 4, 8]
    );
    for case in cases {
        assert_eq!(case["batch"], 2);
        assert_eq!(case["exact_forward"], true);
        assert_eq!(case["exact_inverse"], true);
        let forward_upstream = verify_three_samples(&case["upstream_forward_batch"]);
        let forward_planned = verify_three_samples(&case["planned_forward_batch"]);
        let inverse_upstream = verify_three_samples(&case["upstream_inverse_batch"]);
        let inverse_planned = verify_three_samples(&case["planned_inverse_batch"]);
        let setup = verify_three_samples(&case["one_plan_setup"]);
        let cold = verify_three_samples(&case["planned_cold_forward_batch"]);
        for (name, numerator, denominator) in [
            (
                "planned_over_upstream_forward_ratio",
                forward_planned,
                forward_upstream,
            ),
            (
                "planned_over_upstream_inverse_ratio",
                inverse_planned,
                inverse_upstream,
            ),
            (
                "planned_cold_over_upstream_forward_ratio",
                cold,
                forward_upstream,
            ),
        ] {
            let expected = if denominator == 0 {
                None
            } else {
                Some(numerator as f64 / denominator as f64)
            };
            assert_optional_number(&case[name], expected);
        }
        let amortization = if forward_planned < forward_upstream {
            let saved_ns_per_transform = (forward_upstream - forward_planned) as f64 / 2.0;
            Some(setup as f64 / saved_ns_per_transform)
        } else {
            None
        };
        assert_optional_number(
            &case["estimated_forward_transforms_to_amortize_setup"],
            amortization,
        );
    }
    for (n, input_bytes, plan_bytes) in [(1, 8, 0), (4, 32, 24)] {
        let case = cases.iter().find(|c| c["n"] == n).unwrap();
        assert_eq!(case["input_payload_bytes"], input_bytes);
        assert_eq!(case["plan_payload_bytes"], plan_bytes);
    }
}

#[test]
fn comparison_output_validates_parent_omits_destination_and_preserves_existing_file() {
    let nonce = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .unwrap()
        .as_nanos();
    let directory = std::env::temp_dir().join(format!(
        "finite-fourier-lab-synthetic-comparison-{}-{nonce}",
        std::process::id()
    ));
    fs::create_dir(&directory).unwrap();
    let path = directory.join("synthetic-comparison.json");
    let run = || {
        small_comparison()
            .arg("--output")
            .arg(&path)
            .output()
            .unwrap()
    };
    let first = run();
    assert!(
        first.status.success(),
        "{}",
        String::from_utf8_lossy(&first.stderr)
    );
    assert!(first.stdout.is_empty());
    let original = fs::read(&path).unwrap();
    let report: Value = serde_json::from_slice(&original).unwrap();
    assert_public_metadata(&report);
    let text = std::str::from_utf8(&original).unwrap();
    assert!(!text.contains(path.to_str().unwrap()));
    assert!(!text.contains("synthetic-comparison.json"));

    let second = run();
    assert!(!second.status.success());
    assert!(String::from_utf8_lossy(&second.stderr).contains("output already exists"));
    assert_eq!(fs::read(&path).unwrap(), original);

    for invalid in [
        directory.join("missing/report.json"),
        path.join("report.json"),
    ] {
        let output = small_comparison()
            .arg("--output")
            .arg(invalid)
            .output()
            .unwrap();
        assert!(!output.status.success());
        assert!(output.stdout.is_empty());
        assert!(String::from_utf8_lossy(&output.stderr)
            .contains("output parent must be an existing directory"));
    }
    assert!(!directory.join("missing").exists());

    let bare_name = small_comparison()
        .current_dir(&directory)
        .args(["--output", "bare.json"])
        .output()
        .unwrap();
    assert!(bare_name.status.success());
    let bare_report: Value =
        serde_json::from_slice(&fs::read(directory.join("bare.json")).unwrap()).unwrap();
    assert_public_metadata(&bare_report);
    fs::remove_file(directory.join("bare.json")).unwrap();
    fs::remove_file(path).unwrap();
    fs::remove_dir(directory).unwrap();
}

#[test]
fn comparison_rejects_invalid_sizes_and_excessive_payload_before_running() {
    for args in [
        vec!["--max-log", "21"],
        vec!["--min-log", "4", "--max-log", "3"],
        vec!["--repeats", "4"],
        vec!["--batch", "0"],
        vec!["--batch", "65"],
    ] {
        assert!(!Command::new(env!("CARGO_BIN_EXE_ntt-compare"))
            .args(args)
            .output()
            .unwrap()
            .status
            .success());
    }
    let output = Command::new(env!("CARGO_BIN_EXE_ntt-compare"))
        .args(["--max-log", "20", "--batch", "32"])
        .output()
        .unwrap();
    assert!(!output.status.success());
    assert!(String::from_utf8_lossy(&output.stderr).contains("512 MiB field-payload budget"));
}
