use serde_json::{json, Value};
use std::{fs, process::Command};

#[test]
fn compiler_identity_is_embedded_and_independent_of_runtime_path() {
    let run = |empty_path: bool| {
        let mut command = Command::new(env!("CARGO_BIN_EXE_ntt-bench"));
        command.args([
            "--min-log",
            "0",
            "--max-log",
            "0",
            "--repeats",
            "3",
            "--batch",
            "2",
        ]);
        if empty_path {
            command.env("PATH", "");
        }
        let output = command.output().unwrap();
        assert!(
            output.status.success(),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
        serde_json::from_slice::<Value>(&output.stdout).unwrap()["rustc"].clone()
    };

    let normal_path = run(false);
    let empty_path = run(true);
    assert_eq!(normal_path, empty_path);
    let build_identity = Value::from(
        option_env!("FINITE_FOURIER_RUSTC_VERSION").filter(|identity| !identity.is_empty()),
    );
    assert_eq!(normal_path, build_identity);
    assert_eq!(empty_path, build_identity);
}

#[test]
fn smoke_report_has_exact_results_and_bounded_metadata() {
    let output = Command::new(env!("CARGO_BIN_EXE_ntt-bench"))
        .args([
            "--min-log",
            "0",
            "--max-log",
            "5",
            "--repeats",
            "3",
            "--batch",
            "2",
        ])
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let report: Value = serde_json::from_slice(&output.stdout).unwrap();
    assert_eq!(report["worker_threads"], 1);
    let cases = report["cases"].as_array().unwrap();
    assert_eq!(
        cases
            .iter()
            .map(|row| row["n"].as_u64().unwrap())
            .collect::<Vec<_>>(),
        [1, 2, 4, 8, 16, 32]
    );
    for row in cases {
        assert_eq!(row["exact_match"], true);
        assert_eq!(row["batch"], 2);
        assert_eq!(
            row["upstream_warm_batch"]["samples_ns"]
                .as_array()
                .unwrap()
                .len(),
            3
        );
        assert_eq!(
            row["control_cold_batch"]["samples_ns"]
                .as_array()
                .unwrap()
                .len(),
            3
        );
    }
    for (n, expected) in [
        (
            1,
            json!({
                "upstream_input_payload_bytes": 8,
                "control_input_plan_workspace_payload_bytes": 8,
                "control_plan_payload_bytes": 0,
                "control_workspace_payload_bytes": 0,
                "control_inner_ntt_calls_per_transform": 0,
                "control_inner_ntt_length": 0,
                "reference_radix2_butterflies_per_transform": 0,
                "control_radix2_butterflies_per_transform": 0,
            }),
        ),
        (
            4,
            json!({
                "upstream_input_payload_bytes": 32,
                "control_input_plan_workspace_payload_bytes": 128,
                "control_plan_payload_bytes": 64,
                "control_workspace_payload_bytes": 32,
                "control_inner_ntt_calls_per_transform": 4,
                "control_inner_ntt_length": 8,
                "reference_radix2_butterflies_per_transform": 4,
                "control_radix2_butterflies_per_transform": 48,
            }),
        ),
    ] {
        let row = cases.iter().find(|row| row["n"] == n).unwrap();
        for (field, value) in expected.as_object().unwrap() {
            assert_eq!(&row[field.as_str()], value, "n={n}, {field}");
        }
    }
    let config = report["config"].as_object().unwrap();
    assert_eq!(config.len(), 5);
    assert!(!config.contains_key("output"));
    for forbidden in [
        "hostname",
        "username",
        "environment",
        "git_config",
        "working_directory",
        "inputs",
    ] {
        assert!(report.get(forbidden).is_none());
    }
}

#[test]
fn output_path_is_omitted_and_existing_report_is_preserved() {
    let directory = std::env::temp_dir().join(format!(
        "finite-fourier-lab-synthetic-output-{}",
        std::process::id()
    ));
    fs::create_dir(&directory).unwrap();
    let path = directory.join("synthetic-report.json");
    let run = || {
        Command::new(env!("CARGO_BIN_EXE_ntt-bench"))
            .args([
                "--min-log",
                "0",
                "--max-log",
                "2",
                "--repeats",
                "3",
                "--batch",
                "2",
                "--output",
            ])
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
    assert!(report["config"].get("output").is_none());
    let text = std::str::from_utf8(&original).unwrap();
    assert!(!text.contains(path.to_str().unwrap()));
    assert!(!text.contains("synthetic-report.json"));

    let second = run();
    assert!(!second.status.success());
    assert!(String::from_utf8_lossy(&second.stderr).contains("output already exists"));
    assert_eq!(fs::read(&path).unwrap(), original);
    fs::remove_file(path).unwrap();
    fs::remove_dir(directory).unwrap();
}

#[test]
fn rejects_invalid_or_unsafe_benchmark_sizes() {
    for args in [
        vec!["--max-log", "27"],
        vec!["--min-log", "5", "--max-log", "4"],
        vec!["--repeats", "2"],
        vec!["--batch", "0"],
        vec!["--max-log", "22", "--batch", "256"],
        vec!["--unknown", "1"],
    ] {
        assert!(!Command::new(env!("CARGO_BIN_EXE_ntt-bench"))
            .args(args)
            .output()
            .unwrap()
            .status
            .success());
    }
}

#[test]
fn payload_budget_error_is_explicit_including_32_bit_overflow_case() {
    let output = Command::new(env!("CARGO_BIN_EXE_ntt-bench"))
        .args(["--max-log", "22", "--batch", "82"])
        .output()
        .unwrap();
    assert!(!output.status.success());
    assert!(String::from_utf8_lossy(&output.stderr).contains("512 MiB field-payload budget"));
}
