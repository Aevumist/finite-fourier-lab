use serde_json::Value;
use std::process::Command;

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
    assert_eq!(report["cases"].as_array().unwrap().len(), 6);
    for row in report["cases"].as_array().unwrap() {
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
