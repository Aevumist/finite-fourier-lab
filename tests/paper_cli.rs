use std::process::Command;

#[test]
fn routed_template_report_verifies_the_complete_operator_and_rejects_saving() {
    let result = Command::new(env!("CARGO_BIN_EXE_paper-template"))
        .args(["--seed", "19"])
        .output()
        .unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    assert!(result.stderr.is_empty());
    let report: serde_json::Value = serde_json::from_slice(&result.stdout).unwrap();
    assert_eq!(report["schema"], "finite-fourier-lab/routed-template-v1");
    assert_eq!(report["verification"]["exact_all_entries"], true);
    assert_eq!(report["parameters"]["independent_rows"], 64);
    assert_eq!(report["counts"]["pencil_applications"], 12);
    assert_eq!(report["counts"]["ordinary_copied_elements"], 690_176);
    assert!(report["counts"].get("ordinary_row_copies").is_none());
    let axis_calls = report["budget"]["axis_calls"].as_u64().unwrap();
    let literal_axis_calls = report["budget"]["literal_unmerged_axis_calls"]
        .as_u64()
        .unwrap();
    let saved_axis_calls = report["budget"]["cached_endpoint_axis_calls_saved"]
        .as_u64()
        .unwrap();
    assert_eq!(axis_calls, 18_624);
    assert_eq!(literal_axis_calls, 21_696);
    assert_eq!(saved_axis_calls, 3_072);
    assert_eq!(saved_axis_calls, literal_axis_calls - axis_calls);
    assert_eq!(report["budget"]["strict_saving_before_padding"], false);
    assert_eq!(report["scope"]["full_saving_recursion_executed"], false);
    assert_eq!(report["scope"]["cyclic_ntt_executed"], false);
    assert_eq!(report["scope"]["timing_measured"], false);
    assert!(report.get("hostname").is_none());
    assert!(report.get("environment").is_none());
}

#[test]
fn invalid_arguments_fail_before_execution() {
    for args in [
        vec!["--unknown"],
        vec!["--seed"],
        vec!["--seed", "-1"],
        vec!["--seed", "abc"],
        vec!["--seed", "1", "--seed", "2"],
    ] {
        let result = Command::new(env!("CARGO_BIN_EXE_paper-template"))
            .args(args)
            .output()
            .unwrap();
        assert!(!result.status.success());
        assert!(result.stdout.is_empty());
        assert!(!result.stderr.is_empty());
    }
}
