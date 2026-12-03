use std::process::Command;

#[test]
fn template_reports_verify_all_predictors_and_reject_saving() {
    for (selection, expected_strategy) in [
        (None, "partial"),
        (Some("routed"), "routed"),
        (Some("symmetric"), "symmetric"),
        (Some("partial"), "partial"),
    ] {
        let routed = expected_strategy == "routed";
        let partial = expected_strategy == "partial";
        let mut command = Command::new(env!("CARGO_BIN_EXE_paper-template"));
        command.args(["--seed", "19"]);
        if let Some(name) = selection {
            command.args(["--predictor", name]);
        }
        let result = command.output().unwrap();
        assert!(
            result.status.success(),
            "{}",
            String::from_utf8_lossy(&result.stderr)
        );
        assert!(result.stderr.is_empty());
        let report: serde_json::Value = serde_json::from_slice(&result.stdout).unwrap();
        assert_eq!(
            report["schema"],
            "finite-fourier-lab/five-query-template-v3"
        );
        assert_eq!(report["verification"]["exact_all_entries"], true);
        assert_eq!(report["parameters"]["independent_rows"], 64);
        assert_eq!(
            report["counts"]["pencil_applications"],
            if routed { 3 } else { 0 }
        );
        assert_eq!(report["scope"]["predictor"], expected_strategy);
        assert_eq!(report["scope"]["shared_rectangle_routing_executed"], routed);
        assert_eq!(
            report["scope"]["ordinary_commuting_kernel_control"],
            !routed
        );
        assert_eq!(report["scope"]["common_partial_basis_executed"], partial);
        assert_eq!(report["counts"]["ordinary_copied_elements"], 428_032);
        assert_eq!(
            report["counts"]["check_kernels"]["axis_calls"],
            if partial { 16 } else { 48 }
        );
        assert_eq!(
            report["counts"]["correction"]["axis_calls"],
            if partial { 24 } else { 160 }
        );
        assert_eq!(report["counts"]["correction"]["workspace_elements"], 8_192);
        assert_eq!(
            report["counts"]["basis_changes"]["axis_calls"],
            if partial { 512 } else { 0 }
        );
        assert!(report["counts"].get("lift").is_none());
        assert!(report["counts"].get("spectral_axis_calls").is_none());
        assert!(report["counts"].get("ordinary_row_copies").is_none());
        let axis_calls = report["budget"]["axis_calls"].as_u64().unwrap();
        let literal_axis_calls = report["budget"]["literal_unmerged_axis_calls"]
            .as_u64()
            .unwrap();
        let saved_axis_calls = report["budget"]["cached_endpoint_axis_calls_saved"]
            .as_u64()
            .unwrap();
        let expected_calls = if routed {
            2_896
        } else if partial {
            808
        } else {
            1_488
        };
        assert_eq!(axis_calls, expected_calls);
        assert_eq!(literal_axis_calls, expected_calls);
        assert_eq!(saved_axis_calls, 0);
        assert_eq!(saved_axis_calls, literal_axis_calls - axis_calls);
        assert_eq!(
            report["budget"]["query_endpoint_axis_calls_saved"],
            if routed { 3_072 } else { 0 }
        );
        assert_eq!(
            report["budget"]["field_operations_total"],
            if routed {
                40_769_776
            } else if partial {
                9_046_016
            } else {
                14_882_816
            }
        );
        assert_eq!(report["budget"]["strict_saving_before_padding"], false);
        assert_eq!(report["scope"]["full_saving_recursion_executed"], false);
        assert_eq!(report["scope"]["cyclic_ntt_executed"], false);
        assert_eq!(report["scope"]["timing_measured"], false);
        assert!(report.get("hostname").is_none());
        assert!(report.get("environment").is_none());
    }
}

#[test]
fn invalid_arguments_fail_before_execution() {
    for args in [
        vec!["--unknown"],
        vec!["--seed"],
        vec!["--seed", "-1"],
        vec!["--seed", "abc"],
        vec!["--seed", "1", "--seed", "2"],
        vec!["--predictor"],
        vec!["--predictor", "unknown"],
        vec!["--predictor", "routed", "--predictor", "symmetric"],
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
