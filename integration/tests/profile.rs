use serde_json::Value;
use std::process::Command;

#[test]
fn profiles_verify_complete_proofs_and_account_for_elapsed_time() {
    let mut proof_bytes = None;
    for schedule in ["native", "shared-powers", "linear-passes"] {
        let output = Command::new(env!("CARGO_BIN_EXE_stark-profile"))
            .args([
                "--log",
                "10",
                "--threads",
                "1",
                "--repeats",
                "1",
                "--schedule",
                schedule,
            ])
            .output()
            .unwrap();
        assert!(
            output.status.success(),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
        let report: Value = serde_json::from_slice(&output.stdout).unwrap();
        assert_eq!(
            report["schema"],
            "finite-fourier-lab/synthetic-stark-profile-v1"
        );
        assert_eq!(report["config"]["schedule"], schedule);
        assert_eq!(report["exact_seal_match"], true);
        assert_eq!(report["verified_all_samples"], true);
        let size = report["proof_bytes"].as_u64().unwrap();
        assert!(size > 0);
        assert_eq!(*proof_bytes.get_or_insert(size), size);
        let samples = report["samples"].as_array().unwrap();
        assert_eq!(samples.len(), 1);
        let sample = &samples[0];
        let phases = sample["phases"].as_array().unwrap();
        let phase_sum: u64 = phases
            .iter()
            .map(|phase| phase["inclusive_ns"].as_u64().unwrap())
            .sum();
        assert_eq!(sample["hal_inclusive_ns"], phase_sum);
        assert_eq!(
            sample["whole_proof_ns"].as_u64().unwrap(),
            phase_sum + sample["unattributed_ns"].as_u64().unwrap()
        );
        assert!(phases
            .iter()
            .all(|phase| phase["calls"].as_u64().unwrap() > 0));
        assert!(phases.iter().any(|phase| {
            phase["method"] == "batch_expand_into_evaluate_ntt"
                && phase["polynomial_count"] == 16
                && phase["input_length_per_polynomial"] == 1024
                && phase["output_length_per_polynomial"] == 4096
                && phase["expand_bits"] == 2
        }));
        for method in ["batch_evaluate_any", "mix_poly_coeffs", "fri_fold"] {
            assert!(phases.iter().any(|phase| phase["method"] == method));
        }
    }
}
