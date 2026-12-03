use finite_fourier_lab::{FieldElem, Fp, PolynomialPlan, RootsOfUnity};
use risc0_zkp::core::ntt::{bit_rev_32, bit_reverse, evaluate_ntt, interpolate_ntt};

fn fixture(n: usize) -> Vec<Fp> {
    (0..n)
        .map(|i| Fp::from_u64((i * i + 7 * i + 3) as u64))
        .collect()
}

#[test]
fn dense_polynomial_definition_fixes_coset_order_and_normalization() {
    for log_n in 0..=4 {
        let n = 1 << log_n;
        let original = fixture(n);
        let root = Fp::ROU_FWD[log_n];
        let evaluate = |point: Fp| {
            original
                .iter()
                .rev()
                .fold(Fp::ZERO, |sum, &c| sum * point + c)
        };
        let trace: Vec<_> = (0..n).map(|i| evaluate(root.pow(i))).collect();
        for e in 0..=3 {
            let plan = PolynomialPlan::new(n, e).unwrap();
            let mut coefficients = vec![Fp::ZERO; n];
            let mut expanded = vec![Fp::ZERO; n << e];
            plan.apply(&trace, &mut coefficients, &mut expanded)
                .unwrap();
            let three = Fp::from_u64(3);
            let expected_coefficients: Vec<_> = original
                .iter()
                .enumerate()
                .map(|(i, &c)| c * three.pow(i))
                .collect();
            let larger_root = Fp::ROU_FWD[log_n + e];
            let expected_evaluations: Vec<_> = (0..n << e)
                .map(|i| evaluate(three * larger_root.pow(i)))
                .collect();
            assert_eq!(
                coefficients, expected_coefficients,
                "coefficients n={n} e={e}"
            );
            assert_eq!(expanded, expected_evaluations, "codeword n={n} e={e}");
        }
    }
}

#[test]
fn matches_native_prover_contract_for_multiple_distinct_rows() {
    for log_n in [1, 5, 10, 14] {
        let n = 1 << log_n;
        for e in [0, 1, 2, 3] {
            let plan = PolynomialPlan::new(n, e).unwrap();
            for row in 0..2 {
                let input: Vec<_> = fixture(n)
                    .into_iter()
                    .map(|x| x + Fp::from_u64(row))
                    .collect();
                let mut expected_coefficients = input.clone();
                interpolate_ntt::<Fp, Fp>(&mut expected_coefficients);
                for (i, value) in expected_coefficients.iter_mut().enumerate() {
                    let exponent = bit_rev_32(i as u32) >> (32 - log_n);
                    *value *= Fp::from_u64(3).pow(exponent as usize);
                }
                let mut expected_expanded: Vec<_> = expected_coefficients
                    .iter()
                    .flat_map(|&x| std::iter::repeat_n(x, 1 << e))
                    .collect();
                evaluate_ntt::<Fp, Fp>(&mut expected_expanded, e);
                bit_reverse(&mut expected_coefficients);
                let mut coefficients = vec![Fp::ZERO; n];
                let mut expanded = vec![Fp::ZERO; n << e];
                plan.apply(&input, &mut coefficients, &mut expanded)
                    .unwrap();
                assert_eq!(coefficients, expected_coefficients);
                assert_eq!(expanded, expected_expanded);
            }
        }
    }
}

#[test]
fn invalid_buffers_are_rejected_before_any_output_changes() {
    assert!(PolynomialPlan::new(0, 2).is_err());
    assert!(PolynomialPlan::new(3, 2).is_err());
    assert!(PolynomialPlan::new(8, usize::MAX).is_err());
    assert!(PolynomialPlan::new(1 << 27, 1).is_err());
    let plan = PolynomialPlan::new(8, 2).unwrap();
    for (input_len, coefficient_len, expanded_len) in
        [(7, 8, 32), (8, 7, 32), (8, 8, 31), (9, 8, 32)]
    {
        let input = fixture(input_len);
        let mut coefficients = fixture(coefficient_len);
        let mut expanded = fixture(expanded_len);
        let before = (coefficients.clone(), expanded.clone());
        assert!(plan
            .apply(&input, &mut coefficients, &mut expanded)
            .is_err());
        assert_eq!((coefficients, expanded), before);
    }
}

#[test]
fn reports_retained_field_payload() {
    for (n, e) in [(1, 0), (1, 2), (16, 2), (32, 1)] {
        let plan = PolynomialPlan::new(n, e).unwrap();
        assert_eq!(plan.input_length(), n);
        assert_eq!(plan.output_length(), n << e);
        assert_eq!(
            plan.plan_payload_bytes(),
            8 * (n - 1) + 8 * ((n << e) - 1) + 4 * n
        );
    }
}
