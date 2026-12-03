use finite_fourier_lab::{
    forward, inverse, FieldElem, Fp, NativeNtt, RootsOfUnity, TransformError,
};
use risc0_zkp::core::ntt::{bit_reverse, evaluate_ntt, interpolate_ntt};

fn fixture(n: usize, seed: u64) -> Vec<Fp> {
    let mut state = seed;
    (0..n)
        .map(|_| {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            Fp::from_u64(state)
        })
        .collect()
}

fn dense(input: &[Fp], invert: bool) -> Vec<Fp> {
    let n = input.len();
    let log_n = n.ilog2() as usize;
    let root = if invert {
        Fp::ROU_REV[log_n]
    } else {
        Fp::ROU_FWD[log_n]
    };
    let scale = if invert {
        Fp::from_u64(n as u64).inv()
    } else {
        Fp::ONE
    };
    (0..n)
        .map(|i| {
            input
                .iter()
                .enumerate()
                .fold(Fp::ZERO, |sum, (j, &x)| sum + x * root.pow(i * j))
                * scale
        })
        .collect()
}

fn reverse_if_nontrivial(values: &mut [Fp]) {
    if values.len() > 1 {
        bit_reverse(values);
    }
}

#[test]
fn natural_transforms_match_dense_definitions() {
    for log_n in 0..=6 {
        let n = 1 << log_n;
        let plan = NativeNtt::new(n).unwrap();
        for original in [
            vec![Fp::ZERO; n],
            vec![Fp::ONE; n],
            vec![-Fp::ONE; n],
            fixture(n, 11),
            fixture(n, 73),
        ] {
            let mut actual = original.clone();
            plan.forward(&mut actual).unwrap();
            assert_eq!(actual, dense(&original, false), "forward n={n}");
            actual.copy_from_slice(&original);
            plan.inverse(&mut actual).unwrap();
            assert_eq!(actual, dense(&original, true), "inverse n={n}");
        }
    }
}

#[test]
fn every_small_basis_vector_matches_native_transform_definitions() {
    for log_n in 0..=5 {
        let n = 1 << log_n;
        let plan = NativeNtt::new(n).unwrap();
        let scale = Fp::from_u64(n as u64).inv();
        for index in 0..n {
            let mut basis = vec![Fp::ZERO; n];
            basis[index] = Fp::ONE;
            let mut actual = basis.clone();
            reverse_if_nontrivial(&mut actual);
            plan.forward_from_bit_reversed(&mut actual, 0).unwrap();
            let expected: Vec<_> = (0..n).map(|i| Fp::ROU_FWD[log_n].pow(index * i)).collect();
            assert_eq!(actual, expected, "forward basis {index}, n={n}");
            plan.inverse_to_bit_reversed(&mut basis).unwrap();
            let mut expected: Vec<_> = (0..n)
                .map(|i| Fp::ROU_REV[log_n].pow(index * i) * scale)
                .collect();
            reverse_if_nontrivial(&mut expected);
            assert_eq!(basis, expected, "inverse basis {index}, n={n}");
        }
    }
}

#[test]
fn native_expansion_matches_upstream_and_zero_padded_evaluation() {
    for log_n in 0..=8 {
        let n = 1 << log_n;
        let plan = NativeNtt::new(n).unwrap();
        for expand_bits in 0..=log_n {
            let coefficients = fixture(n >> expand_bits, 19);
            let mut reversed = coefficients.clone();
            reverse_if_nontrivial(&mut reversed);
            let mut actual: Vec<_> = reversed
                .iter()
                .flat_map(|&x| std::iter::repeat_n(x, 1 << expand_bits))
                .collect();
            let mut expected = actual.clone();
            plan.forward_from_bit_reversed(&mut actual, expand_bits)
                .unwrap();
            evaluate_ntt::<Fp, Fp>(&mut expected, expand_bits);
            assert_eq!(actual, expected, "upstream n={n}, e={expand_bits}");
            if log_n <= 6 {
                let mut padded = vec![Fp::ZERO; n];
                padded[..coefficients.len()].copy_from_slice(&coefficients);
                assert_eq!(
                    actual,
                    dense(&padded, false),
                    "dense n={n}, e={expand_bits}"
                );
            }
        }
    }
}

#[test]
fn reusable_large_plans_preserve_both_orders_and_inverse_normalization() {
    for log_n in [7, 10, 14] {
        let n = 1 << log_n;
        let plan = NativeNtt::new(n).unwrap();
        for seed in [11, 73] {
            let original = fixture(n, seed);
            let mut actual = original.clone();
            let mut expected = original.clone();
            plan.forward(&mut actual).unwrap();
            forward(&mut expected).unwrap();
            assert_eq!(actual, expected);
            plan.inverse(&mut actual).unwrap();
            assert_eq!(actual, original);

            actual.copy_from_slice(&original);
            expected.copy_from_slice(&original);
            plan.inverse(&mut actual).unwrap();
            inverse(&mut expected).unwrap();
            assert_eq!(actual, expected);

            actual.copy_from_slice(&original);
            expected.copy_from_slice(&original);
            plan.inverse_to_bit_reversed(&mut actual).unwrap();
            interpolate_ntt::<Fp, Fp>(&mut expected);
            assert_eq!(actual, expected);
            plan.forward_from_bit_reversed(&mut actual, 0).unwrap();
            assert_eq!(actual, original);
        }
        let mut ones = vec![Fp::ONE; n];
        plan.inverse_to_bit_reversed(&mut ones).unwrap();
        let mut delta = vec![Fp::ZERO; n];
        delta[0] = Fp::ONE;
        assert_eq!(ones, delta);
        plan.inverse_to_bit_reversed(&mut delta).unwrap();
        assert_eq!(delta, vec![Fp::from_u64(n as u64).inv(); n]);
    }
}

#[test]
fn invalid_inputs_leave_all_buffers_unchanged() {
    for n in [0, 3, 6, 1 << 28] {
        assert!(matches!(
            NativeNtt::new(n),
            Err(TransformError::UnsupportedLength(actual)) if actual == n
        ));
    }
    for n in [1usize, 8, 16] {
        let plan = NativeNtt::new(n).unwrap();
        for actual_len in [0, n - 1, n + 1, n * 2] {
            let mut values = fixture(actual_len, 41);
            let original = values.clone();
            let error = TransformError::BufferLength {
                expected: n,
                actual: actual_len,
            };
            assert_eq!(plan.forward(&mut values), Err(error.clone()));
            assert_eq!(values, original);
            assert_eq!(plan.inverse(&mut values), Err(error.clone()));
            assert_eq!(values, original);
            assert_eq!(
                plan.forward_from_bit_reversed(&mut values, 0),
                Err(error.clone())
            );
            assert_eq!(values, original);
            assert_eq!(plan.inverse_to_bit_reversed(&mut values), Err(error));
            assert_eq!(values, original);
        }
        let mut values = fixture(n, 41);
        let original = values.clone();
        for expand_bits in [n.ilog2() as usize + 1, usize::MAX] {
            assert_eq!(
                plan.forward_from_bit_reversed(&mut values, expand_bits),
                Err(TransformError::UnsupportedExpansion {
                    log_n: n.ilog2() as usize,
                    expand_bits
                })
            );
            assert_eq!(values, original);
        }
    }
}

#[test]
fn retained_tables_match_the_existing_plan_payload() {
    for n in [1, 2, 4, 8, 16, 1024] {
        let plan = NativeNtt::new(n).unwrap();
        assert_eq!(plan.length(), n);
        assert_eq!(plan.plan_payload_bytes(), 8 * (n - 1));
    }
}
