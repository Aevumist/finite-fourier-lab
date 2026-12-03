use finite_fourier_lab::{
    forward, inverse, FieldElem, Fp, PlannedNtt, RootsOfUnity, TransformError,
};

// An independent dense definition, including inverse roots and normalization.
fn dense(input: &[Fp], invert: bool) -> Vec<Fp> {
    let n = input.len();
    let log_n = n.ilog2() as usize;
    let root = if invert {
        Fp::ROU_REV[log_n]
    } else {
        Fp::ROU_FWD[log_n]
    };
    let normalization = if invert {
        Fp::from_u64(n as u64).inv()
    } else {
        Fp::ONE
    };
    (0..n)
        .map(|i| {
            input
                .iter()
                .enumerate()
                .fold(Fp::ZERO, |sum, (j, &value)| sum + value * root.pow(i * j))
                * normalization
        })
        .collect()
}

fn synthetic(n: usize, seed: u64) -> Vec<Fp> {
    let mut state = seed ^ 0x9e3779b97f4a7c15;
    (0..n)
        .map(|_| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            Fp::from_u64(state)
        })
        .collect()
}

#[test]
fn forward_and_inverse_match_independent_dense_definitions() {
    for log_n in 0..=6 {
        let n = 1 << log_n;
        let plan = PlannedNtt::new(n).unwrap();
        let minus_one = -Fp::ONE;
        let mut cases = vec![
            vec![Fp::ZERO; n],
            vec![Fp::ONE; n],
            vec![minus_one; n],
            (0..n)
                .map(|i| if i % 2 == 0 { Fp::ONE } else { minus_one })
                .collect(),
        ];
        for seed in [0, 1, 20261203] {
            cases.push(synthetic(n, seed));
        }
        for original in cases {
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
fn basis_vectors_fix_root_direction_and_natural_output_order() {
    for log_n in 0..=5 {
        let n = 1 << log_n;
        let plan = PlannedNtt::new(n).unwrap();
        let inverse_size = Fp::from_u64(n as u64).inv();
        for index in 0..n {
            let mut basis = vec![Fp::ZERO; n];
            basis[index] = Fp::ONE;
            let mut actual = basis.clone();
            plan.forward(&mut actual).unwrap();
            let expected: Vec<_> = (0..n).map(|i| Fp::ROU_FWD[log_n].pow(index * i)).collect();
            assert_eq!(actual, expected, "forward basis {index}, n={n}");
            plan.inverse(&mut basis).unwrap();
            let expected: Vec<_> = (0..n)
                .map(|i| Fp::ROU_REV[log_n].pow(index * i) * inverse_size)
                .collect();
            assert_eq!(basis, expected, "inverse basis {index}, n={n}");
        }
    }
}

#[test]
fn larger_differential_cases_reuse_both_plan_directions() {
    for log_n in [7, 10, 14] {
        let n = 1 << log_n;
        let plan = PlannedNtt::new(n).unwrap();
        for seed in [17, 123, 4567] {
            let original = synthetic(n, seed);
            let mut expected = original.clone();
            let mut actual = original.clone();
            forward(&mut expected).unwrap();
            plan.forward(&mut actual).unwrap();
            assert_eq!(actual, expected, "forward n={n}, seed={seed}");
            plan.inverse(&mut actual).unwrap();
            assert_eq!(actual, original, "roundtrip n={n}, seed={seed}");

            expected.copy_from_slice(&original);
            actual.copy_from_slice(&original);
            inverse(&mut expected).unwrap();
            plan.inverse(&mut actual).unwrap();
            assert_eq!(actual, expected, "inverse n={n}, seed={seed}");
        }
    }
}

#[test]
fn inverse_normalization_is_explicit() {
    for log_n in [0, 1, 4, 9] {
        let n = 1 << log_n;
        let plan = PlannedNtt::new(n).unwrap();
        let mut ones = vec![Fp::ONE; n];
        plan.inverse(&mut ones).unwrap();
        let mut delta = vec![Fp::ZERO; n];
        delta[0] = Fp::ONE;
        assert_eq!(ones, delta);
        plan.inverse(&mut delta).unwrap();
        assert_eq!(delta, vec![Fp::from_u64(n as u64).inv(); n]);
    }
}

#[test]
fn invalid_lengths_are_rejected_before_mutation() {
    for n in [0, 3, 6, 1 << 28] {
        assert!(matches!(
            PlannedNtt::new(n),
            Err(TransformError::UnsupportedLength(actual)) if actual == n
        ));
    }
    for n in [1, 8] {
        let plan = PlannedNtt::new(n).unwrap();
        for actual_len in [0, n - 1, n + 1, n * 2] {
            let mut values = synthetic(actual_len, 77);
            let original = values.clone();
            let error = TransformError::BufferLength {
                expected: n,
                actual: actual_len,
            };
            assert_eq!(plan.forward(&mut values), Err(error.clone()));
            assert_eq!(values, original);
            assert_eq!(plan.inverse(&mut values), Err(error));
            assert_eq!(values, original);
        }
    }
}

#[test]
fn retained_payload_includes_both_direction_tables() {
    for (n, bytes) in [(1, 0), (2, 8), (4, 24), (16, 120)] {
        let plan = PlannedNtt::new(n).unwrap();
        assert_eq!(plan.length(), n);
        assert_eq!(plan.plan_payload_bytes(), bytes);
    }
}
