use finite_fourier_lab::{forward, inverse, FieldElem, Fp, NewtonToeplitzPlan, RootsOfUnity};

// Independent O(n²) polynomial evaluation, without using either transform.
fn dense_dft(input: &[Fp]) -> Vec<Fp> {
    let root = Fp::ROU_FWD[input.len().ilog2() as usize];
    (0..input.len())
        .map(|i| {
            let step = root.pow(i);
            let mut power = Fp::ONE;
            let mut sum = Fp::ZERO;
            for &value in input {
                sum += value * power;
                power *= step;
            }
            sum
        })
        .collect()
}

fn input(n: usize, seed: u64) -> Vec<Fp> {
    let mut state = seed;
    (0..n)
        .map(|_| {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            Fp::from_u64(state)
        })
        .collect()
}

#[test]
fn both_transforms_match_dense_oracle() {
    for log_n in 0..=6 {
        let n = 1 << log_n;
        let plan = NewtonToeplitzPlan::new(n).unwrap();
        let mut workspace = vec![Fp::ZERO; plan.workspace_len()];
        let mut cases = vec![vec![Fp::ZERO; n], vec![Fp::ONE; n]];
        cases.push(vec![Fp::new(risc0_core::field::baby_bear::P - 1); n]);
        for seed in [0, 1, 17, 20261203] {
            cases.push(input(n, seed));
        }
        for original in cases {
            let expected = dense_dft(&original);
            let mut baseline = original.clone();
            forward(&mut baseline).unwrap();
            assert_eq!(baseline, expected, "upstream n={n}");
            let mut candidate = original.clone();
            plan.apply(&mut candidate, &mut workspace).unwrap();
            assert_eq!(candidate, expected, "Newton n={n}");
            inverse(&mut baseline).unwrap();
            assert_eq!(baseline, original, "inverse n={n}");
        }
    }
}

#[test]
fn every_small_basis_vector_matches() {
    for log_n in 0..=5 {
        let n = 1 << log_n;
        let plan = NewtonToeplitzPlan::new(n).unwrap();
        let mut workspace = vec![Fp::ZERO; plan.workspace_len()];
        for index in 0..n {
            let mut x = vec![Fp::ZERO; n];
            x[index] = Fp::ONE;
            let expected = dense_dft(&x);
            plan.apply(&mut x, &mut workspace).unwrap();
            assert_eq!(x, expected, "basis {index}, n={n}");
        }
    }
}

#[test]
fn larger_differential_and_plan_reuse() {
    for log_n in [7, 9, 12] {
        let n = 1 << log_n;
        let plan = NewtonToeplitzPlan::new(n).unwrap();
        let mut workspace = vec![Fp::ONE; plan.workspace_len()];
        for seed in [123, 456, 789] {
            let mut expected = input(n, seed);
            let mut actual = expected.clone();
            forward(&mut expected).unwrap();
            plan.apply(&mut actual, &mut workspace).unwrap();
            assert_eq!(actual, expected, "seed={seed}, n={n}");
        }
    }
}

#[test]
fn invalid_inputs_are_rejected_before_mutation() {
    for n in [0, 3, 6] {
        assert!(forward(&mut vec![Fp::ONE; n]).is_err());
        assert!(inverse(&mut vec![Fp::ONE; n]).is_err());
        assert!(NewtonToeplitzPlan::new(n).is_err());
    }
    assert!(NewtonToeplitzPlan::new(1 << 27).is_err());
    let plan = NewtonToeplitzPlan::new(8).unwrap();
    let mut x = input(8, 5);
    let before = x.clone();
    assert!(plan.apply(&mut x, &mut [Fp::ZERO; 15]).is_err());
    assert_eq!(x, before);
    assert!(plan.apply(&mut x[..4], &mut [Fp::ZERO; 16]).is_err());
    assert_eq!(x, before);
}

#[test]
fn cyclic_convolution_matches_direct_sum() {
    let n = 32;
    let a = input(n, 1);
    let b = input(n, 2);
    let expected: Vec<Fp> = (0..n)
        .map(|k| (0..n).fold(Fp::ZERO, |s, i| s + a[i] * b[(k + n - i) % n]))
        .collect();
    let mut fa = a;
    let mut fb = b;
    forward(&mut fa).unwrap();
    forward(&mut fb).unwrap();
    for (a, b) in fa.iter_mut().zip(fb) {
        *a *= b;
    }
    inverse(&mut fa).unwrap();
    assert_eq!(fa, expected);
}
