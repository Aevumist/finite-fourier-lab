use finite_fourier_lab::{paper::FiveQueryTemplate, FieldElem, Fp};

fn fixture(n: usize, seed: u64) -> Vec<Fp> {
    let mut state = seed;
    (0..n)
        .map(|_| {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            Fp::from_u64(state)
        })
        .collect()
}

fn reference_walsh(values: &mut [Fp]) {
    let mut stride = 1;
    while stride < values.len() {
        for block in values.chunks_exact_mut(2 * stride) {
            let (left, right) = block.split_at_mut(stride);
            for (x, y) in left.iter_mut().zip(right) {
                let a = *x;
                let b = *y;
                *x = a + b;
                *y = a - b;
            }
        }
        stride *= 2;
    }
}

#[test]
fn complete_routed_repair_matches_walsh_on_independent_rows() {
    let plan = FiveQueryTemplate::new(1).unwrap();
    assert_eq!(plan.row_len(), 4096);
    assert_eq!(plan.input_len(), 64 * 4096);
    let input = fixture(plan.input_len(), 20261203);
    let original = input.clone();
    let mut expected = input.clone();
    for row in expected.chunks_exact_mut(plan.row_len()) {
        reference_walsh(row);
    }
    let mut output: Vec<_> = expected.iter().map(|x| *x + Fp::ONE).collect();
    let mut workspace = vec![-Fp::ONE; plan.workspace_len()];
    let report = plan.apply(&input, &mut output, &mut workspace).unwrap();
    assert_eq!(input, original);
    assert_eq!(output, expected);
    assert_eq!(report.pencil_applications, 12);
    assert_eq!(report.routing.axis_calls, 18_432);
    assert_eq!(report.spectral_conversions, 16);
    assert_eq!(report.spectral_axis_calls, 192);
    assert_eq!(report.spectral_axis_fibers, 393_216);
    assert_eq!(report.axis_calls_total(), 18_624);
    assert_eq!(report.direct_axis_calls, 768);
    assert_eq!(report.direct_field_additions, 3_145_728);
    assert!(!report.has_strict_call_saving());

    // Fixed m=5, f=1 counts for four predictors on 64 rows of 4096 entries.
    // Eight of the 16 spectral conversions each normalize 4096 entries.
    for (stage, actual, expected) in [
        (
            "predictor",
            &report.predictor_arithmetic,
            (1_048_576, 2_097_152, 0),
        ),
        (
            "repair",
            &report.repair_arithmetic,
            (1_294_336, 540_672, 16_128),
        ),
        (
            "spectral",
            &report.spectral_arithmetic,
            (786_432, 32_768, 0),
        ),
        (
            "monomial",
            &report.monomial_arithmetic,
            (0, 262_144, 129_024),
        ),
    ] {
        assert_eq!(
            (
                actual.additions_or_subtractions,
                actual.constant_multiplications,
                actual.negations,
            ),
            expected,
            "{stage} arithmetic"
        );
    }
    assert_eq!(report.field_operations_total(), 273_596_032);
    assert_eq!(report.ordinary_copied_elements, 690_176);
    assert_eq!(report.wrapper_index_permutations, 262_144);

    // Six batches, eight check rows, routing scratch, and 104 retained constants.
    assert_eq!(plan.workspace_len(), 1_933_472);
    assert_eq!(report.workspace_field_entries, 1_933_472);
    assert_eq!(report.total_live_field_entries, 2_457_864);
    assert_eq!(plan.plan_payload_bytes(), 416);
    let setup = plan.setup_counts();
    assert_eq!(setup.field_inversions, 4);
    assert_eq!(setup.field_multiplications, 2);
    assert_eq!(setup.field_negations, 42);
}

#[test]
fn invalid_template_inputs_are_rejected_before_mutation() {
    assert!(FiveQueryTemplate::new(0).is_err());
    assert!(FiveQueryTemplate::new(2).is_err());
    assert!(FiveQueryTemplate::new(usize::MAX).is_err());
    let plan = FiveQueryTemplate::new(1).unwrap();
    let input = fixture(plan.input_len(), 7);
    for (input_len, output_len, workspace_len) in [
        (input.len() - 1, input.len(), plan.workspace_len()),
        (input.len(), input.len() - 1, plan.workspace_len()),
        (input.len(), input.len(), plan.workspace_len() - 1),
    ] {
        let mut output = vec![Fp::ONE; output_len];
        let mut workspace = vec![-Fp::ONE; workspace_len];
        assert!(plan
            .apply(&input[..input_len], &mut output, &mut workspace)
            .is_err());
        assert!(output.iter().all(|x| *x == Fp::ONE));
        assert!(workspace.iter().all(|x| *x == -Fp::ONE));
    }
}
