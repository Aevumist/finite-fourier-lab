use finite_fourier_lab::{
    paper::{FiveQueryTemplate, PredictionStrategy, RoutingCounters},
    FieldElem, Fp,
};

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
fn one_check_repair_and_multilinear_predictor_hold_for_every_query_sign() {
    let inv_six = Fp::from_u64(6).inv();
    let inv_sixteen = Fp::from_u64(16).inv();
    for signs in 0u32..32 {
        let target = if signs.count_ones() % 2 == 0 {
            Fp::ONE
        } else {
            -Fp::ONE
        };
        let inputs = fixture(16, u64::from(signs) + 1);
        let mut predicted = [Fp::ZERO; 16];
        let mut exceptional = Vec::new();
        for beta in 0u32..16 {
            let signed_query: [Fp; 5] = std::array::from_fn(|j| {
                if (signs ^ beta) >> j & 1 == 0 {
                    Fp::ONE
                } else {
                    -Fp::ONE
                }
            });
            let s = signed_query.iter().copied().fold(Fp::ZERO, |a, b| a + b);
            let t = if beta.count_ones() % 2 == 0 {
                Fp::ONE
            } else {
                -Fp::ONE
            };
            let p = t * (Fp::from_u64(7) * s - s * s * s) * inv_six;
            let mut multilinear = s;
            for i in 0..5 {
                for j in i + 1..5 {
                    for k in j + 1..5 {
                        multilinear += signed_query[i] * signed_query[j] * signed_query[k];
                    }
                }
            }
            assert_eq!(p, -t * multilinear);
            if p != target {
                assert_eq!(p, -Fp::from_u64(15) * target);
                exceptional.push(beta as usize);
            }
            predicted[beta as usize] = p;
        }
        assert_eq!(exceptional.len(), 1);
        let hx = inputs.iter().copied().fold(Fp::ZERO, |a, b| a + b);
        let hp = inputs
            .iter()
            .zip(predicted)
            .fold(Fp::ZERO, |a, (&x, p)| a + p * x);
        let a = (hx - target * hp) * inv_sixteen;
        let fa = (target * hx - hp) * inv_sixteen;
        assert_eq!(a, inputs[exceptional[0]]);
        assert_eq!(fa, target * a);
        for (&x, p) in inputs.iter().zip(predicted) {
            assert_eq!(p * x - p * a + fa, target * x);
            let correction = (Fp::ONE - target * p) * fa;
            assert_eq!(correction, fa - p * a);
            assert_eq!(p * x + correction, target * x);
        }
    }
}

#[test]
fn complete_predictors_match_walsh_on_independent_rows() {
    let input = fixture(64 * 4096, 20261203);
    let original = input.clone();
    let mut expected = input.clone();
    for row in expected.as_chunks_mut::<4096>().0 {
        reference_walsh(row);
    }
    assert_eq!(
        FiveQueryTemplate::new(1).unwrap().predictor_strategy(),
        PredictionStrategy::Partial
    );
    for strategy in [
        PredictionStrategy::Routed,
        PredictionStrategy::Symmetric,
        PredictionStrategy::Partial,
    ] {
        let routed = strategy == PredictionStrategy::Routed;
        let partial = strategy == PredictionStrategy::Partial;
        let plan = FiveQueryTemplate::with_predictor(1, strategy).unwrap();
        assert_eq!(plan.row_len(), 4096);
        assert_eq!(plan.input_len(), 64 * 4096);
        let mut output: Vec<_> = expected.iter().map(|x| *x + Fp::ONE).collect();
        let mut workspace = vec![-Fp::ONE; plan.workspace_len()];
        let report = plan.apply(&input, &mut output, &mut workspace).unwrap();
        assert_eq!(input, original);
        assert_eq!(output, expected, "strategy={strategy:?}");
        assert_eq!(report.predictor_strategy, strategy);
        assert_eq!(report.pencil_applications, if routed { 3 } else { 0 });
        assert_eq!(report.routing.axis_calls, if routed { 2_688 } else { 0 });
        assert_eq!(
            report.symmetric_predictor.axis_calls,
            if routed {
                0
            } else if partial {
                256
            } else {
                1_280
            }
        );
        assert_eq!(
            report.routing.charged_axis_calls,
            if routed { 1_920 } else { 0 }
        );
        assert_eq!(report.routing.derived_axis_calls, 0);
        assert_eq!(
            report.check_kernels.axis_calls,
            if partial { 16 } else { 48 }
        );
        assert_eq!(
            report.check_kernels.derived_axis_calls,
            report.check_kernels.axis_calls
        );
        assert_eq!(report.correction.axis_calls, if partial { 24 } else { 160 });
        assert_eq!(
            report.correction.derived_axis_calls,
            report.correction.axis_calls
        );
        assert_eq!(
            report.basis_changes,
            if partial {
                RoutingCounters {
                    derived_axis_calls: 512,
                    axis_calls: 512,
                    axis_fibers: 1_048_576,
                    axis_field_additions: 2_097_152,
                    ..RoutingCounters::default()
                }
            } else {
                RoutingCounters::default()
            }
        );
        assert_eq!(
            report.axis_calls_total(),
            match strategy {
                PredictionStrategy::Routed => 2_896,
                PredictionStrategy::Symmetric => 1_488,
                PredictionStrategy::Partial => 808,
            }
        );
        assert_eq!(report.direct_axis_calls, 768);
        assert_eq!(report.direct_field_additions, 3_145_728);
        assert!(!report.has_strict_call_saving());

        // Fixed m=5, f=1 arithmetic outside separately counted kernel/basis
        // stages: checks, one final correction addition, and Walsh wrapper.
        for (stage, actual, expected) in [
            (
                "predictor",
                &report.predictor_arithmetic,
                if routed {
                    (262_144, 524_288, 0)
                } else {
                    (0, 0, 0)
                },
            ),
            ("repair", &report.repair_arithmetic, (770_048, 16_384, 0)),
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
                    actual.negations
                ),
                expected,
                "{stage} arithmetic"
            );
        }
        assert_eq!(
            report.routing.field_operations(),
            if routed { 36_372_720 } else { 0 }
        );
        assert_eq!(
            report.symmetric_predictor.field_operations(),
            if routed {
                0
            } else if partial {
                4_456_448
            } else {
                11_272_192
            }
        );
        assert_eq!(
            report.check_kernels.field_operations(),
            if partial { 106_496 } else { 319_488 }
        );
        assert_eq!(
            report.correction.field_operations(),
            if partial { 1_208_320 } else { 2_113_536 }
        );
        assert_eq!(
            report.field_operations_total(),
            match strategy {
                PredictionStrategy::Routed => 40_769_776,
                PredictionStrategy::Symmetric => 14_882_816,
                PredictionStrategy::Partial => 9_046_016,
            }
        );
        assert_eq!(report.ordinary_copied_elements, 428_032);
        assert_eq!(report.wrapper_index_permutations, 262_144);
        if partial {
            let stages = [
                report.routing,
                report.symmetric_predictor,
                report.check_kernels,
                report.correction,
                report.basis_changes,
            ];
            assert_eq!(
                report.ordinary_copied_elements
                    + stages.iter().map(|s| s.copied_elements).sum::<u64>(),
                3_942_400
            );
            assert_eq!(
                report.wrapper_index_permutations
                    + stages.iter().map(|s| s.index_permutations).sum::<u64>(),
                3_260_416
            );
        }

        // Three predictor scratch rows dominate the two correction rows.
        assert_eq!(
            plan.workspace_len(),
            if routed { 1_130_576 } else { 290_816 }
        );
        assert_eq!(report.workspace_field_entries, plan.workspace_len());
        assert_eq!(
            report.total_live_field_entries,
            if routed { 1_654_965 } else { 815_109 }
        );
        assert_eq!(plan.plan_payload_bytes(), if routed { 404 } else { 20 });
        let setup = plan.setup_counts();
        assert_eq!(setup.field_inversions, if routed { 3 } else { 2 });
        assert_eq!(setup.field_multiplications, 1);
        assert_eq!(setup.field_negations, if routed { 42 } else { 2 });
    }
}

#[test]
fn invalid_template_inputs_are_rejected_before_mutation() {
    assert!(FiveQueryTemplate::new(0).is_err());
    assert!(FiveQueryTemplate::new(2).is_err());
    assert!(FiveQueryTemplate::new(usize::MAX).is_err());
    for strategy in [
        PredictionStrategy::Routed,
        PredictionStrategy::Symmetric,
        PredictionStrategy::Partial,
    ] {
        let plan = FiveQueryTemplate::with_predictor(1, strategy).unwrap();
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
}
