//! Execute the bounded paper template, verify every output, and print exact costs.
use finite_fourier_lab::{paper::FiveQueryTemplate, FieldElem, Fp};
use risc0_core::field::baby_bear::P;
use serde_json::json;
use std::{error::Error, mem::size_of, process::ExitCode};

fn reference_walsh(values: &mut [Fp]) {
    let mut half = 1;
    while half < values.len() {
        for start in (0..values.len()).step_by(2 * half) {
            for offset in 0..half {
                let x = values[start + offset];
                let y = values[start + half + offset];
                values[start + offset] = x + y;
                values[start + half + offset] = x - y;
            }
        }
        half *= 2;
    }
}

fn run() -> Result<(), Box<dyn Error>> {
    let mut args = std::env::args().skip(1);
    let mut seed = 20261203u64;
    let mut seen_seed = false;
    while let Some(arg) = args.next() {
        match arg.as_str() {
            "--seed" if !seen_seed => {
                seed = args
                    .next()
                    .ok_or("--seed requires an unsigned integer")?
                    .parse()?;
                seen_seed = true;
            }
            _ => return Err("usage: paper-template [--seed UNSIGNED_INTEGER]".into()),
        }
    }

    let plan = FiveQueryTemplate::new(1)?;
    let independent_rows = plan.input_len() / plan.row_len();
    let mut state = seed;
    let input: Vec<Fp> = (0..plan.input_len())
        .map(|_| {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            Fp::from_u64(state)
        })
        .collect();
    let mut expected = input.clone();
    for row in expected.chunks_exact_mut(plan.row_len()) {
        reference_walsh(row);
    }
    // Every initial output is wrong. Workspace deliberately starts nonzero.
    let mut output: Vec<_> = expected.iter().map(|x| *x + Fp::ONE).collect();
    let mut workspace = vec![-Fp::ONE; plan.workspace_len()];
    let counts = plan.apply(&input, &mut output, &mut workspace)?;
    if output != expected {
        return Err("routed template differs from independent Walsh reference".into());
    }
    let axis_calls = counts.axis_calls_total();
    if counts.pencil_applications != 12 || axis_calls != 18_624 {
        return Err("observed axis-call budget differs from the independent finite count".into());
    }
    let field_operations = counts.field_operations_total();
    let strict_saving = counts.has_strict_call_saving();
    let result = json!({
        "schema":"finite-fourier-lab/routed-template-v1",
        "scope":{
            "operator":"64 independent unnormalized 4096-point Walsh transforms over BabyBear",
            "mechanism":"five-query cubic prediction, full Hermite repair, four charged rectangles and eight free rectangles with shared endpoints",
            "full_saving_recursion_executed":false,
            "cyclic_ntt_executed":false,
            "stark_proof_executed":false,
            "timing_measured":false
        },
        "source":{
            "repository":"https://github.com/openai/math",
            "revision":"3344da59991ed94f9ba711217b29c1d760badfa6",
            "manuscript":"The logarithmic exponent of finite Fourier transforms",
            "sections":["repair.tex: count predictor and full-rate Hermite repair","kernel.tex: shared rectangles and endpoint Fourier transforms"]
        },
        "parameters":{
            "modulus":P,"seed":seed,"m":5,"label_length":2,"label_alphabet":2,
            "gram_rank":2,"axes":12,"child_width":plan.child_width(),"labels":4,"repair_rows_per_label":16,
            "independent_rows":independent_rows,"entries_per_row":plan.row_len(),"total_input_entries":plan.input_len(),
            "predictor_degree":3,"exceptional_rows_per_label_per_frequency":1
        },
        "verification":{
            "reference":"independent conventional Walsh butterflies on each original input row",
            "exact_all_entries":true,"compared_entries":output.len(),
            "initial_output":"expected plus one at every entry",
            "initial_workspace":"minus one at every entry",
            "reference_work_excluded_from_counts":true
        },
        "budget":{
            "axis_calls":axis_calls,"independent_rows":independent_rows,
            "axis_calls_per_input":{"numerator":axis_calls,"denominator":independent_rows},
            "direct_axis_calls":counts.direct_axis_calls,
            "call_ratio_to_direct":{"numerator":axis_calls,"denominator":counts.direct_axis_calls},
            "strict_saving_before_padding":strict_saving,
            "recursion_gate":"rejected: sigma/W >= A, so sigma/W < A^theta fails for every theta<1",
            "literal_unmerged_axis_calls":21696,
            "cached_endpoint_axis_calls_saved":3072,
            "field_operations_total":field_operations,
            "convention":"axis calls/fibers are hierarchical; their arithmetic is already included, not added twice; arithmetic classes are not an equal-cost CPU model"
        },
        "storage":{
            "field_element_bytes":size_of::<Fp>(),
            "input_payload_bytes":plan.input_len()*size_of::<Fp>(),
            "output_payload_bytes":plan.input_len()*size_of::<Fp>(),
            "workspace_payload_bytes":plan.workspace_len()*size_of::<Fp>(),
            "plan_field_payload_bytes":plan.plan_payload_bytes(),
            "total_live_field_payload_bytes":counts.total_live_field_entries*size_of::<Fp>(),
            "convention":"logical field payload for one application; excludes independent verification arrays, integer metadata, stack scalars, allocator overhead and process RSS"
        },
        "setup":{
            "field_constant_preparation":plan.setup_counts(),
            "convention":"one-time arithmetic is separate; inversions are counted explicitly, not expanded into multiplication chains; vector initialization and integer control are not field operations"
        },
        "counts":counts
    });
    println!("{}", serde_json::to_string_pretty(&result)?);
    Ok(())
}

fn main() -> ExitCode {
    match run() {
        Ok(()) => ExitCode::SUCCESS,
        Err(error) => {
            eprintln!("{error}");
            ExitCode::FAILURE
        }
    }
}
