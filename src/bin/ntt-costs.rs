//! Locate costs in the published plan and the pinned serial CPU polynomial path.
use finite_fourier_lab::{FieldElem, Fp, PlannedNtt};
use risc0_zkp::core::ntt::{bit_rev_32, bit_reverse, interpolate_ntt};
use serde_json::json;
use std::{hint::black_box, time::Instant};

fn measure(input: &[Fp], apply: impl Fn(&mut [Fp])) -> serde_json::Value {
    let mut work = input.to_vec();
    for _ in 0..2 {
        work.copy_from_slice(input);
        apply(&mut work);
    }
    let mut samples = Vec::new();
    for _ in 0..11 {
        work.copy_from_slice(input);
        let start = Instant::now();
        apply(black_box(&mut work));
        samples.push(start.elapsed().as_nanos() as u64);
        black_box(&work);
    }
    let mut sorted = samples.clone();
    sorted.sort_unstable();
    json!({"samples_ns": samples, "median_ns": sorted[5]})
}

fn main() {
    let mut cases = Vec::new();
    for log_n in [10, 16, 20] {
        let n = 1 << log_n;
        let batch = 4;
        let mut state = 20261203u64;
        let input: Vec<_> = (0..n * batch)
            .map(|_| {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                Fp::from_u64(state)
            })
            .collect();
        let plan = PlannedNtt::new(n).unwrap();
        let reorder = measure(&input, |x| {
            x.chunks_exact_mut(n).for_each(bit_reverse);
        });
        let forward = measure(&input, |x| {
            for row in x.chunks_exact_mut(n) {
                plan.forward(row).unwrap();
            }
        });
        let inverse = measure(&input, |x| {
            for row in x.chunks_exact_mut(n) {
                plan.inverse(row).unwrap();
            }
        });
        let native_inverse = measure(&input, |x| {
            x.chunks_exact_mut(n).for_each(interpolate_ntt::<Fp, Fp>);
        });
        // Mirrors the arithmetic of risc0-zkp 3.0.6 CpuHal::zk_shift,
        // serially, without the HAL's Rayon scheduling.
        let coset = measure(&input, |x| {
            for (index, value) in x.iter_mut().enumerate() {
                let pos = index & (n - 1);
                let rev = bit_rev_32(pos as u32) >> (32 - log_n);
                *value *= Fp::from_u64(3).pow(rev as usize);
            }
        });
        cases.push(json!({"n":n,"batch":batch,"bit_reverse":reorder,
            "planned_natural_forward":forward,"planned_natural_inverse":inverse,
            "upstream_native_inverse":native_inverse,"upstream_serial_zk_shift":coset}));
    }
    println!("{}", serde_json::to_string_pretty(&json!({
        "schema":"finite-fourier-lab/cost-location-v1",
        "scope":"separate serial operator diagnostics; not additive phase profiling or a full proof",
        "timing":"ns per complete batch; 2 warmups, 11 samples; reset excluded; plan setup excluded",
        "metadata":{"os":std::env::consts::OS,"architecture":std::env::consts::ARCH,
            "rustc":option_env!("FINITE_FOURIER_RUSTC_VERSION"),"debug_assertions":cfg!(debug_assertions)},
        "cases":cases
    })).unwrap());
}
