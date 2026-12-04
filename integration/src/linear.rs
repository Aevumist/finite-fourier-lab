//! Conventional, call-local linear kernels for the pinned BabyBear CPU HAL.
//!
//! These kernels preserve the upstream accumulation order and component layout.
//! They do not implement a finite-Fourier saving template or change the proof.

use rayon::prelude::*;
use risc0_zkp::{
    field::{
        baby_bear::{Elem as Fp, ExtElem as Fp4},
        Elem, ExtElem,
    },
    FRI_FOLD,
};

const MIX_TILE: usize = 1024;
const FRI_TILE: usize = 256;

pub(crate) fn mix_poly_coeffs(
    out: &mut [Fp4],
    mix_start: &Fp4,
    mix: &Fp4,
    input: &[Fp],
    combos: &[u32],
    input_size: usize,
    count: usize,
) {
    assert!(count > 0, "coefficient count must be positive");
    let combo_count = out.len() / count;
    // Upstream leaves incomplete output rows untouched. With no complete row,
    // it reads neither routing nor coefficient data, even for nonzero inputs.
    if combo_count == 0 || input_size == 0 {
        return;
    }
    assert!(combos.len() >= input_size, "missing polynomial routing");
    for (i, &combo) in combos[..input_size].iter().enumerate() {
        if (combo as usize) < combo_count {
            let end = (i + 1)
                .checked_mul(count)
                .expect("coefficient dimensions overflow");
            assert!(input.len() >= end, "missing referenced coefficients");
        }
    }

    let mut power = *mix_start;
    let powers: Vec<_> = (0..input_size)
        .map(|_| {
            let current = power;
            power *= *mix;
            current
        })
        .collect();

    out.par_chunks_exact_mut(count)
        .enumerate()
        .for_each(|(combo, row)| {
            row.par_chunks_mut(MIX_TILE)
                .enumerate()
                .for_each(|(tile_index, tile)| {
                    let offset = tile_index * MIX_TILE;
                    // Keep the input-polynomial accumulation order within each
                    // coefficient. A bounded output tile stays local across it.
                    for (i, &power) in powers.iter().enumerate() {
                        if combos[i] != combo as u32 {
                            continue;
                        }
                        let start = i * count + offset;
                        let end = start + tile.len();
                        for (value, &coefficient) in tile.iter_mut().zip(&input[start..end]) {
                            *value += power * coefficient;
                        }
                    }
                });
        });
}

pub(crate) fn fri_fold(output: &mut [Fp], input: &[Fp], mix: &Fp4) {
    const _: () = assert!(Fp4::EXT_SIZE == 4 && FRI_FOLD == 16);
    assert!(
        output.len().is_multiple_of(Fp4::EXT_SIZE),
        "incomplete extension output"
    );
    assert_eq!(
        Some(input.len()),
        output.len().checked_mul(FRI_FOLD),
        "incorrect fold input length"
    );
    let count = output.len() / Fp4::EXT_SIZE;
    if count == 0 {
        return;
    }

    let mut powers = [Fp4::ONE; FRI_FOLD];
    for i in 1..FRI_FOLD {
        powers[i] = powers[i - 1] * *mix;
    }
    let offsets: [usize; FRI_FOLD] = std::array::from_fn(|i| {
        (i.reverse_bits() >> (usize::BITS - FRI_FOLD.trailing_zeros())) * count
    });
    let plane_len = input.len() / Fp4::EXT_SIZE;
    let (in0, rest) = input.split_at(plane_len);
    let (in1, rest) = rest.split_at(plane_len);
    let (in2, in3) = rest.split_at(plane_len);
    let (out0, rest) = output.split_at_mut(count);
    let (out1, rest) = rest.split_at_mut(count);
    let (out2, out3) = rest.split_at_mut(count);

    out0.par_chunks_mut(FRI_TILE)
        .zip(out1.par_chunks_mut(FRI_TILE))
        .zip(out2.par_chunks_mut(FRI_TILE))
        .zip(out3.par_chunks_mut(FRI_TILE))
        .enumerate()
        .for_each(|(chunk_index, (((out0, out1), out2), out3))| {
            let start = chunk_index * FRI_TILE;
            for (local, (((out0, out1), out2), out3)) in
                out0.iter_mut().zip(out1).zip(out2).zip(out3).enumerate()
            {
                let index = start + local;
                let factor = |at| Fp4::from([in0[at], in1[at], in2[at], in3[at]]);
                // The first coefficient has unit weight and zero fold offset.
                let mut total = factor(index);
                for (&offset, &power) in offsets[1..].iter().zip(&powers[1..]) {
                    total += power * factor(offset + index);
                }
                let components = total.subelems();
                *out0 = components[0];
                *out1 = components[1];
                *out2 = components[2];
                *out3 = components[3];
            }
        });
}

#[cfg(test)]
mod tests {
    use super::*;
    use rayon::ThreadPoolBuilder;
    use risc0_zkp::{
        core::hash::sha::Sha256HashSuite,
        field::baby_bear::BabyBear,
        hal::{cpu::CpuHal, Hal},
    };
    use std::panic::{catch_unwind, AssertUnwindSafe};

    fn fixture(len: usize) -> Vec<Fp> {
        let mut state = 109u64;
        (0..len)
            .map(|_| {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                Fp::from_u64(state)
            })
            .collect()
    }

    fn extension_fixture(len: usize) -> Vec<Fp4> {
        fixture(4 * len)
            .as_chunks::<4>()
            .0
            .iter()
            .map(|row| Fp4::from(*row))
            .collect()
    }

    fn challenges() -> [Fp4; 4] {
        [Fp4::ZERO, Fp4::ONE, -Fp4::ONE, extension_fixture(1)[0]]
    }

    fn compare_mix(
        original: &[Fp4],
        input: &[Fp],
        routing: &[u32],
        input_size: usize,
        count: usize,
        mix: Fp4,
    ) {
        let baseline = CpuHal::new(Sha256HashSuite::<BabyBear>::new_suite());
        let coefficients = baseline.copy_from_elem("coefficients", input);
        let combos = baseline.copy_from_u32("combos", routing);
        let expected = baseline.copy_from_extelem("expected", original);
        let mut actual = original.to_vec();
        let mix_start = extension_fixture(2)[1];
        baseline.mix_poly_coeffs(
            &expected,
            &mix_start,
            &mix,
            &coefficients,
            &combos,
            input_size,
            count,
        );
        mix_poly_coeffs(
            &mut actual,
            &mix_start,
            &mix,
            input,
            routing,
            input_size,
            count,
        );
        assert_eq!(actual.as_slice(), &*expected.as_slice(), "count={count}");
        assert_eq!(&*coefficients.as_slice(), input);
        assert_eq!(&*combos.as_slice(), routing);
    }

    #[test]
    fn coefficient_tiles_match_upstream_with_dirty_output_and_routing() {
        for threads in [1, 4] {
            ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap()
                .install(|| {
                    for count in [1, 7, MIX_TILE - 1, MIX_TILE, MIX_TILE + 1, 2051] {
                        for combo_count in [1, 3] {
                            let original = extension_fixture(combo_count * count + count / 2);
                            let input = fixture(7 * count + 3);
                            let routing = [2, 0, 1, 2, u32::MAX, 0, 9, 0, 1];
                            for mix in challenges() {
                                compare_mix(&original, &input, &routing, 7, count, mix);
                            }
                        }
                    }
                });
        }
    }

    #[test]
    fn mixing_preserves_upstream_empty_and_ignored_tail_semantics() {
        let mix = challenges()[3];
        // Missing coefficient rows are valid when their routing is ignored.
        compare_mix(
            &extension_fixture(17),
            &fixture(14),
            &[0, 1, u32::MAX, 9, 0],
            4,
            7,
            mix,
        );
        // There is no complete output row, so upstream reads no input/routing.
        compare_mix(&extension_fixture(3), &[], &[], 8, 7, mix);
        compare_mix(&[], &[], &[], 8, 7, mix);
        compare_mix(&extension_fixture(17), &[], &[], 0, 7, mix);
        compare_mix(&extension_fixture(14), &[], &[9, 10], 2, 7, mix);
    }

    #[test]
    fn mixing_rejects_missing_referenced_data_before_mutation() {
        for (input_len, routing, input_size, count) in [
            (8, vec![0, 1], 2, 0),
            (8, vec![0], 2, 4),
            (7, vec![0, 1], 2, 4),
            (0, vec![], usize::MAX, 4),
        ] {
            let original = extension_fixture(8);
            let mut actual = original.clone();
            let input = fixture(input_len);
            assert!(catch_unwind(AssertUnwindSafe(|| {
                mix_poly_coeffs(
                    &mut actual,
                    &Fp4::ONE,
                    &challenges()[3],
                    &input,
                    &routing,
                    input_size,
                    count,
                );
            }))
            .is_err());
            assert_eq!(actual, original);
        }
    }

    #[test]
    fn fri_shared_powers_match_upstream_across_planes_and_chunks() {
        for threads in [1, 4] {
            ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap()
                .install(|| {
                    let baseline = CpuHal::new(Sha256HashSuite::<BabyBear>::new_suite());
                    for count in [0, 1, 3, FRI_TILE - 1, FRI_TILE, FRI_TILE + 1, 513, 1024] {
                        let input = fixture(4 * count * FRI_FOLD);
                        let input_buffer = baseline.copy_from_elem("input", &input);
                        for mix in challenges() {
                            let original = fixture(4 * count);
                            let expected = baseline.copy_from_elem("expected", &original);
                            baseline.fri_fold(&expected, &input_buffer, &mix);
                            let mut actual = original;
                            fri_fold(&mut actual, &input, &mix);
                            assert_eq!(actual.as_slice(), &*expected.as_slice(), "count={count}");
                            assert_eq!(&*input_buffer.as_slice(), input.as_slice());
                        }
                    }
                });
        }
    }

    #[test]
    fn fri_rejects_invalid_shapes_before_mutation() {
        for (output_len, input_len) in [(1, 16), (5, 80), (8, 127), (8, 129), (0, 1)] {
            let original = fixture(output_len);
            let mut actual = original.clone();
            let input = fixture(input_len);
            assert!(catch_unwind(AssertUnwindSafe(|| {
                fri_fold(&mut actual, &input, &challenges()[3]);
            }))
            .is_err());
            assert_eq!(actual, original);
        }
    }
}
