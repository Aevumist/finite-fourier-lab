// Draft for the pinned research HAL. Apply only in a disposable worktree.
// The standalone C experiment is validated; this Rust port is not yet compiled.
pub(crate) fn fri_fold_wide(output: &mut [Fp], input: &[Fp], mix: &Fp4) {
    const MOD: u64 = 2_013_265_921;
    const R2: u64 = 1_172_168_163; // 2^64 mod MOD
    const _: () = assert!(Fp4::EXT_SIZE == 4 && FRI_FOLD == 16);
    const _: () = assert!(4 * (MOD as u128 - 1) * (MOD as u128 - 1) + MOD as u128 - 1 <= u64::MAX as u128);
    const _: () = assert!((60 * (MOD as u128 - 1) * (MOD as u128 - 1) + MOD as u128 - 1) >> 64 == 13);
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
    // Raw Montgomery accumulation requires reduced input words. Keep the
    // existing implementation for any other representation, never normalize
    // invalid inputs into apparently valid field elements.
    if !input.par_iter().all(|x| x.is_reduced())
        || !mix.subelems().iter().all(|x| x.is_reduced())
    {
        fri_fold(output, input, mix);
        return;
    }

    let mut powers = [Fp4::ONE; FRI_FOLD];
    for i in 1..FRI_FOLD {
        powers[i] = powers[i - 1] * *mix;
    }
    let beta = Fp::from_u64(MOD - 11);
    // In this matrix canonical weights multiply Montgomery input words,
    // so reducing the accumulated integer gives a Montgomery output word.
    let weights: [[[u64; 4]; 4]; FRI_FOLD] = std::array::from_fn(|r| {
        let w = powers[r].subelems();
        let canonical: [u64; 4] = std::array::from_fn(|i| u64::from(w[i].as_u32()));
        let wrapped: [u64; 4] = std::array::from_fn(|i| {
            if i == 0 { 0 } else { u64::from((beta * w[i]).as_u32()) }
        });
        std::array::from_fn(|c| {
            std::array::from_fn(|d| {
                if c >= d { canonical[c - d] } else { wrapped[c + 4 - d] }
            })
        })
    });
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
                let words = |at: usize| {
                    [in0[at], in1[at], in2[at], in3[at]]
                        .map(|x| u64::from(x.as_u32_montgomery()))
                };
                let mut sum = words(index).map(u128::from);
                for (&offset, matrix) in offsets[1..].iter().zip(&weights[1..]) {
                    let [a, b, c, d] = words(offset + index);
                    for (acc, row) in sum.iter_mut().zip(matrix) {
                        *acc += u128::from(a * row[0] + b * row[1] + c * row[2] + d * row[3]);
                    }
                }
                let values = sum.map(|x| {
                    let high = (x >> 64) as u64;
                    debug_assert!(high <= 13);
                    let low = x as u64;
                    Fp::new_raw(((low % MOD + high * R2) % MOD) as u32)
                });
                *out0 = values[0];
                *out1 = values[1];
                *out2 = values[2];
                *out3 = values[3];
            }
        });
}
