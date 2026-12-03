//! A public multiplication trace proved by the real RISC Zero STARK core.
//!
//! This is a synthetic circuit, not a zkVM guest or a claim about zero-knowledge
//! masking. The verifier binds the operand columns to an independently computed
//! code root, and checks that every product column agrees with those operands.
use rayon::prelude::*;
use risc0_zkp::{
    adapter::{
        CircuitCoreDef, CircuitInfo, MixState, PolyExt, PolyExtStep, PolyExtStepDef, ProtocolInfo,
        TapsProvider, PROOF_SYSTEM_INFO,
    },
    core::{digest::Digest, hash::HashSuite},
    field::{
        baby_bear::{BabyBear, Elem as Fp, ExtElem as Fp4},
        Elem, ExtElem, RootsOfUnity,
    },
    hal::{cpu::CpuHal, AccumPreflight, Buffer, CircuitHal, Hal},
    prove::{poly_group::PolyGroup, Prover},
    taps::{TapData, TapSet},
    verify::{verify, VerificationError},
};

// Each register has one current-cycle tap and shares the same denominator.
static TAPS: TapSet<'static> = TapSet {
    taps: &[
        TapData {
            offset: 0,
            back: 0,
            group: 0,
            combo: 0,
            skip: 1,
        },
        TapData {
            offset: 0,
            back: 0,
            group: 1,
            combo: 0,
            skip: 1,
        },
        TapData {
            offset: 1,
            back: 0,
            group: 1,
            combo: 0,
            skip: 1,
        },
        TapData {
            offset: 0,
            back: 0,
            group: 2,
            combo: 0,
            skip: 1,
        },
    ],
    combo_taps: &[0],
    combo_begin: &[0, 1],
    group_begin: &[0, 1, 3, 4],
    combos_count: 1,
    reg_count: 4,
    tot_combo_backs: 1,
    group_names: &["accum", "code", "data"],
};

static VALIDITY: PolyExtStepDef = PolyExtStepDef {
    block: &[
        PolyExtStep::Get(0),
        PolyExtStep::Get(1),
        PolyExtStep::Get(2),
        PolyExtStep::Mul(1, 2),
        PolyExtStep::Get(3),
        PolyExtStep::Sub(3, 4),
        PolyExtStep::True,
        PolyExtStep::AndEqz(0, 0),
        PolyExtStep::AndEqz(1, 5),
    ],
    ret: 2,
};

pub struct MultiplicationCircuit;

impl CircuitInfo for MultiplicationCircuit {
    const CIRCUIT_INFO: ProtocolInfo = ProtocolInfo(*b"FFL_MUL_STARK_V1");
    const OUTPUT_SIZE: usize = 0;
    const MIX_SIZE: usize = 0;
}

impl TapsProvider for MultiplicationCircuit {
    fn get_taps(&self) -> &'static TapSet<'static> {
        &TAPS
    }
}

impl PolyExt<BabyBear> for MultiplicationCircuit {
    fn poly_ext(&self, mix: &Fp4, u: &[Fp4], args: &[&[Fp]]) -> MixState<Fp4> {
        VALIDITY.step::<BabyBear>(mix, u, args)
    }
}

impl CircuitCoreDef<BabyBear> for MultiplicationCircuit {}

impl<H> CircuitHal<H> for MultiplicationCircuit
where
    H: Hal<Field = BabyBear, Elem = Fp, ExtElem = Fp4>,
{
    fn accumulate(
        &self,
        _preflight: &AccumPreflight,
        _ctrl: &H::Buffer<Fp>,
        _io: &H::Buffer<Fp>,
        _data: &H::Buffer<Fp>,
        _mix: &H::Buffer<Fp>,
        accum: &H::Buffer<Fp>,
        _steps: usize,
    ) {
        accum.view_mut(|values| values.fill(Fp::ZERO));
    }

    fn eval_check(
        &self,
        check: &H::Buffer<Fp>,
        groups: &[&H::Buffer<Fp>],
        _globals: &[&H::Buffer<Fp>],
        mix: Fp4,
        po2: usize,
        steps: usize,
    ) {
        assert_eq!(steps, 1 << po2);
        let domain = 4 * steps;
        assert_eq!(groups.len(), 3);
        assert_eq!(groups[0].size(), domain);
        assert_eq!(groups[1].size(), 2 * domain);
        assert_eq!(groups[2].size(), domain);
        assert_eq!(check.size(), 4 * domain);
        // The shifted trace is f(3*x). At domain point w^i the vanishing
        // polynomial is (3*w^i)^steps - 1 and has only four possible values.
        let shift = Fp::from_u64(3).pow(steps);
        let fourth_root = Fp::ROU_FWD[2];
        let denominators: [Fp; 4] = std::array::from_fn(|i| {
            let value = shift * fourth_root.pow(i) - Fp::ONE;
            assert_ne!(value, Fp::ZERO);
            value.inv()
        });
        groups[0].view(|accum| {
            groups[1].view(|code| {
                groups[2].view(|data| {
                    check.view_mut(|out| {
                        let (c0, rest) = out.split_at_mut(domain);
                        let (c1, rest) = rest.split_at_mut(domain);
                        let (c2, c3) = rest.split_at_mut(domain);
                        c0.par_iter_mut()
                            .zip(c1)
                            .zip(c2)
                            .zip(c3)
                            .enumerate()
                            .for_each(|(i, (((c0, c1), c2), c3))| {
                                let difference = code[i] * code[domain + i] - data[i];
                                let value =
                                    (Fp4::from(accum[i]) + mix * difference) * denominators[i % 4];
                                let components = value.subelems();
                                *c0 = components[0];
                                *c1 = components[1];
                                *c2 = components[2];
                                *c3 = components[3];
                            });
                    });
                })
            })
        });
    }
}

pub struct Witness {
    pub log_n: usize,
    pub operands: Vec<Fp>,
    pub products: Vec<Fp>,
}

impl Witness {
    pub fn new(log_n: usize, seed: u64) -> Self {
        let n = 1 << log_n;
        let mut state = seed;
        let operands: Vec<_> = (0..2 * n)
            .map(|_| {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                Fp::from_u64(state)
            })
            .collect();
        let products = (0..n).map(|i| operands[i] * operands[n + i]).collect();
        Self {
            log_n,
            operands,
            products,
        }
    }
}

/// Compute the verifier's expected operand commitment from public inputs using
/// the unmodified upstream CPU HAL, never from the candidate proof.
pub fn expected_code_root(suite: &HashSuite<BabyBear>, witness: &Witness) -> Digest {
    let hal = CpuHal::new(suite.clone());
    let coeffs = hal.copy_from_elem("public_operands", &witness.operands);
    hal.batch_interpolate_ntt(&coeffs, 2);
    hal.zk_shift(&coeffs, 2);
    let group = PolyGroup::new(&hal, coeffs, 2, 1 << witness.log_n, "public_operands");
    *group.merkle.root()
}

/// Generate the complete STARK seal. Fixture generation and verification are
/// separate; buffer allocation/copy, commitments, checks, FRI and seal writes
/// are all performed here.
pub fn prove<H>(hal: &H, witness: &Witness) -> Vec<u32>
where
    H: Hal<Field = BabyBear, Elem = Fp, ExtElem = Fp4>,
{
    let n = 1 << witness.log_n;
    assert_eq!(witness.operands.len(), 2 * n);
    assert_eq!(witness.products.len(), n);
    let code = hal.copy_from_elem("operands", &witness.operands);
    let data = hal.copy_from_elem("products", &witness.products);
    let accum = hal.alloc_elem_init("accum", n, Fp::ZERO);
    let mut prover = Prover::new(hal, &TAPS);
    prover.set_po2(witness.log_n);
    let suite = hal.get_hash_suite();
    prover
        .iop()
        .commit(&suite.hashfn.hash_elem_slice(&PROOF_SYSTEM_INFO.encode()));
    prover.iop().commit(
        &suite
            .hashfn
            .hash_elem_slice(&MultiplicationCircuit::CIRCUIT_INFO.encode()),
    );
    // The upstream seal encodes po2 as a raw field word, not a canonical integer.
    let po2_word = [Fp::new_raw(witness.log_n as u32)];
    prover.iop().write_field_elem_slice(&po2_word);
    prover
        .iop()
        .commit(&suite.hashfn.hash_elem_slice(&po2_word));
    prover.commit_group(1, &code);
    prover.commit_group(2, &data);
    // MIX_SIZE=0: this circuit has no permutation accumulator challenges.
    prover.commit_group(0, &accum);
    prover.finalize(&[], &MultiplicationCircuit)
}

pub fn verify_seal(
    suite: &HashSuite<BabyBear>,
    seal: &[u32],
    log_n: usize,
    code_root: &Digest,
) -> Result<(), VerificationError> {
    verify(
        &MultiplicationCircuit,
        suite,
        seal,
        |actual_log, actual_root| {
            if actual_log as usize != log_n || actual_root != code_root {
                return Err(VerificationError::InvalidProof);
            }
            Ok(())
        },
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::hal::{CandidateSchedule, PlannedCpuHal};
    use risc0_zkp::core::hash::sha::Sha256HashSuite;

    const SCHEDULES: [CandidateSchedule; 4] = [
        CandidateSchedule::Native,
        CandidateSchedule::Fused,
        CandidateSchedule::CosetOnly,
        CandidateSchedule::SharedPowers,
    ];

    #[test]
    fn complete_stark_verifies_and_hal_seals_match() {
        let suite = Sha256HashSuite::new_suite();
        let witness = Witness::new(10, 20261203);
        let expected = expected_code_root(&suite, &witness);
        let baseline = prove(&CpuHal::new(suite.clone()), &witness);
        verify_seal(&suite, &baseline, 10, &expected).unwrap();
        let other = Witness::new(10, 20261204);
        let wrong_root = expected_code_root(&suite, &other);
        for schedule in SCHEDULES {
            let hal = PlannedCpuHal::new(suite.clone(), schedule);
            let candidate = prove(&hal, &witness);
            verify_seal(&suite, &candidate, 10, &expected).unwrap();
            assert_eq!(baseline, candidate, "schedule: {schedule:?}");
            assert!(verify_seal(&suite, &candidate, 11, &expected).is_err());
            assert!(verify_seal(&suite, &candidate, 10, &wrong_root).is_err());
            let mut corrupt = candidate;
            let last = corrupt.len() - 1;
            corrupt[last] ^= 1;
            assert!(verify_seal(&suite, &corrupt, 10, &expected).is_err());
            // The ablation must retain only the n powers used by zk_shift,
            // with no hidden NTT-plan allocation.
            if schedule == CandidateSchedule::CosetOnly {
                assert_eq!(hal.cache_payload_bytes(), (1 << witness.log_n) * 4);
            }
        }
    }

    #[test]
    fn invalid_product_is_rejected() {
        let suite = Sha256HashSuite::new_suite();
        let mut witness = Witness::new(10, 77);
        let expected = expected_code_root(&suite, &witness);
        witness.products[19] += Fp::ONE;
        let seal = prove(&CpuHal::new(suite.clone()), &witness);
        assert!(verify_seal(&suite, &seal, 10, &expected).is_err());
        for schedule in SCHEDULES {
            let candidate = prove(&PlannedCpuHal::new(suite.clone(), schedule), &witness);
            assert_eq!(seal, candidate, "invalid witness, schedule: {schedule:?}");
            assert!(verify_seal(&suite, &candidate, 10, &expected).is_err());
        }
    }
}
