//! Regression tests: the decider must reject a false evaluation claim hidden by scaling an EqTree.
//!
//! The node checks in `EqTree::difference` (left - t*(1-x_i), right - t*x_i) are homogeneous, so a
//! tree whose nodes are all multiplied by r has zero error everywhere and leaves r * eq(y, .).
//! Unless the root is pinned to 1, a prover can claim z_fake = r * p(x, y) for any r: it commits to
//! the scaled tree in T (check (ii) of the decider then passes) and e'' = r * p(x, y) - z_fake = 0.
//!
//! These tests fail on the code without the root - 1 error term and pass with it.

use ark_ec::pairing::Pairing;
use ark_ec::{CurveGroup, VariableBaseMSM};
use ark_ff::{Field, Zero};
use ark_std::UniformRand;
use rand::thread_rng;

use crate::constant_for_curves::{ScalarField, E};
use crate::kzh::kzh2::{KZH2, KZH2SRS};
use crate::kzh::KZH;
use crate::kzh_fold::kzh2_fold::{Acc2Instance, Acc2SRS, Acc2Witness, Accumulator2};
use crate::math::Math;
use crate::polynomial::multilinear_poly::multilinear_poly::MultilinearPolynomial;
use crate::transcript::transcript::Transcript;

type F = ScalarField;
type G1 = <E as Pairing>::G1;

struct Setup {
    srs: Acc2SRS<E>,
    /// instance claiming z_fake for an honest commitment
    instance: Acc2Instance<E>,
    /// honest opening witness (honest EqTrees)
    witness: Acc2Witness<E>,
    z_true: F,
    z_fake: F,
}

fn setup() -> Setup {
    let (degree_x, degree_y) = (8usize, 8usize);
    let rng = &mut thread_rng();
    let srs_pcs: KZH2SRS<E> = KZH2::setup((degree_x * degree_y).log_2(), rng);
    let srs = Accumulator2::setup(srs_pcs, rng);

    let poly: MultilinearPolynomial<F> =
        MultilinearPolynomial::rand(degree_x.log_2() + degree_y.log_2(), rng);
    let x: Vec<F> = (0..degree_x.log_2()).map(|_| F::rand(rng)).collect();
    let y: Vec<F> = (0..degree_y.log_2()).map(|_| F::rand(rng)).collect();
    let input: Vec<F> = x.iter().chain(y.iter()).cloned().collect();

    let z_true = poly.evaluate(&input);
    assert!(!z_true.is_zero(), "z_true == 0 (negligible probability): rerun");
    let z_fake = z_true + F::ONE;

    let (com, aux) = KZH2::commit(&srs.pc_srs, &poly, rng);
    let open = KZH2::open(&srs.pc_srs, input.as_slice(), &com, &aux, &poly, rng);
    KZH2::verify(&srs.pc_srs, &input, &z_true, &com, &open);

    let instance = Accumulator2::proof_to_accumulator_instance(&srs, &com.C, &x, &y, &z_fake);
    let witness = Accumulator2::proof_to_accumulator_witness(&srs, open, &x, &y);
    Setup { srs, instance, witness, z_true, z_fake }
}

/// Fresh accumulator for the false claim z_fake: tree_y scaled by r = z_fake / z_true,
/// T recomputed as the commitment to the scaled trees, E = 0.
fn scaled_tree_accumulator(s: &Setup) -> Accumulator2<E> {
    let r = s.z_fake * s.z_true.inverse().unwrap();
    let mut witness = s.witness.clone();
    for node in witness.tree_y.nodes.iter_mut() {
        *node *= r;
    }
    let mut instance = s.instance.clone();
    let mut t = G1::zero();
    t += G1::msm_unchecked(s.srs.k_x.as_slice(), witness.tree_x.nodes.as_slice());
    t += G1::msm_unchecked(s.srs.k_y.as_slice(), witness.tree_y.nodes.as_slice());
    instance.T = t.into_affine();
    Accumulator2::new(&instance, &witness)
}

#[test]
fn false_claim_with_honest_trees_is_rejected() {
    let s = setup();
    assert_ne!(s.z_fake, s.z_true);
    let acc = Accumulator2::new(&s.instance, &s.witness);
    assert!(!Accumulator2::decide(&s.srs, &acc));
}

#[test]
fn false_claim_with_scaled_eq_tree_is_rejected() {
    let s = setup();
    assert_ne!(s.z_fake, s.z_true);
    let acc = scaled_tree_accumulator(&s);
    assert!(
        !Accumulator2::decide(&s.srs, &acc),
        "decider accepted z != p(x, y) via a scaled EqTree (root not pinned to 1)"
    );
}

#[test]
fn false_claim_with_scaled_eq_tree_is_rejected_after_folding() {
    let s = setup();
    let bad = scaled_tree_accumulator(&s);
    let honest = Accumulator2::rand(&s.srs, &mut thread_rng());

    let mut prover_transcript = Transcript::new(b"new_transcript");
    let mut verifier_transcript = prover_transcript.clone();
    let (instance, witness, q) = Accumulator2::prove(&s.srs, &bad, &honest, &mut prover_transcript);
    let expected = Accumulator2::verify(&s.srs, &bad.instance, &honest.instance, q, &mut verifier_transcript);
    assert_eq!(instance, expected);

    assert!(
        !Accumulator2::decide(&s.srs, &Accumulator2::new(&instance, &witness)),
        "decider accepted a folded accumulator carrying z != p(x, y) via a scaled EqTree"
    );
}
