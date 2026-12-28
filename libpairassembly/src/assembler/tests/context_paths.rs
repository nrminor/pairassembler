use super::common::{expect_found, rec, validation_demo_pair};
use crate::{
    CorrectionParams, Error,
    assembler::{
        Assembler, HasValidationMetrics, OverlapParams, OverlapValidator, PairInput, TiePolicy,
        ValidatedContext, context::MateEvidence, ops::CorrectOp,
    },
    errors::{CorrectionError, OverlapError, ValidationError},
    prelude::utils::reverse_complement,
    validate::ValidationPreset,
};

#[test]
fn test_on_pair_process_delegates() {
    let overlap = OverlapParams::default()
        .with_min_overlap(3)
        .with_min_comparisons(3)
        .with_tie_policy(TiePolicy::Reject);
    let mut asm = Assembler::builder()
        .with_overlap_params(overlap)
        .with_validator(OverlapValidator::from_preset(ValidationPreset::Loose))
        .build()
        .expect("assembler builder should accept explicit overlap settings");
    let pair = PairInput::new(
        rec("read1", "ACGTACGT", "IIIIIIII"),
        rec("read1", "ACGTACGT", "IIIIIIII"),
    );

    let delegated = asm
        .on_pair(&pair)
        .expect("on_pair should convert tuple records into read-pair context")
        .process();
    assert!(matches!(
        delegated,
        Err(Error::Overlap(OverlapError::OverlapTie { .. }))
    ));
}

fn relaxed_loose_validator() -> OverlapValidator {
    OverlapValidator::from_preset(ValidationPreset::Loose)
        .with_k(1)
        .with_min_complexity_score(4)
}

#[test]
fn test_read_egress_uses_fastq_ascii_qualities() {
    let overlap = OverlapParams::default()
        .with_min_overlap(3)
        .with_min_comparisons(3);
    let mut asm = Assembler::builder()
        .with_overlap_params(overlap)
        .with_validator(relaxed_loose_validator())
        .build()
        .expect("assembler builder should accept explicit overlap settings");
    let pair = validation_demo_pair("read-egress");

    let ready = asm
        .on_pair(&pair)
        .expect("on_pair should convert tuple records into read-pair context");
    let ready_pair = ready.as_read_pair();
    assert!(
        ready_pair
            .fwd_quality_scores()
            .bytes()
            .all(|quality| quality == b'I')
    );

    let uncorrected_merged = ready
        .clone()
        .find_overlap()
        .map(expect_found)
        .expect("overlap stage should run before uncorrected merge egress")
        .merge()
        .expect("merge should succeed for borrowed uncorrected egress fixture");
    let uncorrected_merged_read = uncorrected_merged
        .into_owned_read()
        .expect("uncorrected merged egress should materialize ASCII qualities");
    assert_eq!(
        uncorrected_merged_read.sequence().len(),
        uncorrected_merged_read.quality_scores().len()
    );
    assert!(
        uncorrected_merged_read
            .quality_scores()
            .bytes()
            .all(|quality| quality >= b'!')
    );
}

#[test]
fn test_chainable_owned_egress_hides_context_carriers() {
    let overlap = OverlapParams::default()
        .with_min_overlap(3)
        .with_min_comparisons(3);
    let mut asm = Assembler::builder()
        .with_overlap_params(overlap)
        .with_validator(relaxed_loose_validator())
        .build()
        .expect("assembler builder should accept explicit overlap settings");

    let merged = asm
        .on_pair(&validation_demo_pair("read-owned-merged"))
        .expect("on_pair should convert tuple records into read-pair context")
        .find_overlap()
        .map(expect_found)
        .expect("overlap stage should run without scanner/conversion errors")
        .validate()
        .expect("validation should succeed before owned merged egress")
        .merge()
        .expect("merge should succeed before owned merged egress")
        .correct()
        .expect("correction should succeed before owned merged egress")
        .into_owned_read()
        .expect("corrected merged context should convert into an owned read");
    assert_eq!(merged.id(), "read-owned-merged");
    assert_eq!(merged.sequence().len(), merged.quality_scores().len());
    assert!(
        merged
            .quality_scores()
            .bytes()
            .all(|quality| quality >= b'!')
    );

    let pair = asm
        .on_pair(&validation_demo_pair("read-owned-pair"))
        .expect("on_pair should convert tuple records into read-pair context")
        .find_overlap()
        .map(expect_found)
        .expect("overlap stage should run without scanner/conversion errors")
        .correct()
        .expect("correction should succeed before owned pair egress")
        .into_owned_pair()
        .expect("corrected pair context should convert into an owned pair");
    let borrowed = pair.as_read_pair();
    assert_eq!(borrowed.fwd_id(), "read-owned-pair");
    assert_eq!(borrowed.rev_id(), "read-owned-pair");
    assert_eq!(
        borrowed.fwd_sequence().len(),
        borrowed.fwd_quality_scores().len()
    );
    assert_eq!(
        borrowed.rev_sequence().len(),
        borrowed.rev_quality_scores().len()
    );
}

#[test]
fn test_context_validated_and_unvalidated_paths_exist() {
    let overlap = OverlapParams::default()
        .with_min_overlap(3)
        .with_min_comparisons(3);
    let mut asm = Assembler::builder()
        .with_overlap_params(overlap)
        .with_validator(relaxed_loose_validator())
        .build()
        .expect("assembler builder should accept explicit overlap settings");
    let pair1 = validation_demo_pair("read1");
    let pair2 = validation_demo_pair("read2");

    let checked = asm
        .on_pair(&pair1)
        .expect("on_pair should convert tuple records into read-pair context")
        .find_overlap()
        .map(expect_found)
        .expect("overlap stage should run without scanner/conversion errors")
        .validate();
    assert!(checked.is_ok());

    let unvalidated = asm
        .on_pair(&pair2)
        .expect("on_pair should convert tuple records into read-pair context")
        .find_overlap()
        .map(expect_found)
        .expect("overlap stage should run without scanner/conversion errors")
        .merge();
    assert!(unvalidated.is_ok());
}

#[test]
fn test_overlap_context_clone_branches_without_recomputing_overlap_selection() {
    let overlap = OverlapParams::default()
        .with_min_overlap(3)
        .with_min_comparisons(3);
    let mut asm = Assembler::builder()
        .with_overlap_params(overlap)
        .with_validator(relaxed_loose_validator())
        .build()
        .expect("assembler builder should accept explicit overlap settings");
    let pair = validation_demo_pair("read-clone");

    let ctx = asm
        .on_pair(&pair)
        .expect("on_pair should convert tuple records into read-pair context")
        .find_overlap()
        .map(expect_found)
        .expect("overlap stage should run without scanner/conversion errors");
    let checked = ctx
        .clone()
        .validate()
        .expect("validation should succeed for overlap-clone fixture")
        .merge()
        .expect("checked merge should succeed for overlap-clone fixture")
        .correct()
        .expect("checked correction should succeed for overlap-clone fixture");
    let unvalidated = ctx
        .merge()
        .expect("unvalidated merge should succeed for overlap-clone fixture")
        .correct()
        .expect("merged correction should succeed for overlap-clone fixture");
    let checked = checked
        .into_owned_read()
        .expect("checked corrected merge should convert to owned read");
    let unvalidated = unvalidated
        .into_owned_read()
        .expect("unvalidated corrected merge should convert to owned read");

    assert_eq!(checked.id(), unvalidated.id());
    assert_eq!(checked.sequence(), unvalidated.sequence());
    assert_eq!(checked.quality_scores(), unvalidated.quality_scores());
}

#[test]
fn test_correct_pair_validated_and_unvalidated_paths_match() {
    let overlap = OverlapParams::default()
        .with_min_overlap(3)
        .with_min_comparisons(3);
    let mut asm = Assembler::builder()
        .with_overlap_params(overlap)
        .with_validator(relaxed_loose_validator())
        .build()
        .expect("assembler builder should accept explicit overlap settings");
    let pair = validation_demo_pair("read-correct");

    let ctx = asm
        .on_pair(&pair)
        .expect("on_pair should convert tuple records into read-pair context")
        .find_overlap()
        .map(expect_found)
        .expect("overlap stage should run without scanner/conversion errors");
    let checked = ctx
        .clone()
        .validate()
        .expect("validation should succeed for validated-vs-unvalidated fixture")
        .correct()
        .expect("validated correction should succeed for validated-vs-unvalidated fixture");
    let unvalidated = ctx
        .correct()
        .expect("unvalidated correction should succeed for validated-vs-unvalidated fixture");
    let checked = checked
        .into_owned_pair()
        .expect("validated corrected pair should convert to owned pair");
    let unvalidated = unvalidated
        .into_owned_pair()
        .expect("unvalidated corrected pair should convert to owned pair");
    let checked = checked.as_read_pair();
    let unvalidated = unvalidated.as_read_pair();

    assert_eq!(checked.fwd_id(), unvalidated.fwd_id());
    assert_eq!(checked.fwd_sequence(), unvalidated.fwd_sequence());
    assert_eq!(checked.fwd_quality_bytes(), unvalidated.fwd_quality_bytes());
    assert_eq!(checked.rev_sequence(), unvalidated.rev_sequence());
    assert_eq!(checked.rev_quality_bytes(), unvalidated.rev_quality_bytes());
}

#[test]
fn test_unvalidated_pair_correction_keeps_overlap_reverse_complement_consistent() {
    let overlap = OverlapParams::default()
        .with_min_overlap(3)
        .with_min_comparisons(3);
    let mut asm = Assembler::builder()
        .with_overlap_params(overlap)
        .build()
        .expect("assembler builder should accept explicit overlap settings");
    let pair = validation_demo_pair("read-correct-overlap-consistency");

    let corrected = asm
        .on_pair(&pair)
        .expect("on_pair should convert tuple records into read-pair context")
        .find_overlap()
        .map(expect_found)
        .expect("overlap stage should run without scanner/conversion errors")
        .correct()
        .expect("unvalidated pair correction should succeed for correction-consistency fixture");
    let corrected = corrected
        .into_owned_pair()
        .expect("corrected pair should convert to owned pair");
    let corrected = corrected.as_read_pair();

    let rev_rc = reverse_complement(corrected.rev_sequence());
    assert_eq!(corrected.fwd_sequence(), rev_rc);
}

#[test]
fn test_correct_pair_checked_path_fails_for_low_confidence_overlap() {
    let overlap = OverlapParams::default()
        .with_min_overlap(3)
        .with_min_comparisons(3);
    let validator = OverlapValidator::from_preset(ValidationPreset::Strict);
    let mut asm = Assembler::builder()
        .with_overlap_params(overlap)
        .with_validator(validator)
        .build()
        .expect("assembler builder should accept explicit overlap/validation settings");
    let pair = PairInput::new(
        rec("read-low-confidence", "ACGTACGT", "IIIIIIII"),
        rec("read-low-confidence", "TCGTACGT", "IIIIIIII"),
    );

    let ctx = asm
        .on_pair(&pair)
        .expect("on_pair should convert tuple records into read-pair context")
        .find_overlap()
        .map(expect_found)
        .expect("overlap stage should run without scanner/conversion errors");
    assert!(ctx.clone().correct().is_ok());
    assert!(ctx.validate().and_then(ValidatedContext::correct).is_err());
}

#[test]
fn test_corrected_pair_context_validates_corrected_slices() {
    let overlap = OverlapParams::default()
        .with_min_overlap(3)
        .with_min_comparisons(3);
    let validator = OverlapValidator::from_preset(ValidationPreset::Strict)
        .with_k(1)
        .with_min_complexity_score(4);
    let mut asm = Assembler::builder()
        .with_overlap_params(overlap)
        .with_validator(validator)
        .build()
        .expect("assembler builder should accept explicit overlap/validation settings");
    let pair = PairInput::new(
        rec("read-correct-then-validate", "ACGTACGT", "IIIIIIII"),
        rec("read-correct-then-validate", "TCGTACGT", "IIIIIIII"),
    );

    let ctx = asm
        .on_pair(&pair)
        .expect("on_pair should convert tuple records into read-pair context")
        .find_overlap()
        .map(expect_found)
        .expect("overlap stage should run without scanner/conversion errors");

    assert!(ctx.clone().validate().is_err());

    let validated_corrected = ctx
        .correct()
        .expect("unvalidated correction should succeed before corrected validation")
        .validate()
        .expect("corrected slices should validate after pair correction");
    assert_eq!(validated_corrected.validation_metrics().mismatch_count(), 0);
}

#[test]
fn test_corrected_pair_context_merges_corrected_slices() {
    let overlap = OverlapParams::default()
        .with_min_overlap(3)
        .with_min_comparisons(3);
    let validator = OverlapValidator::from_preset(ValidationPreset::Strict)
        .with_k(1)
        .with_min_complexity_score(4);
    let mut asm = Assembler::builder()
        .with_overlap_params(overlap)
        .with_validator(validator)
        .build()
        .expect("assembler builder should accept explicit overlap/validation settings");
    let pair = PairInput::new(
        rec("read-correct-merge", "ACGTACGT", "IIIIIIII"),
        rec("read-correct-merge", "TCGTACGT", "IIIIIIII"),
    );

    let ctx = asm
        .on_pair(&pair)
        .expect("on_pair should convert tuple records into read-pair context")
        .find_overlap()
        .map(expect_found)
        .expect("overlap stage should run without scanner/conversion errors");

    let checked = ctx
        .clone()
        .correct()
        .expect("pair correction should succeed before corrected checked merge")
        .validate()
        .expect("corrected pair slices should validate before checked merge")
        .merge()
        .expect("checked merge should accept corrected pair slices");
    let unvalidated = ctx
        .correct()
        .expect("pair correction should succeed before corrected unvalidated merge")
        .merge()
        .expect("unvalidated merge should accept corrected pair slices");
    let checked = checked
        .into_owned_read()
        .expect("checked corrected merge should convert to owned read");
    let unvalidated = unvalidated
        .into_owned_read()
        .expect("unvalidated corrected merge should convert to owned read");

    assert_eq!(checked.id(), unvalidated.id());
    assert_eq!(checked.sequence(), unvalidated.sequence());
    assert_eq!(checked.quality_scores(), unvalidated.quality_scores());
}

#[test]
fn test_merged_context_validates_retained_overlap() {
    let overlap = OverlapParams::default()
        .with_min_overlap(3)
        .with_min_comparisons(3);
    let mut asm = Assembler::builder()
        .with_overlap_params(overlap)
        .with_validator(relaxed_loose_validator())
        .build()
        .expect("assembler builder should accept explicit overlap/validation settings");
    let pair = validation_demo_pair("read-merge-validate");

    let validated_merged = asm
        .on_pair(&pair)
        .expect("on_pair should convert tuple records into read-pair context")
        .find_overlap()
        .map(expect_found)
        .expect("overlap stage should run without scanner/conversion errors")
        .merge()
        .expect("merge should retain enough overlap evidence for later validation")
        .validate()
        .expect("merged context should validate retained overlap evidence");

    assert_eq!(validated_merged.validation_metrics().mismatch_count(), 0);
}

#[test]
fn test_corrected_merged_context_validates_corrected_overlap() {
    let overlap = OverlapParams::default()
        .with_min_overlap(3)
        .with_min_comparisons(3);
    let validator = OverlapValidator::from_preset(ValidationPreset::Strict)
        .with_k(1)
        .with_min_complexity_score(4);
    let mut asm = Assembler::builder()
        .with_overlap_params(overlap)
        .with_validator(validator)
        .build()
        .expect("assembler builder should accept explicit overlap/validation settings");
    let pair = PairInput::new(
        rec("read-merge-correct-validate", "ACGTACGT", "IIIIIIII"),
        rec("read-merge-correct-validate", "TCGTACGT", "IIIIIIII"),
    );

    let merged = asm
        .on_pair(&pair)
        .expect("on_pair should convert tuple records into read-pair context")
        .find_overlap()
        .map(expect_found)
        .expect("overlap stage should run without scanner/conversion errors")
        .merge()
        .expect("merge should retain overlap evidence for later correction and validation");

    assert!(matches!(
        merged.clone().validate(),
        Err(Error::Validation(
            ValidationError::ExcessiveObservedMismatchRate { .. }
        ))
    ));

    let validated_corrected_merged = merged
        .correct()
        .expect("merged correction should retain corrected overlap evidence")
        .validate()
        .expect("corrected merged context should validate corrected overlap evidence");

    assert_eq!(
        validated_corrected_merged
            .validation_metrics()
            .mismatch_count(),
        0
    );
}

#[test]
fn test_merge_first_defers_the_requested_mate_correction_until_validation() {
    let mut asm = Assembler::builder()
        .with_overlap_params(
            OverlapParams::default()
                .with_min_overlap(3)
                .with_min_comparisons(3),
        )
        .with_validator(
            OverlapValidator::from_preset(ValidationPreset::Strict)
                .with_k(1)
                .with_min_complexity_score(4),
        )
        .build()
        .expect("valid config");
    let pair = PairInput::new(
        rec("read", "ACGTACGT", "IIIIIIII"),
        rec("read", "TCGTACGT", "IIIIIIII"),
    );
    let overlap = expect_found(
        asm.on_pair(&pair)
            .expect("input")
            .find_overlap()
            .expect("search"),
    );
    // Retain the mismatch, but lower the qualities enough to pass strict validation.
    let params = CorrectionParams::default()
        .quality_only()
        .with_max_output_qual(10);
    let merged = overlap.clone().merge().expect("merge");
    let deferred = merged
        .correct_with_params(params)
        .expect("correct consensus");
    assert!(matches!(deferred.evidence, MateEvidence::Deferred { .. }));
    assert_eq!(format!("{:?}", deferred.evidence), "Deferred");
    let output = deferred.clone().into_owned_read().expect("direct output");
    assert_eq!(output.sequence(), "ACGTACGT");
    assert!(output.quality_bytes().iter().all(|&q| q <= b'+'));
    let validated = deferred.validate().expect("use corrected qualities");
    let eager = overlap
        .correct_with_params(params)
        .expect("correct mates")
        .merge()
        .expect("merge");
    assert!(matches!(eager.evidence, MateEvidence::Corrected(_)));
    let reference = eager.validate().expect("validate existing mates");
    let metrics = validated.validation_metrics();
    assert_eq!(metrics.mismatch_count(), 1);
    assert_eq!(
        metrics.expected_overlap_error_count().to_bits(),
        reference
            .validation_metrics()
            .expected_overlap_error_count()
            .to_bits()
    );
    assert_eq!(
        validated.into_owned_read().expect("validated output"),
        output
    );
}

#[test]
fn test_merge_first_reports_malformed_consensus_during_correction() {
    let mut asm = Assembler::builder()
        .with_overlap_params(
            OverlapParams::default()
                .with_min_overlap(3)
                .with_min_comparisons(3),
        )
        .build()
        .expect("valid config");
    let pair = PairInput::new(
        rec("read", "ACGTACGT", "IIIIIIII"),
        rec("read", "ACGTACGT", "IIIIIIII"),
    );
    let overlap = expect_found(
        asm.on_pair(&pair)
            .expect("input")
            .find_overlap()
            .expect("search"),
    );
    let mut merged = overlap.merge().expect("merge");
    merged.consensus.quality_scores.push(20);
    assert!(matches!(
        merged.correct(),
        Err(Error::Correction(
            CorrectionError::ConsensusLengthMismatch {
                seq_len: 8,
                qual_len: 9
            }
        ))
    ));
}

#[test]
fn test_validate_predicate_matches_expected_overlap_quality() {
    let overlap = OverlapParams::default()
        .with_min_overlap(3)
        .with_min_comparisons(3);
    let mut good_asm = Assembler::builder()
        .with_overlap_params(overlap)
        .with_validator(relaxed_loose_validator())
        .build()
        .expect("assembler builder should accept explicit overlap/validation settings");

    let good_pair = validation_demo_pair("read-valid-predicate");
    let good_ctx = good_asm
        .on_pair(&good_pair)
        .expect("on_pair should convert tuple records into read-pair context")
        .find_overlap()
        .map(expect_found)
        .expect("overlap stage should run without scanner/conversion errors");
    assert!(
        good_ctx
            .is_valid()
            .expect("predicate validation should evaluate cleanly")
    );

    let mut low_conf_asm = Assembler::builder()
        .with_overlap_params(overlap)
        .with_validator(OverlapValidator::from_preset(ValidationPreset::Strict))
        .build()
        .expect("assembler builder should accept explicit overlap/validation settings");

    let low_conf_pair = PairInput::new(
        rec("read-invalid-predicate", "ACGTACGT", "IIIIIIII"),
        rec("read-invalid-predicate", "TCGTACGT", "IIIIIIII"),
    );
    let low_conf_ctx = low_conf_asm
        .on_pair(&low_conf_pair)
        .expect("on_pair should convert tuple records into read-pair context")
        .find_overlap()
        .map(expect_found)
        .expect("overlap stage should run without scanner/conversion errors");
    assert!(
        !low_conf_ctx
            .is_valid()
            .expect("predicate validation should evaluate cleanly")
    );
}

#[test]
fn test_validated_context_retains_validation_metrics() {
    let overlap = OverlapParams::default()
        .with_min_overlap(3)
        .with_min_comparisons(3);
    let mut asm = Assembler::builder()
        .with_overlap_params(overlap)
        .with_validator(relaxed_loose_validator())
        .build()
        .expect("assembler builder should accept explicit overlap settings");
    let pair = validation_demo_pair("read-validation-metrics");

    let overlap_ctx = asm
        .on_pair(&pair)
        .expect("on_pair should convert tuple records into read-pair context")
        .find_overlap()
        .map(expect_found)
        .expect("overlap stage should run without scanner/conversion errors");
    assert!(overlap_ctx.validation_metrics_ref().is_none());

    let validated = overlap_ctx
        .validate()
        .expect("validation should succeed for retained-metrics fixture");
    let metrics = validated.validation_metrics();

    assert!(metrics.overlap_len() >= metrics.min_informative_overlap_len());
    assert!(metrics.mismatch_count() <= metrics.overlap_len());
}

#[test]
fn test_validated_context_predicate_short_circuits_from_retained_metrics() {
    let overlap = OverlapParams::default()
        .with_min_overlap(3)
        .with_min_comparisons(3);
    let mut asm = Assembler::builder()
        .with_overlap_params(overlap)
        .with_validator(relaxed_loose_validator())
        .build()
        .expect("assembler builder should accept explicit overlap settings");
    let pair = validation_demo_pair("read-valid-short-circuit");

    let validated = asm
        .on_pair(&pair)
        .expect("on_pair should convert tuple records into read-pair context")
        .find_overlap()
        .map(expect_found)
        .expect("overlap stage should run without scanner/conversion errors")
        .validate()
        .expect("validation should succeed for short-circuit fixture");

    assert!(
        validated
            .is_valid()
            .expect("validated predicate should use retained metrics cleanly")
    );
}
