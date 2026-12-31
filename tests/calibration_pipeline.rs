#![forbid(unsafe_code)]

use interval_affine_rs::{
    CalibrationChain, CalibrationStage, ContextN, DifferentialReading, Error, Feasibility,
    Interval, RatioReading, MAX_TICK,
};

#[test]
fn four_stage_adc_pipeline_fused_vs_stage_by_stage_and_regression_witness() {
    // 4-stage ADC -> mV -> gain trim -> temperature pipeline.
    let mut chain = CalibrationChain::<4>::new();
    chain
        .push(CalibrationStage::OffsetTicks(-120))
        .expect("stage 1");
    chain
        .push(CalibrationStage::GainRational {
            num: 3300,
            den: 4096,
        })
        .expect("stage 2");
    chain
        .push(CalibrationStage::GainRational {
            num: 1003,
            den: 1000,
        })
        .expect("stage 3");
    chain
        .push(CalibrationStage::AffineTransfer {
            gain_num: 10,
            gain_den: 100,
            offset_ticks: -50,
        })
        .expect("stage 4");
    assert_eq!(chain.len(), 4);
    assert_eq!(chain.capacity(), 4);
    assert!(!chain.is_empty());
    assert_eq!(
        chain.push(CalibrationStage::OffsetTicks(1)).err(),
        Some(Error::Exhausted)
    );

    let ctx_fused = ContextN::<8>::new();
    let adc_f = ctx_fused.observe(2040, 2060).expect("adc_f");
    let used_before = ctx_fused.used_slots();
    let out_fused = chain.apply_fused(adc_f).expect("apply_fused").report();
    assert!(ctx_fused.used_slots() <= used_before + 1);

    let ctx_seq = ContextN::<8>::new();
    let adc_s = ctx_seq.observe(2040, 2060).expect("adc_s");
    let out_seq = chain.apply_form(adc_s).expect("apply_form").report();
    assert!(out_fused.width() <= out_seq.width());
    assert!(out_fused.lo >= out_seq.lo && out_fused.hi <= out_seq.hi);

    // Verify exact rational endpoints for adc in {2040, 2060}:
    // y(x) = (((x - 120) * 3300 / 4096) * 1003 / 1000) * 10 / 100 - 50
    //      = (x - 120) * 33099 / 409600 - 50
    for adc_val in [2040i128, 2060i128] {
        let num = (adc_val - 120) * 33_099 - 50 * 409_600;
        let den = 409_600i128;
        assert!(i128::from(out_fused.lo) * den <= num);
        assert!(num <= i128::from(out_fused.hi) * den);
    }

    // Condensed evaluation consumes zero slots even when the context is full.
    let ctx_cond = ContextN::<1>::new();
    let adc_c = ctx_cond.observe(2040, 2060).expect("adc_c");
    assert_eq!(ctx_cond.remaining_slots(), 0);
    let out_cond = chain
        .apply_condensed(adc_c.into_condensed())
        .expect("apply_condensed")
        .report();
    assert_eq!(ctx_cond.used_slots(), 1);
    assert!(out_cond.lo <= out_fused.lo && out_cond.hi >= out_fused.hi);

    // 3-stage fused tightness regression witness:
    // x = [417, 2475], GainRational(-35, 1000) -> GainRational(4, 1000) -> AffineTransfer(10, 5, -12).
    // Exact range is [-12.6930, -12.1168].
    let witness_chain = CalibrationChain::<4>::try_from_slice(&[
        CalibrationStage::GainRational {
            num: -35,
            den: 1000,
        },
        CalibrationStage::GainRational { num: 4, den: 1000 },
        CalibrationStage::AffineTransfer {
            gain_num: 10,
            gain_den: 5,
            offset_ticks: -12,
        },
    ])
    .expect("witness chain");

    let wf_ctx = ContextN::<4>::new();
    let wx_f = wf_ctx.observe(417, 2475).expect("wx_f");
    let wf_rep = witness_chain
        .apply_fused(wx_f)
        .expect("witness fused")
        .report();
    assert_eq!((wf_rep.lo, wf_rep.hi), (-13, -12));
    assert_eq!(wf_rep.width(), 1);
    assert_eq!(wf_ctx.used_slots(), 2); // 1 input slot + 1 rounding slot

    let ws_ctx = ContextN::<4>::new();
    let wx_s = ws_ctx.observe(417, 2475).expect("wx_s");
    let ws_rep = witness_chain
        .apply_form(wx_s)
        .expect("witness seq")
        .report();
    assert_eq!((ws_rep.lo, ws_rep.hi), (-14, -12));
    assert_eq!(ws_rep.width(), 2);
}

#[test]
fn compose_exact_gcd_non_integer_overflow_precedence_and_canonical_eq() {
    // Empty chain folds to identity AffineTransfer(1/1, 0).
    let empty = CalibrationChain::<4>::new();
    assert_eq!(
        empty.compose_exact(),
        Ok(Some(CalibrationStage::AffineTransfer {
            gain_num: 1,
            gain_den: 1,
            offset_ticks: 0,
        }))
    );

    // Negative denominators and GCD cancellation fold cleanly.
    let cancel = CalibrationChain::<4>::try_from_slice(&[
        CalibrationStage::GainRational { num: -6, den: -9 }, // 2/3
        CalibrationStage::GainRational { num: 15, den: -10 }, // -3/2 -> product -1/1
        CalibrationStage::OffsetTicks(25),
    ])
    .expect("cancel");
    assert_eq!(
        cancel.compose_exact(),
        Ok(Some(CalibrationStage::AffineTransfer {
            gain_num: -1,
            gain_den: 1,
            offset_ticks: 25,
        }))
    );

    // Non-integer folded offset with in-range gain returns Ok(None).
    let non_int = CalibrationChain::<4>::try_from_slice(&[
        CalibrationStage::OffsetTicks(1),
        CalibrationStage::GainRational { num: 1, den: 2 },
    ])
    .expect("non_int");
    assert_eq!(non_int.compose_exact(), Ok(None));
    // Yet apply_fused handles the non-integer rational offset natively!
    let ctx = ContextN::<4>::new();
    let x = ctx.observe(3, 5).expect("x");
    let fused = non_int.apply_fused(x).expect("fused non-int").report();
    // (x + 1) / 2 on [3, 5] == [2, 3].
    assert_eq!((fused.lo, fused.hi), (2, 3));

    // Huge coprime denominators exceed MAX_TICK -> Err(Error::Overflow).
    let huge_den = CalibrationChain::<4>::try_from_slice(&[
        CalibrationStage::GainRational {
            num: 1,
            den: 999_983,
        },
        CalibrationStage::GainRational {
            num: 1,
            den: 999_979,
        },
    ])
    .expect("huge_den");
    assert_eq!(huge_den.compose_exact(), Err(Error::Overflow));

    // Precedence when folded offset is non-integer AND reduced gain exceeds MAX_TICK:
    // Err(Error::Overflow) wins over Ok(None).
    let both_overflow_and_non_int = CalibrationChain::<4>::try_from_slice(&[
        CalibrationStage::OffsetTicks(1),
        CalibrationStage::GainRational {
            num: 1,
            den: 999_983,
        },
        CalibrationStage::GainRational {
            num: 1,
            den: 999_979,
        },
    ])
    .expect("both");
    assert_eq!(
        both_overflow_and_non_int.compose_exact(),
        Err(Error::Overflow)
    );

    // Stage validation errors on push/try_from_slice (including i64 extrema without panic).
    let mut c_val = CalibrationChain::<2>::new();
    assert_eq!(
        c_val
            .push(CalibrationStage::GainRational { num: 1, den: 0 })
            .err(),
        Some(Error::DivisionByZero)
    );
    assert_eq!(
        c_val
            .push(CalibrationStage::AffineTransfer {
                gain_num: i64::MIN,
                gain_den: 0,
                offset_ticks: i64::MAX,
            })
            .err(),
        Some(Error::DivisionByZero)
    );
    assert_eq!(
        c_val.push(CalibrationStage::IntegerGain(i64::MIN)).err(),
        Some(Error::ScaleRange)
    );
    assert_eq!(
        c_val
            .push(CalibrationStage::OffsetTicks(MAX_TICK + 1))
            .err(),
        Some(Error::InputRange)
    );
    assert_eq!(c_val.len(), 0);

    // Canonical PartialEq compares only active stages regardless of construction path.
    let mut built = CalibrationChain::<4>::new();
    built.push(CalibrationStage::OffsetTicks(5)).expect("p1");
    built.push(CalibrationStage::IntegerGain(2)).expect("p2");
    let sliced = CalibrationChain::<4>::try_from_slice(&[
        CalibrationStage::OffsetTicks(5),
        CalibrationStage::IntegerGain(2),
    ])
    .expect("sliced");
    assert_eq!(built, sliced);
    assert_ne!(built, CalibrationChain::<4>::new());
}

#[test]
fn differential_reading_cancels_shared_offset_and_handles_naive_overflow() {
    let ctx = ContextN::<8>::new();
    let thermal = ctx.observe(-20, 20).expect("thermal offset");
    let left_raw = ctx
        .observe(104, 106)
        .expect("left_true")
        .add(&thermal)
        .expect("left_raw");
    let right_raw = ctx
        .observe(99, 101)
        .expect("right_true")
        .add(&thermal)
        .expect("right_raw");

    let diff = DifferentialReading::compute(&left_raw, &right_raw, &thermal).expect("diff");
    let d_rep = diff.difference.report();
    assert_eq!((d_rep.lo, d_rep.hi), (3, 7));
    let comp = diff.comparison.expect("naive comparison fits in range");
    assert!(comp.is_consistent());
    assert!(comp.width_saved_vs_reference().expect("saved") > 0);
    assert_eq!(comp.tightened, Some(Interval::new(3, 7).expect("3..7")));

    // With shared CalibrationChain: offset still cancels and naive comparison is consistent.
    let chain = CalibrationChain::<2>::try_from_slice(&[
        CalibrationStage::GainRational { num: 3, den: 2 },
        CalibrationStage::OffsetTicks(-10),
    ])
    .expect("chain");
    let diff_chain =
        DifferentialReading::compute_with_chain(&left_raw, &right_raw, &thermal, &chain)
            .expect("diff_chain");
    let comp_c = diff_chain.comparison.expect("chain comparison");
    assert!(comp_c.is_consistent());
    assert!(comp_c.width_saved_vs_reference().expect("saved") > 0);

    // Large shared drift that causes naive interval subtraction to overflow MAX_TICK:
    // correlated DifferentialReading STILL succeeds with comparison == None!
    let big_ctx = ContextN::<4>::new();
    let big_drift = big_ctx
        .observe(-600_000_000, 600_000_000)
        .expect("big_drift");
    let big_left = big_drift.shift(100).expect("big_left");
    let big_right = big_drift.shift(90).expect("big_right");
    let big_diff =
        DifferentialReading::compute(&big_left, &big_right, &big_drift).expect("big_diff");
    assert_eq!(
        (
            big_diff.difference.report().lo,
            big_diff.difference.report().hi
        ),
        (10, 10)
    );
    assert_eq!(big_diff.comparison, None);

    // ContextMismatch check.
    let other_ctx = ContextN::<8>::new();
    let foreign = other_ctx.constant(0).expect("foreign");
    assert_eq!(
        DifferentialReading::compute(&left_raw, &right_raw, &foreign).err(),
        Some(Error::ContextMismatch)
    );
}

#[test]
fn ratio_reading_bridge_large_drift_optional_comparison_and_negative_ratios() {
    // 1. Wheatstone bridge ratiometric calibration with moderate shared drift.
    let ctx = ContextN::<8>::new();
    let z = ctx.observe(-2, 2).expect("zero offset");
    let ref_true = ctx.observe(100, 102).expect("ref_true");
    let sig_true = ctx.observe(50, 52).expect("sig_true");
    let ref_raw = ref_true.add(&z).expect("ref_raw");
    let sig_raw = sig_true.add(&z).expect("sig_raw");

    let reading = RatioReading::compute(&sig_raw, &ref_raw, &z, 1000).expect("bridge ratio");
    let comp = reading.comparison.expect("naive ref valid for small drift");
    assert!(comp.is_consistent());
    assert!(comp.width_saved_vs_reference().expect("saved") > 0);

    // 2. Large shared drift witness: naive denominator [-90, 112] straddles zero,
    // while correlated affine denominator is [10, 12] and ratio encloses [404, 600].
    let drift_ctx = ContextN::<8>::new();
    let big_z = drift_ctx.observe(-50, 50).expect("big_z [-50, 50]");
    let ref_t = drift_ctx.observe(10, 12).expect("ref [10, 12]");
    let sig_t = drift_ctx.observe(5, 6).expect("sig [5, 6]");
    let ref_r = ref_t.add(&big_z).expect("ref_r [-40, 62]");
    let sig_r = sig_t.add(&big_z).expect("sig_r [-45, 56]");

    // Confirm naive denominator genuinely straddles zero.
    let naive_den = ref_r
        .interval()
        .sub(big_z.interval())
        .expect("naive den [-90, 112]");
    assert_eq!(naive_den, Interval::new(-90, 112).expect("-90..112"));

    let drifted = RatioReading::compute(&sig_r, &ref_r, &big_z, 1000)
        .expect("correlated ratio must succeed despite naive zero-straddle");
    let dr_rep = drifted.ratio.report();
    assert_eq!((dr_rep.lo, dr_rep.hi), (404, 600));
    assert_eq!(drifted.comparison, None);

    // 3. Correlated denominator genuinely straddling zero returns Err(DivisionByZero).
    let bad_ref = drift_ctx
        .observe(-1, 1)
        .expect("bad_ref")
        .add(&big_z)
        .expect("r");
    assert_eq!(
        RatioReading::compute(&sig_r, &bad_ref, &big_z, 1000).err(),
        Some(Error::DivisionByZero)
    );

    // 4. Negative-ratio regression tests: negative signal / positive ref,
    // positive signal / negative ref, and negative / negative.
    struct NegCase {
        sig: (i64, i64),
        ref_range: (i64, i64),
        scale: i64,
    }
    let neg_cases = [
        NegCase {
            sig: (-7, -5),
            ref_range: (10, 12),
            scale: 10,
        },
        NegCase {
            sig: (5, 7),
            ref_range: (-12, -10),
            scale: 10,
        },
        NegCase {
            sig: (-7, -5),
            ref_range: (-12, -10),
            scale: 10,
        },
    ];
    for case in &neg_cases {
        let ((s_lo, s_hi), (r_lo, r_hi), scale) = (case.sig, case.ref_range, case.scale);
        let nctx = ContextN::<8>::new();
        let nz = nctx.observe(-1, 1).expect("nz");
        let ns = nctx
            .observe(s_lo, s_hi)
            .expect("ns")
            .add(&nz)
            .expect("ns+nz");
        let nr = nctx
            .observe(r_lo, r_hi)
            .expect("nr")
            .add(&nz)
            .expect("nr+nz");
        let res = RatioReading::compute(&ns, &nr, &nz, scale).expect("neg ratio");
        let comp = res.comparison.expect("naive comparison present");
        assert!(comp.is_consistent());

        // Check all 4 exact rational corners lie in BOTH affine and reference enclosures.
        for s_val in [s_lo, s_hi] {
            for r_val in [r_lo, r_hi] {
                let (num, d) = if r_val < 0 {
                    (-i128::from(scale) * i128::from(s_val), -i128::from(r_val))
                } else {
                    (i128::from(scale) * i128::from(s_val), i128::from(r_val))
                };
                assert!(i128::from(comp.affine.lo()) * d <= num);
                assert!(num <= i128::from(comp.affine.hi()) * d);
                assert!(i128::from(comp.reference.lo()) * d <= num);
                assert!(num <= i128::from(comp.reference.hi()) * d);
            }
        }
    }

    // Error precedence: ContextMismatch before ScaleRange.
    let other_ctx = ContextN::<8>::new();
    let foreign = other_ctx.constant(1).expect("foreign");
    assert_eq!(
        RatioReading::compute(&sig_raw, &ref_raw, &foreign, i64::MIN).err(),
        Some(Error::ContextMismatch)
    );
    assert_eq!(
        RatioReading::compute(&sig_raw, &ref_raw, &z, i64::MAX).err(),
        Some(Error::ScaleRange)
    );
}

#[test]
fn audit_with_spec_pass_marginal_fail_and_dominant_slot() {
    let chain = CalibrationChain::<2>::try_from_slice(&[
        CalibrationStage::IntegerGain(2),
        CalibrationStage::OffsetTicks(10),
    ])
    .expect("chain");

    let ctx = ContextN::<4>::new();
    let minor = ctx.observe(0, 2).expect("minor slot 0");
    let major = ctx.observe(10, 20).expect("major slot 1");
    let input = minor.add(&major).expect("input [10, 22]");
    // Fused output is 2 * [10, 22] + 10 = [30, 54], slot 1 weight = 20, slot 0 weight = 4.

    let pass = chain
        .audit_with_spec(input, Interval::new(25, 60).expect("25..60"))
        .expect("pass");
    assert_eq!(pass.margin.feasibility, Feasibility::DefinitelySatisfied);
    assert_eq!(pass.active_slots, 2);
    assert_eq!(pass.dominant_slot.expect("dominant").slot, 1);

    let marginal = chain
        .audit_with_spec(input, Interval::new(35, 50).expect("35..50"))
        .expect("marginal");
    assert_eq!(marginal.margin.feasibility, Feasibility::PossiblySatisfied);

    let fail = chain
        .audit_with_spec(input, Interval::new(100, 120).expect("100..120"))
        .expect("fail");
    assert_eq!(fail.margin.feasibility, Feasibility::DefinitelyViolated);
    assert!(fail.margin.best_case_margin < 0);
}
