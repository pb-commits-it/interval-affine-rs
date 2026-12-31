#![forbid(unsafe_code)]

use interval_affine_rs::{
    check_joint_bounds, CalibrationChain, CalibrationStage, CondensedReport, Context, ContextN,
    Error, Feasibility, Interval, JointFeasibility, RatioReading, ReportN, SlotRestriction,
    MAX_TICK,
};

fn eval_corner<const N: usize>(mid2: i64, coeff2: &[i64; N], corner: &[i8; N]) -> i64 {
    let mut sum2 = i128::from(mid2);
    for j in 0..N {
        sum2 += i128::from(coeff2[j]) * i128::from(corner[j]);
    }
    assert_eq!(sum2 & 1, 0);
    (sum2 / 2) as i64
}

#[test]
fn interval_constructors_arithmetic_and_outward_division() {
    assert_eq!(Interval::new(i64::MIN, 0).err(), Some(Error::InputRange));
    assert_eq!(Interval::new(0, i64::MAX).err(), Some(Error::InputRange));
    assert_eq!(
        Interval::new(MAX_TICK + 1, MAX_TICK + 1).err(),
        Some(Error::InputRange)
    );
    assert_eq!(Interval::new(5, 4).err(), Some(Error::Reversed));
    assert_eq!(
        Interval::point(-MAX_TICK - 1).err(),
        Some(Error::InputRange)
    );

    let a = Interval::new(-3, 2).expect("a");
    let b = Interval::new(4, 7).expect("b");
    assert_eq!(a.width(), 5);
    assert!(a.contains(0));
    assert!(!a.contains(3));
    assert!(Interval::new(-5, 5).expect("wide").contains_interval(a));
    assert!(!a.contains_interval(b));
    assert_eq!(a.intersect(b), None);
    assert_eq!(a.hull(b), Interval::new(-3, 7).expect("hull"));

    assert_eq!(a.add(b).expect("add"), Interval::new(1, 9).expect("1..9"));
    assert_eq!(
        a.sub(b).expect("sub"),
        Interval::new(-10, -2).expect("-10..-2")
    );
    assert_eq!(
        a.scale(-3).expect("scale"),
        Interval::new(-6, 9).expect("-6..9")
    );
    assert_eq!(
        a.mul(b).expect("mul"),
        Interval::new(-21, 14).expect("-21..14")
    );
    assert_eq!(
        a.square().expect("square([-3, 2])"),
        Interval::new(0, 9).expect("0..9")
    );
    assert_eq!(
        Interval::new(-5, -2).expect("neg").square().expect("sq"),
        Interval::new(4, 25).expect("4..25")
    );

    // Overflow checks and ScaleRange precedence.
    let big = Interval::new(MAX_TICK, MAX_TICK).expect("big");
    assert_eq!(
        big.add(Interval::point(1).expect("1")).err(),
        Some(Error::Overflow)
    );
    assert_eq!(big.scale(i64::MIN).err(), Some(Error::ScaleRange));
    assert_eq!(big.scale(2).err(), Some(Error::Overflow));

    // Outward rational scaling including negative quotients.
    let neg = Interval::new(-7, -5).expect("-7..-5");
    assert_eq!(
        neg.scale_rational(1, 2).expect("[-7,-5] * 1/2"),
        Interval::new(-4, -2).expect("-4..-2")
    );
    assert_eq!(
        neg.scale_rational(-1, -2).expect("[-7,-5] * -1/-2"),
        Interval::new(-4, -2).expect("-4..-2")
    );
    assert_eq!(neg.scale_rational(1, 0).err(), Some(Error::DivisionByZero));
    assert_eq!(
        neg.scale_rational(i64::MIN, 2).err(),
        Some(Error::ScaleRange)
    );

    // Outward interval division: explicit negative-ratio regression tests.
    let pos_den = Interval::new(2, 3).expect("2..3");
    let pos_num = Interval::new(5, 7).expect("5..7");
    let neg_den = Interval::new(-3, -2).expect("-3..-2");

    assert_eq!(
        neg.div(pos_den).expect("[-7,-5]/[2,3]"),
        Interval::new(-4, -1).expect("-4..-1")
    );
    assert_eq!(
        pos_num.div(neg_den).expect("[5,7]/[-3,-2]"),
        Interval::new(-4, -1).expect("-4..-1")
    );
    assert_eq!(
        neg.div(neg_den).expect("[-7,-5]/[-3,-2]"),
        Interval::new(1, 4).expect("1..4")
    );

    // DivisionByZero fires for any zero-containing denominator even when scale == 0.
    for &(lo, hi) in &[(0i64, 5i64), (-5, 5), (-5, 0), (0, 0)] {
        let d = Interval::new(lo, hi).expect("d");
        assert_eq!(pos_num.scaled_div(d, 0).err(), Some(Error::DivisionByZero));
        assert_eq!(pos_num.div(d).err(), Some(Error::DivisionByZero));
    }
    // ScaleRange beats DivisionByZero.
    assert_eq!(
        pos_num
            .scaled_div(Interval::new(-5, 5).expect("straddle"), i64::MIN)
            .err(),
        Some(Error::ScaleRange)
    );
    // Zero scale with nonzero denominator yields [0, 0].
    assert_eq!(
        pos_num.scaled_div(neg_den, 0).expect("scale 0"),
        Interval::point(0).expect("0")
    );
}

#[test]
fn hybrid_tightening_consistency_and_correlation_savings() {
    let ctx = Context::new();
    let x = ctx
        .observe_interval(Interval::new(1, 4).expect("1..4"))
        .expect("observe x");
    let sq_affine = x.square().expect("x^2");
    let sq_ref = Interval::new(1, 4)
        .expect("1..4")
        .square()
        .expect("ref x^2");
    assert_eq!(sq_ref, Interval::new(1, 16).expect("1..16"));

    let tb = sq_affine.tighten_with(sq_ref);
    assert!(tb.is_consistent());
    assert_eq!(tb.tightened, Some(Interval::new(1, 16).expect("1..16")));
    assert_eq!(tb.width_saved_vs_reference(), Some(0));
    assert!(tb.width_saved_vs_affine().expect("saved vs affine") > 0);

    // Disjoint reference triggers is_consistent() == false.
    let disjoint = sq_affine.tighten_with(Interval::new(20, 30).expect("20..30"));
    assert!(!disjoint.is_consistent());
    assert_eq!(disjoint.tightened, None);
    assert_eq!(disjoint.width_saved_vs_reference(), None);
    assert_eq!(disjoint.width_saved_vs_affine(), None);
    assert_eq!(disjoint.tightening_ratio_ppm(), None);

    // Correlated gap saves 100% (1_000_000 ppm) relative to plain interval [1, 7].
    let offset = ctx.observe(1, 4).expect("offset");
    let raw_l = ctx.constant(105).expect("105");
    let raw_r = ctx.constant(101).expect("101");
    let gap = raw_l
        .sub(&offset)
        .expect("l")
        .sub(&raw_r.sub(&offset).expect("r"))
        .expect("gap");
    let plain_gap = Interval::new(1, 7).expect("plain 1..7");
    let gap_tb = gap.tighten_with(plain_gap);
    assert!(gap_tb.is_consistent());
    assert_eq!(gap_tb.tightened, Some(Interval::point(4).expect("4")));
    assert_eq!(gap_tb.width_saved_vs_reference(), Some(6));
    assert_eq!(gap_tb.tightening_ratio_ppm(), Some(1_000_000));

    // Point reference yields Some(0) ppm.
    let pt_tb = gap.tighten_with(Interval::point(4).expect("4"));
    assert_eq!(pt_tb.tightening_ratio_ppm(), Some(0));
}

#[test]
fn margin_solver_corner_witnesses_interior_peaks_and_correlation() {
    let ctx = ContextN::<4>::new();
    let a = ctx.observe(2, 6).expect("a in [2, 6]");
    let b = ctx.observe(-3, 1).expect("b in [-3, 1]");
    let form = a.sub(&b).expect("a - b in [1, 9]");
    let rep = form.report();
    assert_eq!((rep.lo, rep.hi), (1, 9));

    // check_upper_bound corner witness.
    let ub = form.check_upper_bound(7).expect("ub 7");
    assert_eq!(ub.feasibility, Feasibility::PossiblySatisfied);
    assert_eq!(ub.worst_case_margin, -2);
    assert_eq!(ub.best_case_margin, 6);
    assert_eq!(
        7 - eval_corner(rep.mid2, &rep.coeff2, &ub.worst_case_corner),
        ub.worst_case_margin
    );
    assert_eq!(
        form.check_upper_bound(i64::MIN).err(),
        Some(Error::InputRange)
    );

    // check_lower_bound corner witness.
    let lb = form.check_lower_bound(3).expect("lb 3");
    assert_eq!(lb.feasibility, Feasibility::PossiblySatisfied);
    assert_eq!(lb.worst_case_margin, -2);
    assert_eq!(lb.best_case_margin, 6);
    assert_eq!(
        eval_corner(rep.mid2, &rep.coeff2, &lb.worst_case_corner) - 3,
        lb.worst_case_margin
    );
    assert_eq!(
        form.check_lower_bound(i64::MAX).err(),
        Some(Error::InputRange)
    );

    // Interior-peak check_within cases: [0, 10] vs [4, 6] and [0, 10] vs [4, 7].
    let ctx2 = ContextN::<4>::new();
    let span = ctx2.observe(0, 10).expect("span [0, 10]");
    let span_rep = span.report();

    let even_spec = Interval::new(4, 6).expect("4..6");
    let m_even = span.check_within(even_spec);
    assert_eq!(m_even.feasibility, Feasibility::PossiblySatisfied);
    assert_eq!(m_even.best_case_margin, 1);
    assert_eq!(m_even.worst_case_margin, -4);
    let w_even = eval_corner(span_rep.mid2, &span_rep.coeff2, &m_even.worst_case_corner);
    assert_eq!(
        (w_even - even_spec.lo()).min(even_spec.hi() - w_even),
        m_even.worst_case_margin
    );

    let odd_spec = Interval::new(4, 7).expect("4..7");
    let m_odd = span.check_within(odd_spec);
    assert_eq!(m_odd.feasibility, Feasibility::PossiblySatisfied);
    assert_eq!(m_odd.best_case_margin, 1); // floor(1.5) == 1
    assert_eq!(m_odd.worst_case_margin, -4);

    // Disjoint spec -> DefinitelyViolated with negative best_case_margin.
    let viol = span.check_within(Interval::new(15, 20).expect("15..20"));
    assert_eq!(viol.feasibility, Feasibility::DefinitelyViolated);
    assert_eq!(viol.best_case_margin, -5);
    assert_eq!(viol.worst_case_margin, -15);

    // Shared offset cancellation flips check_difference_within from PossiblySatisfied to DefinitelySatisfied.
    let c3 = ContextN::<4>::new();
    let shared_z = c3.observe(-50, 50).expect("shared_z");
    let fresh_z1 = c3.observe(-50, 50).expect("fresh_z1");
    let fresh_z2 = c3.observe(-50, 50).expect("fresh_z2");
    let r1 = c3.constant(102).expect("102");
    let r2 = c3.constant(100).expect("100");

    let corr_l = r1.sub(&shared_z).expect("corr_l");
    let corr_r = r2.sub(&shared_z).expect("corr_r");
    let uncorr_l = r1.sub(&fresh_z1).expect("uncorr_l");
    let uncorr_r = r2.sub(&fresh_z2).expect("uncorr_r");

    let m_corr = corr_l
        .check_difference_within(&corr_r, 5)
        .expect("corr diff");
    let m_uncorr = uncorr_l
        .check_difference_within(&uncorr_r, 5)
        .expect("uncorr diff");
    assert_eq!(m_corr.feasibility, Feasibility::DefinitelySatisfied);
    assert_eq!(m_corr.worst_case_margin, 3);
    assert_eq!(m_uncorr.feasibility, Feasibility::PossiblySatisfied);
    assert_eq!(m_uncorr.worst_case_margin, -97);

    // Large difference up to 2_000_000_000 does not return spurious Overflow.
    let big_ctx = ContextN::<2>::new();
    let hi_pt = big_ctx.constant(MAX_TICK).expect("MAX_TICK");
    let lo_pt = big_ctx.constant(-MAX_TICK).expect("-MAX_TICK");
    let big_m = hi_pt
        .check_difference_within(&lo_pt, MAX_TICK)
        .expect("2e9 diff must not overflow");
    assert_eq!(big_m.feasibility, Feasibility::DefinitelyViolated);
    assert_eq!(big_m.worst_case_margin, -MAX_TICK);
    assert_eq!(big_m.best_case_margin, -MAX_TICK);

    // Error precedence on check_difference_within.
    let foreign_c4 = ContextN::<4>::new();
    let foreign_zero = foreign_c4.constant(0).expect("foreign 0");
    assert_eq!(
        corr_l.check_difference_within(&foreign_zero, -1).err(),
        Some(Error::ContextMismatch)
    );
    assert_eq!(
        corr_l.check_difference_within(&corr_r, -1).err(),
        Some(Error::InputRange)
    );
    assert_eq!(
        corr_l.check_difference_within(&corr_r, MAX_TICK + 1).err(),
        Some(Error::InputRange)
    );

    // CondensedForm margin checks and hybrid tightening.
    let cf = span.into_condensed().square().expect("cf sq");
    assert_eq!(cf.interval(), Interval::new(-25, 100).expect("-25..100"));
    let cf_tight = cf.tighten_with(Interval::new(0, 100).expect("0..100"));
    assert!(cf_tight.is_consistent());
    assert_eq!(
        cf_tight.tightened,
        Some(Interval::new(0, 100).expect("0..100"))
    );
    let cm_sat = cf.check_within(Interval::new(-30, 120).expect("-30..120"));
    assert_eq!(cm_sat.feasibility, Feasibility::DefinitelySatisfied);
    let cm_pos = cf.check_within(Interval::new(0, 120).expect("0..120"));
    assert_eq!(cm_pos.feasibility, Feasibility::PossiblySatisfied);
    assert!(cf.check_upper_bound(120).expect("cf ub").worst_case_margin >= 0);
    assert!(cf.check_lower_bound(-30).expect("cf lb").worst_case_margin >= 0);
}

#[test]
fn joint_bounds_and_slot_domain_restriction() {
    let ctx = ContextN::<4>::new();
    let x = ctx.observe(0, 10).expect("x in [0, 10]");

    // Single variable constrained to disjoint target windows [8, 10] and [0, 2].
    let pair_conflict = check_joint_bounds(&[
        (x, Interval::new(8, 10).expect("8..10")),
        (x, Interval::new(0, 2).expect("0..2")),
    ])
    .expect("joint check");
    assert_eq!(
        pair_conflict,
        JointFeasibility::DefinitelyInfeasible {
            primary: 0,
            secondary: Some(1),
        }
    );

    // Touching constraints sharing a single feasible boundary point must NOT be declared infeasible.
    let touching_diff = check_joint_bounds(&[
        (x, Interval::new(0, 5).expect("0..5")),
        (x, Interval::new(5, 10).expect("5..10")),
    ])
    .expect("touching diff");
    assert_eq!(touching_diff, JointFeasibility::Indeterminate);

    let neg_for_sum = x.neg(); // [-10, 0]; feasible at x = 5, neg_for_sum = -5 (sum == 0).
    let touching_sum = check_joint_bounds(&[
        (x, Interval::new(5, 10).expect("5..10")),
        (neg_for_sum, Interval::new(-5, 0).expect("-5..0")),
    ])
    .expect("touching sum");
    assert_eq!(touching_sum, JointFeasibility::Indeterminate);

    // Correlated readings a = r - z, b = s - z with mutually inconsistent windows.
    let z = ctx.observe(0, 20).expect("z");
    let a = ctx.constant(105).expect("105").sub(&z).expect("a");
    let b = ctx.constant(100).expect("100").sub(&z).expect("b");
    // Exact a - b == 5, so a in [90, 92] and b in [95, 98] (target diff [-8, -3]) is impossible!
    let corr_conflict = check_joint_bounds(&[
        (a, Interval::new(90, 92).expect("90..92")),
        (b, Interval::new(95, 98).expect("95..98")),
    ])
    .expect("corr conflict");
    assert_eq!(
        corr_conflict,
        JointFeasibility::DefinitelyInfeasible {
            primary: 0,
            secondary: Some(1),
        }
    );

    // ContextMismatch checked even when first constraint is individually contradictory.
    let other_ctx = ContextN::<4>::new();
    let foreign = other_ctx.observe(0, 5).expect("foreign");
    assert_eq!(
        check_joint_bounds(&[
            (x, Interval::new(50, 60).expect("impossible")),
            (foreign, Interval::new(0, 5).expect("0..5")),
        ])
        .err(),
        Some(Error::ContextMismatch)
    );

    // Single-constraint infeasibility and universal satisfaction.
    assert_eq!(
        check_joint_bounds(&[(x, Interval::new(50, 60).expect("50..60"))]).expect("single"),
        JointFeasibility::DefinitelyInfeasible {
            primary: 0,
            secondary: None,
        }
    );
    assert_eq!(
        check_joint_bounds(&[(x, Interval::new(-5, 15).expect("-5..15"))]).expect("sat"),
        JointFeasibility::DefinitelyFeasible
    );
    assert_eq!(
        check_joint_bounds::<4>(&[]).expect("empty"),
        JointFeasibility::DefinitelyFeasible
    );

    // slot_domain_restriction: single-slot, negative weight, multi-slot (None), disjoint (None).
    let r_pos = x
        .slot_domain_restriction(Interval::new(7, 10).expect("7..10"))
        .expect("single-slot restriction");
    assert_eq!(
        r_pos,
        SlotRestriction {
            slot: 0,
            lo_num: 2,
            hi_num: 5,
            den: 5,
        }
    );
    let neg_x = x.neg(); // [-10, 0] with coeff2[0] = -10
    let r_neg = neg_x
        .slot_domain_restriction(Interval::new(-10, -7).expect("-10..-7"))
        .expect("neg single-slot");
    assert_eq!(
        r_neg,
        SlotRestriction {
            slot: 0,
            lo_num: 2,
            hi_num: 5,
            den: 5,
        }
    );
    assert_eq!(
        x.slot_domain_restriction(Interval::new(20, 30).expect("disjoint")),
        None
    );
    let multi = x.add(&z).expect("multi-slot");
    assert_eq!(
        multi.slot_domain_restriction(Interval::new(0, 10).expect("0..10")),
        None
    );
    let pt = ctx.constant(5).expect("point");
    assert_eq!(
        pt.slot_domain_restriction(Interval::new(0, 10).expect("0..10")),
        None
    );
}

#[test]
fn forged_reports_normalize_safely_across_all_interval_consumers() {
    let forged_cases: &[(i64, i64, i64, i64)] = &[
        (0, -3, -3, 0),
        (3, 0, 0, 3),
        (5, -5, -5, 5),
        (-1, 0, -1, 0),
        (0, 0, 0, 0),
        (i64::MIN, i64::MAX, -MAX_TICK, MAX_TICK),
        (i64::MAX, i64::MIN, -MAX_TICK, MAX_TICK),
    ];

    let valid = Interval::new(1, 5).expect("1..5");
    let chain = CalibrationChain::<2>::try_from_slice(&[
        CalibrationStage::GainRational { num: 3, den: 4 },
        CalibrationStage::OffsetTicks(2),
    ])
    .expect("chain");

    for &(raw_lo, raw_hi, exp_lo, exp_hi) in forged_cases {
        let from_rep = Interval::from(ReportN::<8> {
            lo: raw_lo,
            hi: raw_hi,
            mid2: 0,
            coeff2: [0; 8],
        });
        let from_cond = Interval::from(CondensedReport::<8> {
            lo: raw_lo,
            hi: raw_hi,
            mid2: 0,
            coeff2: [0; 8],
            err2: 0,
        });

        for iv in [from_rep, from_cond] {
            assert!(
                -MAX_TICK <= iv.lo() && iv.lo() <= iv.hi() && iv.hi() <= MAX_TICK,
                "normalized interval out of invariant: {iv:?}"
            );
            assert_eq!((iv.lo(), iv.hi()), (exp_lo, exp_hi));

            // Query and set methods.
            let _ = iv.width();
            let _ = iv.contains(0);
            let _ = iv.contains_interval(valid);
            let _ = iv.intersect(valid);
            let _ = iv.hull(valid);

            // Arithmetic methods, including zero-containing forged divisors.
            let _ = iv.add(valid);
            let _ = iv.sub(valid);
            let _ = iv.scale(2);
            let _ = iv.scale(-2);
            let _ = iv.mul(valid);
            let _ = iv.square();
            let _ = iv.scale_rational(3, 4);
            let _ = iv.scale_rational(3, -4);
            assert_eq!(valid.div(iv).err(), Some(Error::DivisionByZero));
            assert_eq!(valid.scaled_div(iv, 10).err(), Some(Error::DivisionByZero));
            assert_eq!(valid.scaled_div(iv, 0).err(), Some(Error::DivisionByZero));
            let _ = iv.div(valid);
            let _ = iv.scaled_div(valid, 10);

            // CalibrationChain::apply_interval.
            let _ = chain.apply_interval(iv);

            // FormN, CondensedForm, margin, tightening, restriction, joint, observe, audit, ratio.
            let ctx = Context::new();
            let form = ctx.observe(1, 4).expect("form");
            let form2 = ctx.observe(2, 6).expect("form2");
            let cond = form.into_condensed().square().expect("cond sq");

            let _ = form.check_within(iv);
            let _ = cond.check_within(iv);

            let tb_f = form.tighten_with(iv);
            let _ = tb_f.is_consistent();
            let _ = tb_f.width_saved_vs_reference();
            let _ = tb_f.width_saved_vs_affine();
            let _ = tb_f.tightening_ratio_ppm();

            let tb_c = cond.tighten_with(iv);
            let _ = tb_c.is_consistent();
            let _ = tb_c.width_saved_vs_reference();
            let _ = tb_c.width_saved_vs_affine();
            let _ = tb_c.tightening_ratio_ppm();

            let _ = form.slot_domain_restriction(iv);
            let _ = check_joint_bounds(&[(form, iv), (form2, valid)]);

            let obs = ctx
                .observe_interval(iv)
                .expect("normalized interval must observe without error");
            let _ = chain.audit_with_spec(form, iv);
            let z = ctx.constant(0).expect("zero");
            let _ = RatioReading::compute(&form, &obs, &z, 100);
        }
    }
}
