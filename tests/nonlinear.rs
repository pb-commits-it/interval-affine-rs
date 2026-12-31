#![forbid(unsafe_code)]

use interval_affine_rs::{CondensedForm, Context, ContextN, Error, MAX_TICK};

#[test]
fn scale_rational_truncating_regression_and_negative_denominators() {
    let ctx = Context::new();
    let x = ctx.observe(0, 1).expect("observe [0, 1]");
    let scaled = x.scale_rational(3, 4).expect("scale_rational(3, 4)");
    let rep = scaled.report();
    assert_eq!((rep.lo, rep.hi), (0, 1));
    assert_eq!(rep.mid2, 1);
    assert_eq!(rep.coeff2[0], 0);
    assert_eq!(rep.coeff2[1], 1);

    // Exact match with scale(k) consuming 0 slots when den == 1 or den == -1.
    let used_before = ctx.used_slots();
    let exact_pos = x.scale_rational(7, 1).expect("den == 1");
    let exact_neg = x.scale_rational(7, -1).expect("den == -1");
    assert_eq!(ctx.used_slots(), used_before);
    assert_eq!(exact_pos.report(), x.scale(7).expect("scale(7)").report());
    assert_eq!(exact_neg.report(), x.scale(-7).expect("scale(-7)").report());

    // Single-slot scale_rational matches exact outward interval bounds across swept (num, den).
    for &(lo, hi) in &[(-5i64, -1i64), (-3, 4), (0, 1), (2, 7)] {
        for num in -6i64..=6 {
            for den in [-5i64, -4, -3, -2, -1, 1, 2, 3, 4, 5] {
                let sweep_ctx = ContextN::<4>::new();
                let f = sweep_ctx.observe(lo, hi).expect("observe");
                let r = f.scale_rational(num, den).expect("scale_rational").report();
                let d = i128::from(den).abs();
                let n = if den < 0 {
                    -i128::from(num)
                } else {
                    i128::from(num)
                };
                let p0 = n * i128::from(lo);
                let p1 = n * i128::from(hi);
                let (pmin, pmax) = if p0 <= p1 { (p0, p1) } else { (p1, p0) };
                let exp_lo = pmin.div_euclid(d) as i64;
                let exp_hi = -((-pmax).div_euclid(d)) as i64;
                assert_eq!(
                    (r.lo, r.hi),
                    (exp_lo, exp_hi),
                    "mismatch for [{lo}, {hi}] * ({num}/{den})"
                );
            }
        }
    }
}

#[test]
fn mul_square_tightness_correlation_and_interior_critical_points() {
    let ctx = ContextN::<8>::new();

    // Critical point x = 0 inside [-3, 5] must be enclosed by square.
    let x = ctx.observe(-3, 5).expect("x");
    let x_sq = x.square().expect("x^2");
    let sq_rep = x_sq.report();
    assert!(sq_rep.lo <= 0 && sq_rep.hi >= 25);

    // Check interior + corner soundness for square([-3, 5]) at e in {-1, -0.5, 0, 0.5, 1} and x=0.
    for e_num in [-2i128, -1, 0, 1, 2] {
        // x(e) = 1 + 4 * (e_num / 2) = 1 + 2 * e_num
        let val = 1 + 2 * e_num;
        let sq = val * val;
        assert!(i128::from(sq_rep.lo) <= sq && sq <= i128::from(sq_rep.hi));
    }

    // square(y) is never wider than mul(y, y) and strictly tighter on correlated multi-slot forms.
    let s0 = ctx.observe(0, 4).expect("s0");
    let s1 = ctx.observe(0, 6).expect("s1");
    let sum = s0.add(&s1).expect("s0 + s1");
    let via_sq = sum.square().expect("sum.square()").report();
    let via_mul = sum.mul(&sum).expect("sum.mul(&sum)").report();
    assert!(via_sq.width() < via_mul.width());
    assert!(via_sq.lo >= via_mul.lo && via_sq.hi <= via_mul.hi);

    // mul(x, point(k)) matches scale(k) bit-for-bit and consumes zero slots.
    let pt = ctx.constant(-7).expect("pt -7");
    let used = ctx.used_slots();
    let mul_pt = sum.mul(&pt).expect("sum * -7");
    assert_eq!(ctx.used_slots(), used);
    assert_eq!(
        mul_pt.report(),
        sum.scale(-7).expect("sum.scale(-7)").report()
    );

    // Fresh-slot correlation preservation: p - p == 0.
    let p = s0.mul(&s1).expect("s0 * s1");
    let diff = p.sub(&p).expect("p - p").report();
    assert_eq!((diff.lo, diff.hi), (0, 0));
    assert_eq!(diff.coeff2, [0; 8]);
}

#[test]
fn scaled_affine_div_correlation_negative_divisors_and_zero_rejection() {
    let ctx = ContextN::<16>::new();
    let x = ctx.observe(100, 104).expect("x in [100, 104]");
    let ratio = x
        .scaled_affine_div(&x, 1000)
        .expect("1000 * x / x")
        .report();
    assert_eq!((ratio.lo, ratio.hi), (999, 1001));
    assert_eq!(ratio.width(), 2);

    // Negative divisor sign normalization: 1000 * (-x) / (-x) == [999, 1001], and 1000 * x / (-x) == [-1001, -999].
    let neg_x = ctx.observe(-104, -100).expect("neg_x in [-104, -100]");
    let pos_ratio = neg_x
        .scaled_affine_div(&neg_x, 1000)
        .expect("neg / neg")
        .report();
    assert_eq!((pos_ratio.lo, pos_ratio.hi), (999, 1001));

    let neg_ratio = x
        .scaled_affine_div(&x.neg(), 1000)
        .expect("x / (-x)")
        .report();
    assert_eq!((neg_ratio.lo, neg_ratio.hi), (-1001, -999));

    // Distinct negative divisor encloses exact endpoints.
    let num = ctx.observe(10, 14).expect("num");
    let den = ctx.observe(-5, -2).expect("den");
    let div_rep = num
        .scaled_affine_div(&den, 10)
        .expect("10 * [10,14] / [-5,-2]")
        .report();
    // Exact range is [-70, -20].
    assert!(div_rep.lo <= -70 && div_rep.hi >= -20);

    // Constant divisor delegates to scale_rational (exact match on identical fresh contexts,
    // and zero slots when division is exact).
    let ctx_div = ContextN::<4>::new();
    let ctx_sr = ContextN::<4>::new();
    let n_div = ctx_div.observe(10, 14).expect("n_div");
    let n_sr = ctx_sr.observe(10, 14).expect("n_sr");
    let c_div = ctx_div.constant(-4).expect("const -4");
    assert_eq!(
        n_div.affine_div(&c_div).expect("n_div / -4").report(),
        n_sr.scale_rational(1, -4).expect("scale_rational").report()
    );
    let exact_den = ctx_div.constant(-2).expect("const -2");
    let used_exact = ctx_div.used_slots();
    let exact_q = n_div.affine_div(&exact_den).expect("exact / -2");
    assert_eq!(ctx_div.used_slots(), used_exact);
    assert_eq!((exact_q.report().lo, exact_q.report().hi), (-7, -5));

    // Zero scale with non-zero divisor returns exact zero form consuming zero slots.
    let used_before = ctx.used_slots();
    let zero_scaled = num.scaled_affine_div(&den, 0).expect("scale == 0");
    assert_eq!(ctx.used_slots(), used_before);
    assert_eq!((zero_scaled.report().lo, zero_scaled.report().hi), (0, 0));

    // DivisionByZero for every zero-containing divisor, even when scale == 0 or numerator == 0.
    let zero_num = ctx.constant(0).expect("zero");
    for &(lo, hi) in &[(-5i64, 5i64), (0, 5), (-5, 0), (0, 0)] {
        let d_ctx = ContextN::<4>::new();
        let d = d_ctx.observe(lo, hi).expect("d");
        let n = d_ctx.constant(0).expect("n");
        assert_eq!(
            n.scaled_affine_div(&d, 0).err(),
            Some(Error::DivisionByZero)
        );
        assert_eq!(n.affine_div(&d).err(), Some(Error::DivisionByZero));
    }
    let _ = zero_num;
}

#[test]
fn nonlinear_error_precedence_extrema_and_slot_atomicity() {
    let ctx_a = ContextN::<2>::new();
    let ctx_b = ContextN::<2>::new();
    let a0 = ctx_a.observe(10, 20).expect("a0");
    let a1 = ctx_a.observe(-5, 5).expect("a1 straddles zero");
    let b0 = ctx_b.observe(0, 0).expect("b0");
    assert_eq!(ctx_a.used_slots(), 2);

    // 1. ContextMismatch beats ScaleRange, DivisionByZero, Overflow, Exhausted.
    assert_eq!(
        a0.scaled_affine_div(&b0, i64::MIN).err(),
        Some(Error::ContextMismatch)
    );
    assert_eq!(a0.mul(&b0).err(), Some(Error::ContextMismatch));

    // 2. ScaleRange beats DivisionByZero, Overflow, Exhausted (panic-free on i64 extrema).
    for &bad in &[i64::MIN, i64::MAX, -MAX_TICK - 1, MAX_TICK + 1] {
        assert_eq!(
            a0.scaled_affine_div(&a1, bad).err(),
            Some(Error::ScaleRange)
        );
        assert_eq!(a0.scale_rational(bad, 2).err(), Some(Error::ScaleRange));
        assert_eq!(a0.scale_rational(2, bad).err(), Some(Error::ScaleRange));
    }

    // 3. DivisionByZero in scale_rational when den == 0 (even with extreme num).
    assert_eq!(
        a0.scale_rational(i64::MIN, 0).err(),
        Some(Error::DivisionByZero)
    );
    assert_eq!(a0.scale_rational(1, 0).err(), Some(Error::DivisionByZero));

    // 4. DivisionByZero beats Exhausted in scaled_affine_div.
    assert_eq!(
        a0.scaled_affine_div(&a1, 10).err(),
        Some(Error::DivisionByZero)
    );

    // 5. Overflow beats Exhausted.
    let full_ctx = ContextN::<1>::new();
    let huge = full_ctx.observe(100_000, 200_000).expect("huge");
    assert_eq!(full_ctx.used_slots(), 1);
    assert_eq!(huge.square().err(), Some(Error::Overflow));
    assert_eq!(huge.mul(&huge).err(), Some(Error::Overflow));
    assert_eq!(full_ctx.used_slots(), 1);

    // 6. Exhausted leaves used_slots unchanged.
    let small_ctx = ContextN::<1>::new();
    let s = small_ctx.observe(1, 4).expect("s");
    assert_eq!(small_ctx.used_slots(), 1);
    assert_eq!(s.square().err(), Some(Error::Exhausted));
    assert_eq!(s.scale_rational(3, 4).err(), Some(Error::Exhausted));
    assert_eq!(small_ctx.used_slots(), 1);
    assert_eq!((s.report().lo, s.report().hi), (1, 4));
}

#[test]
fn condensed_form_long_nonlinear_chain_sub_soundness_and_roundtrip() {
    // Fill all 8 slots of an 8-slot context, then run a 20-step nonlinear chain with zero Exhausted errors.
    let ctx = Context::new();
    let mut inputs = [ctx.constant(0).expect("zero"); 8];
    for (idx, dst) in inputs.iter_mut().enumerate() {
        *dst = ctx
            .observe(10 + idx as i64, 12 + idx as i64)
            .expect("fill slot");
    }
    assert_eq!(ctx.used_slots(), 8);
    assert_eq!(ctx.remaining_slots(), 0);

    let mut acc: CondensedForm<'_, 8> = inputs[0].into_condensed();
    for step in 0..20usize {
        let rhs = inputs[step % 8].into_condensed();
        let prod = acc.mul(&rhs).expect("condensed mul");
        let scaled = prod
            .scale_rational(1, 12)
            .expect("condensed scale_rational");
        acc = scaled
            .add(&inputs[(step + 1) % 8].into_condensed())
            .expect("condensed add")
            .scale_rational(1, 2)
            .expect("condensed halve");
    }
    let final_rep = acc.report();
    assert!(final_rep.lo <= final_rep.hi);
    assert!(final_rep.err2 > 0);
    assert_eq!(ctx.used_slots(), 8);

    // try_into_form fails with Exhausted when err2 > 0 and context is full, leaving ctx untouched.
    assert_eq!(acc.try_into_form().err(), Some(Error::Exhausted));
    assert_eq!(ctx.used_slots(), 8);

    // try_into_form with err2 == 0 succeeds even when context is full.
    let exact_cond = inputs[0].into_condensed();
    let roundtrip = exact_cond
        .try_into_form()
        .expect("zero-err2 condensed form promotes with 0 slots");
    assert_eq!(roundtrip.report(), inputs[0].report());
    assert_eq!(ctx.used_slots(), 8);

    // CondensedForm::sub MUST add anonymous err2 (never cancel!), preserving soundness.
    let c2 = ContextN::<4>::new();
    let x = c2.observe(1, 4).expect("x").into_condensed();
    let y = c2.observe(1, 4).expect("y").into_condensed();
    let sx = x.square().expect("x^2");
    let sy = y.square().expect("y^2");
    assert!(sx.report().err2 > 0);
    assert!(sy.report().err2 > 0);
    let diff_same = sx.sub(&sx).expect("sx - sx");
    // Shared coeff2 cancels, while unshared anonymous err2 doubles (never drops to 0).
    assert_eq!(diff_same.report().err2, sx.report().err2 * 2);
    assert_eq!(diff_same.report().coeff2, [0; 4]);
    let diff_distinct = sx.sub(&sy).expect("sx - sy").report();
    assert_eq!(diff_distinct.err2, sx.report().err2 + sy.report().err2);
    // Exact range of x^2 - y^2 for x,y in [1, 4] is [-15, 15].
    assert!(diff_distinct.lo <= -15 && diff_distinct.hi >= 15);

    // CondensedForm with err2 > 0 promotes into a fresh slot when capacity remains.
    let used_c2 = c2.used_slots();
    let promoted = sx.try_into_form().expect("promote sx");
    assert_eq!(c2.used_slots(), used_c2 + 1);
    assert_eq!(promoted.report().lo, sx.report().lo);
    assert_eq!(promoted.report().hi, sx.report().hi);

    // CondensedForm scale_rational & square with pure anonymous error (m=0, r=0, err2>0).
    let pure_err = diff_same;
    let pe_rep = pure_err.report();
    assert!(pe_rep.lo < 0 && pe_rep.hi > 0);
    let pe_scaled = pure_err
        .scale_rational(3, 2)
        .expect("pure_err * 3/2")
        .report();
    assert!(pe_scaled.lo <= (pe_rep.lo * 3).div_euclid(2));
    assert!(pe_scaled.hi >= -((-pe_rep.hi * 3).div_euclid(2)));
    let pe_sq = pure_err.square().expect("pure_err^2").report();
    assert!(pe_sq.lo <= 0 && pe_sq.hi >= pe_rep.hi * pe_rep.hi);

    // Direct negative-gain scaling on a CondensedForm with err2 > 0 must succeed with exact outward bounds.
    let sx_rep = sx.report();
    assert!(sx_rep.err2 > 0);
    let neg_scaled = sx
        .scale(-2)
        .expect("negative integer gain on CondensedForm with err2 > 0 must succeed");
    let ns_rep = neg_scaled.report();
    assert_eq!(ns_rep.err2, sx_rep.err2 * 2);
    assert_eq!(ns_rep.lo, -2 * sx_rep.hi);
    assert_eq!(ns_rep.hi, -2 * sx_rep.lo);
    for v in 1i64..=4 {
        let exact = -2 * v * v;
        assert!(ns_rep.lo <= exact && exact <= ns_rep.hi);
    }
}
