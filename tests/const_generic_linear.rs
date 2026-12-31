#![forbid(unsafe_code)]

use core::mem::size_of;

use interval_affine_rs::{
    Context, ContextN, Error, Form, FormN, Report, ReportN, SensitivityEntry, DEFAULT_SLOTS,
    MAX_TICK,
};

fn exercise_capacity<const N: usize>() {
    let ctx = ContextN::<N>::new();
    assert_eq!(ctx.capacity(), N);
    assert_eq!(ctx.used_slots(), 0);
    assert_eq!(ctx.remaining_slots(), N);
    assert!(size_of::<ContextN<N>>() >= size_of::<usize>());

    // Constant observations consume zero slots even when N == 0.
    let c0 = ctx.constant(42).expect("constant at empty context");
    assert_eq!(ctx.used_slots(), 0);
    assert_eq!(ctx.remaining_slots(), N);
    assert_eq!(c0.report().lo, 42);
    assert_eq!(c0.report().hi, 42);
    assert_eq!(c0.report().width(), 0);
    assert_eq!(c0.report().radius2(), 0);

    for slot in 0..N {
        let f = ctx.observe(-2, 4).expect("observe within capacity");
        assert_eq!(ctx.used_slots(), slot + 1);
        assert_eq!(ctx.remaining_slots(), N - slot - 1);
        let rep = f.report();
        assert_eq!((rep.lo, rep.hi, rep.mid2), (-2, 4, 2));
        assert_eq!(rep.coeff2[slot], 6);
        assert_eq!(rep.active_slot_count(), 1);
        assert_eq!(
            rep.dominant_slot(),
            Some(SensitivityEntry {
                slot,
                coeff2: 6,
                abs_coeff2: 6,
                share_ppm: 1_000_000,
            })
        );
    }

    // Next nonpoint fails with Exhausted without altering slot counters.
    assert_eq!(ctx.observe(0, 1).err(), Some(Error::Exhausted));
    assert_eq!(ctx.used_slots(), N);
    assert_eq!(ctx.remaining_slots(), 0);

    // Points still succeed at full capacity.
    let c1 = ctx
        .constant(-MAX_TICK)
        .expect("constant succeeds at capacity");
    assert_eq!(c1.report().lo, -MAX_TICK);
    assert_eq!(c1.report().hi, -MAX_TICK);
    assert_eq!(ctx.used_slots(), N);

    // Out-of-range constant fails with InputRange.
    assert_eq!(ctx.constant(MAX_TICK + 1).err(), Some(Error::InputRange));
    assert_eq!(ctx.constant(i64::MIN).err(), Some(Error::InputRange));
    assert_eq!(ctx.constant(i64::MAX).err(), Some(Error::InputRange));
}

#[test]
fn const_generic_capacity_matrix() {
    assert_eq!(DEFAULT_SLOTS, 8);
    assert_eq!(MAX_TICK, 1_000_000_000);
    assert_eq!(size_of::<ContextN<0>>(), size_of::<usize>());
    assert_eq!(size_of::<Context>(), size_of::<ContextN<8>>());

    exercise_capacity::<0>();
    exercise_capacity::<1>();
    exercise_capacity::<4>();
    exercise_capacity::<8>();
    exercise_capacity::<16>();
    exercise_capacity::<32>();
    exercise_capacity::<64>();
    exercise_capacity::<256>();
}

#[test]
fn default_aliases_match_contextn_8() {
    let ctx: Context = ContextN::<8>::default();
    let f: Form<'_> = ctx.observe(10, 20).expect("observe alias");
    let g: FormN<'_, 8> = f.shift(-5).expect("shift alias");
    let rep: Report = g.report();
    let rep_n: ReportN<8> = ReportN {
        lo: 5,
        hi: 15,
        mid2: 20,
        coeff2: [10, 0, 0, 0, 0, 0, 0, 0],
    };
    assert_eq!(rep, rep_n);
}

#[test]
fn linear_comb_cancels_intermediate_overflow_and_matches_corners() {
    let ctx = ContextN::<4>::new();
    let wide = ctx.observe(-MAX_TICK, MAX_TICK).expect("wide");

    // Partial sum wide + wide overflows MAX_TICK, but wide + wide - wide cancels cleanly.
    let combined = ctx
        .linear_comb(&[(wide, 1), (wide, 1), (wide, -1)])
        .expect("intermediate overflow must cancel in i128");
    assert_eq!(combined.report(), wide.report());

    // Large gains cancelling completely to zero.
    let zeroed = ctx
        .linear_comb(&[(wide, MAX_TICK), (wide, -MAX_TICK)])
        .expect("large gains cancel cleanly");
    assert_eq!(zeroed.report().lo, 0);
    assert_eq!(zeroed.report().hi, 0);
    assert_eq!(zeroed.report().coeff2, [0; 4]);

    // Empty linear combination yields the zero form owned by ctx.
    let empty = ctx.linear_comb(&[]).expect("empty linear_comb");
    assert_eq!(empty.report().lo, 0);
    assert_eq!(empty.report().hi, 0);
    assert_eq!(
        empty.add(&wide).expect("owned by ctx").report(),
        wide.report()
    );

    // Independent corner enumeration oracle for a 4-slot dot product.
    let ctx4 = ContextN::<4>::new();
    let intervals = [(-5i64, 9i64), (2, 11), (-13, -4), (0, 7)];
    let gains = [3i64, -7, 5, -2];
    let forms = [
        ctx4.observe(intervals[0].0, intervals[0].1).expect("f0"),
        ctx4.observe(intervals[1].0, intervals[1].1).expect("f1"),
        ctx4.observe(intervals[2].0, intervals[2].1).expect("f2"),
        ctx4.observe(intervals[3].0, intervals[3].1).expect("f3"),
    ];
    let dot = ctx4
        .linear_comb(&[
            (forms[0], gains[0]),
            (forms[1], gains[1]),
            (forms[2], gains[2]),
            (forms[3], gains[3]),
        ])
        .expect("dot product")
        .report();

    let mut min_val = i128::MAX;
    let mut max_val = i128::MIN;
    for mask in 0u8..16u8 {
        let mut sum = 0i128;
        for j in 0..4 {
            let v = if ((mask >> j) & 1) == 0 {
                intervals[j].0
            } else {
                intervals[j].1
            };
            sum += i128::from(gains[j]) * i128::from(v);
        }
        min_val = min_val.min(sum);
        max_val = max_val.max(sum);
    }
    assert_eq!(i128::from(dot.lo), min_val);
    assert_eq!(i128::from(dot.hi), max_val);
}

#[test]
fn linear_comb_error_precedence_and_extrema_no_panic() {
    let ctx_a = ContextN::<4>::new();
    let ctx_b = ContextN::<4>::new();
    let a = ctx_a.observe(-MAX_TICK, MAX_TICK).expect("a");
    let b = ctx_b.observe(1, 2).expect("b");

    // ContextMismatch beats ScaleRange even when gain is i64::MIN / i64::MAX.
    assert_eq!(
        ctx_a.linear_comb(&[(a, i64::MIN), (b, 1)]).err(),
        Some(Error::ContextMismatch)
    );
    assert_eq!(
        ctx_a.linear_comb(&[(b, i64::MAX)]).err(),
        Some(Error::ContextMismatch)
    );

    // ScaleRange beats Overflow and handles i64 extrema without panicking.
    for &bad_gain in &[i64::MIN, i64::MAX, -MAX_TICK - 1, MAX_TICK + 1] {
        assert_eq!(
            ctx_a.linear_comb(&[(a, 2), (a, bad_gain)]).err(),
            Some(Error::ScaleRange)
        );
    }

    // Overflow when final result exceeds tick cap.
    assert_eq!(ctx_a.linear_comb(&[(a, 2)]).err(), Some(Error::Overflow));
}

#[test]
fn neg_and_shift_semantics_and_boundaries() {
    let ctx = ContextN::<4>::new();
    let x = ctx.observe(-7, 13).expect("x");
    let neg_x = x.neg();
    let rep = neg_x.report();
    assert_eq!((rep.lo, rep.hi, rep.mid2), (-13, 7, -6));
    assert_eq!(rep.coeff2, [-20, 0, 0, 0]);
    assert_eq!(x.add(&neg_x).expect("x + (-x)").report().lo, 0);
    assert_eq!(x.add(&neg_x).expect("x + (-x)").report().hi, 0);

    // Negation of full-range form is infallible.
    let wide = ctx.observe(-MAX_TICK, MAX_TICK).expect("wide");
    assert_eq!(wide.neg().report().lo, -MAX_TICK);
    assert_eq!(wide.neg().report().hi, MAX_TICK);
    assert_eq!(wide.neg().report().coeff2[1], -2 * MAX_TICK);

    // Shift preserves noise weights and consumes zero slots.
    let used_before = ctx.used_slots();
    let shifted = x.shift(100).expect("shift +100");
    assert_eq!(ctx.used_slots(), used_before);
    assert_eq!((shifted.report().lo, shifted.report().hi), (93, 113));
    assert_eq!(shifted.report().coeff2, x.report().coeff2);

    // Shift error precedence: InputRange before Overflow, panic-free on i64 extrema.
    for &bad_delta in &[i64::MIN, i64::MAX, -MAX_TICK - 1, MAX_TICK + 1] {
        assert_eq!(wide.shift(bad_delta).err(), Some(Error::InputRange));
    }
    assert_eq!(wide.shift(1).err(), Some(Error::Overflow));
    assert_eq!(wide.shift(-1).err(), Some(Error::Overflow));
    assert_eq!(wide.shift(0).expect("shift 0").report(), wide.report());
}

#[test]
fn sensitivity_breakdown_ordering_tie_break_and_zero_form() {
    let ctx = ContextN::<8>::new();
    let s0 = ctx.observe(0, 3).expect("s0"); // weight 3
    let s1 = ctx.observe(0, 10).expect("s1"); // weight 10
    let s2 = ctx.observe(0, 5).expect("s2"); // weight 5
    let s3 = ctx.observe(0, 10).expect("s3"); // weight 10 (ties s1)
    let s4 = ctx.observe(0, 2).expect("s4"); // weight 2

    // Combine with mixed signs: coeff2 = [3, -10, 5, 10, -2, 0, 0, 0], radius2 = 30.
    let expr = ctx
        .linear_comb(&[(s0, 1), (s1, -1), (s2, 1), (s3, 1), (s4, -1)])
        .expect("expr");
    let rep = expr.report();
    assert_eq!(rep.radius2(), 30);
    assert_eq!(rep.width(), 30);
    assert_eq!(rep.active_slot_count(), 5);

    let (entries, count) = rep.sensitivity_breakdown();
    assert_eq!(count, 5);
    assert_eq!(
        &entries[..count],
        &[
            SensitivityEntry {
                slot: 1,
                coeff2: -10,
                abs_coeff2: 10,
                share_ppm: 333_333,
            },
            SensitivityEntry {
                slot: 3,
                coeff2: 10,
                abs_coeff2: 10,
                share_ppm: 333_333,
            },
            SensitivityEntry {
                slot: 2,
                coeff2: 5,
                abs_coeff2: 5,
                share_ppm: 166_666,
            },
            SensitivityEntry {
                slot: 0,
                coeff2: 3,
                abs_coeff2: 3,
                share_ppm: 100_000,
            },
            SensitivityEntry {
                slot: 4,
                coeff2: -2,
                abs_coeff2: 2,
                share_ppm: 66_666,
            },
        ]
    );
    assert_eq!(rep.dominant_slot(), Some(entries[0]));

    // Zero form has zero active slots and no dominant slot.
    let zero = ctx.constant(0).expect("zero").report();
    assert_eq!(zero.radius2(), 0);
    assert_eq!(zero.width(), 0);
    assert_eq!(zero.active_slot_count(), 0);
    assert_eq!(zero.dominant_slot(), None);
    let (_, zero_count) = zero.sensitivity_breakdown();
    assert_eq!(zero_count, 0);
}

#[test]
fn exhausted_display_covers_fixed_capacity() {
    let text = format!("{}", Error::Exhausted);
    assert_eq!(text, "fixed slot or stage capacity is exhausted");
}
