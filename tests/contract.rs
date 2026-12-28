mod support;

use std::collections::BTreeMap;
use std::fs;
use std::path::PathBuf;

use interval_affine_rs::{Context, Error, Form, Report};
use support::{
    parse_fixtures_json, parse_json_strict, sha256_hex, ExprId, FixtureExpected, FixtureOp,
    FixtureOwner, Oracle, OracleError, PlainInterval, EXPECTED_FIXTURES_LEN,
    EXPECTED_FIXTURES_SHA256, SLOT_COUNT, TICK_CAP,
};

fn assert_form_err(res: Result<Form<'_>, Error>, expected: Error, context: &str) {
    match res {
        Ok(form) => panic!(
            "{context}: expected Err({expected:?}), got Ok({:?})",
            form.report()
        ),
        Err(actual) => assert_eq!(actual, expected, "{context}: error variant mismatch"),
    }
}

fn expect_form_ok<'ctx>(res: Result<Form<'ctx>, Error>, context: &str) -> Form<'ctx> {
    match res {
        Ok(form) => form,
        Err(err) => panic!("{context}: expected Ok, got Err({err:?})"),
    }
}

#[test]
fn shared_gap() {
    // Deliberately omits `z - alias` (R1 FU2) and asserts gap `(lo, hi)` before
    // weights so the diagnostic red revision fails cleanly on gap bounds
    // (`(1, 7)` observed vs `(4, 4)` expected).
    let ctx = Context::new();
    let mut oracle = Oracle::new();
    let o_owner = oracle.new_owner();

    let z = expect_form_ok(ctx.observe(1, 4), "shared_gap observe z");
    let o_z = oracle.observe(o_owner, 1, 4).expect("oracle z");
    let alias = z;
    let o_alias = oracle.copy(o_z.id);

    let r = expect_form_ok(ctx.observe(105, 105), "shared_gap observe r");
    let o_r = oracle.observe(o_owner, 105, 105).expect("oracle r");
    let s = expect_form_ok(ctx.observe(101, 101), "shared_gap observe s");
    let o_s = oracle.observe(o_owner, 101, 101).expect("oracle s");

    let a = expect_form_ok(r.sub(&z), "shared_gap a = r - z");
    let o_a = oracle.sub(o_r.id, o_z.id).expect("oracle a");
    assert_eq!(
        a.report(),
        Report {
            lo: 101,
            hi: 104,
            mid2: 205,
            coeff2: [-3, 0, 0, 0, 0, 0, 0, 0],
        },
        "shared_gap individual reading a"
    );
    assert_eq!(a.report(), o_a.report, "shared_gap a vs oracle");

    let b = expect_form_ok(s.sub(&alias), "shared_gap b = s - alias");
    let o_b = oracle.sub(o_s.id, o_alias.id).expect("oracle b");
    assert_eq!(
        b.report(),
        Report {
            lo: 97,
            hi: 100,
            mid2: 197,
            coeff2: [-3, 0, 0, 0, 0, 0, 0, 0],
        },
        "shared_gap individual reading b"
    );
    assert_eq!(b.report(), o_b.report, "shared_gap b vs oracle");

    let gap = expect_form_ok(a.sub(&b), "shared_gap gap = a - b");
    let o_gap = oracle.sub(o_a.id, o_b.id).expect("oracle gap");
    let gap_rep = gap.report();

    assert_eq!(o_gap.corners, vec![4, 4], "shared_gap oracle corners");
    assert_eq!(
        (gap_rep.lo, gap_rep.hi),
        (4, 4),
        "shared_gap public gap bounds mismatch (oracle={:?}, observed={gap_rep:?})",
        o_gap.report
    );
    assert_eq!(
        (gap_rep.lo, gap_rep.hi),
        (o_gap.report.lo, o_gap.report.hi),
        "shared_gap bounds vs oracle"
    );
    assert_eq!(gap_rep.mid2, 8, "shared_gap gap mid2");
    assert_eq!(gap_rep.coeff2, [0; SLOT_COUNT], "shared_gap gap weights");
    assert_eq!(gap_rep, o_gap.report, "shared_gap full report vs oracle");
}

#[test]
fn fresh_gap() {
    let ctx = Context::new();
    let mut oracle = Oracle::new();
    let o_owner = oracle.new_owner();

    let z = expect_form_ok(ctx.observe(1, 4), "fresh_gap observe z");
    let o_z = oracle.observe(o_owner, 1, 4).expect("oracle z");
    let w = expect_form_ok(ctx.observe(1, 4), "fresh_gap observe w");
    let o_w = oracle.observe(o_owner, 1, 4).expect("oracle w");

    let r = expect_form_ok(ctx.observe(105, 105), "fresh_gap observe r");
    let o_r = oracle.observe(o_owner, 105, 105).expect("oracle r");
    let s = expect_form_ok(ctx.observe(101, 101), "fresh_gap observe s");
    let o_s = oracle.observe(o_owner, 101, 101).expect("oracle s");

    let a = expect_form_ok(r.sub(&z), "fresh_gap a = r - z");
    let o_a = oracle.sub(o_r.id, o_z.id).expect("oracle a");
    assert_eq!(
        a.report(),
        Report {
            lo: 101,
            hi: 104,
            mid2: 205,
            coeff2: [-3, 0, 0, 0, 0, 0, 0, 0],
        },
        "fresh_gap individual reading a"
    );
    assert_eq!(a.report(), o_a.report, "fresh_gap a vs oracle");

    let b = expect_form_ok(s.sub(&w), "fresh_gap b = s - w");
    let o_b = oracle.sub(o_s.id, o_w.id).expect("oracle b");
    assert_eq!(
        b.report(),
        Report {
            lo: 97,
            hi: 100,
            mid2: 197,
            coeff2: [0, -3, 0, 0, 0, 0, 0, 0],
        },
        "fresh_gap individual reading b"
    );
    assert_eq!(b.report(), o_b.report, "fresh_gap b vs oracle");

    let gap = expect_form_ok(a.sub(&b), "fresh_gap gap = a - b");
    let o_gap = oracle.sub(o_a.id, o_b.id).expect("oracle gap");
    let gap_rep = gap.report();

    assert_eq!(
        o_gap.corners,
        vec![4, 7, 1, 4],
        "fresh_gap oracle corners on (z,w)=(1,1),(1,4),(4,1),(4,4)"
    );
    assert_eq!(
        (gap_rep.lo, gap_rep.hi),
        (1, 7),
        "fresh_gap public gap bounds"
    );
    assert_eq!(gap_rep.mid2, 8, "fresh_gap gap mid2");
    assert_eq!(
        gap_rep.coeff2,
        [-3, 3, 0, 0, 0, 0, 0, 0],
        "fresh_gap gap weights"
    );
    assert_eq!(gap_rep, o_gap.report, "fresh_gap full report vs oracle");
}

fn verify_strict_parser_rejections() {
    // Sanity-check pure-Rust SHA-256 on the empty input vector.
    assert_eq!(
        sha256_hex(b""),
        "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855"
    );

    // R1 FU3: duplicate JSON keys must be rejected.
    assert!(
        parse_json_strict(r#"{"a": 1, "a": 2}"#).is_err(),
        "strict JSON parser must reject duplicate object keys"
    );
    // Non-integer tokens must be rejected.
    assert!(
        parse_json_strict(r#"{"x": 1.0}"#).is_err(),
        "strict JSON parser must reject float decimal tokens"
    );
    assert!(
        parse_json_strict(r#"{"x": 1e2}"#).is_err(),
        "strict JSON parser must reject exponent tokens"
    );
    assert!(
        parse_json_strict(r#"{"x": -0}"#).is_err(),
        "strict JSON parser must reject negative zero"
    );
    assert!(
        parse_json_strict(r#"{"x": 01}"#).is_err(),
        "strict JSON parser must reject leading zeros"
    );
    assert!(
        parse_json_strict(r#"{} trailing"#).is_err(),
        "strict JSON parser must reject trailing bytes"
    );

    // Wrong format version.
    let bad_format = r#"{
        "format": "interval-affine-plan/2",
        "status": "x",
        "tick": "1 mV",
        "cases": []
    }"#;
    assert!(parse_fixtures_json(bad_format).is_err());

    // Extra root field.
    let extra_field = r#"{
        "format": "interval-affine-plan/1",
        "status": "x",
        "tick": "1 mV",
        "extra": 1,
        "cases": []
    }"#;
    assert!(parse_fixtures_json(extra_field).is_err());

    // Duplicate case ID (R1 FU3).
    let dup_case = r#"{
        "format": "interval-affine-plan/1",
        "status": "x",
        "tick": "1 mV",
        "cases": [
            {"id": "shared", "steps": [], "plain": {}},
            {"id": "shared", "steps": [], "plain": {}}
        ]
    }"#;
    assert!(parse_fixtures_json(dup_case).is_err());

    // Duplicate bound name (R1 FU3).
    let dup_bound = r#"{
        "format": "interval-affine-plan/1",
        "status": "x",
        "tick": "1 mV",
        "cases": [
            {
                "id": "shared",
                "steps": [
                    ["observe", "z", "p", 1, 4, [1, 4, 5, [3]]],
                    ["observe", "z", "p", 1, 4, [1, 4, 5, [0, 3]]]
                ],
                "plain": {}
            }
        ]
    }"#;
    assert!(parse_fixtures_json(dup_bound).is_err());

    // Forward/unknown reference.
    let bad_ref = r#"{
        "format": "interval-affine-plan/1",
        "status": "x",
        "tick": "1 mV",
        "cases": [
            {
                "id": "shared",
                "steps": [
                    ["copy", "alias", "missing", [1, 4, 5, [3]]]
                ],
                "plain": {}
            }
        ]
    }"#;
    assert!(parse_fixtures_json(bad_ref).is_err());
}

#[test]
fn fixtures() {
    verify_strict_parser_rejections();

    let fixture_path = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests")
        .join("data")
        .join("fixtures.json");
    let raw_bytes = fs::read(&fixture_path).expect("read tests/data/fixtures.json");
    assert_eq!(
        raw_bytes.len(),
        EXPECTED_FIXTURES_LEN,
        "tests/data/fixtures.json byte length mismatch"
    );
    assert_eq!(
        sha256_hex(&raw_bytes),
        EXPECTED_FIXTURES_SHA256,
        "tests/data/fixtures.json SHA-256 byte-pin mismatch"
    );

    let text = String::from_utf8(raw_bytes).expect("fixtures.json must be valid UTF-8");
    let fixture_file = parse_fixtures_json(&text).expect("strict fixture parse");
    assert_eq!(fixture_file.cases.len(), 8);
    assert_eq!(fixture_file.total_steps, 79);
    assert_eq!(fixture_file.report_steps, 63);
    assert_eq!(fixture_file.error_steps, 16);

    for case in &fixture_file.cases {
        let ctx_p = Context::new();
        let ctx_q = Context::new();
        let mut oracle = Oracle::new();
        let o_p = oracle.new_owner();
        let o_q = oracle.new_owner();

        let mut forms: BTreeMap<String, Form<'_>> = BTreeMap::new();
        let mut form_snapshots: BTreeMap<String, Report> = BTreeMap::new();
        let mut oracle_ids: BTreeMap<String, ExprId> = BTreeMap::new();
        let mut plain_env: BTreeMap<String, PlainInterval> = BTreeMap::new();

        for (step_idx, step) in case.steps.iter().enumerate() {
            let label = format!("case={} step={}", case.id, step_idx + 1);
            let (lib_res, oracle_res, plain_val) = match &step.op {
                FixtureOp::Observe { owner, lo, hi } => {
                    let (ctx, o_owner) = match owner {
                        FixtureOwner::P => (&ctx_p, o_p),
                        FixtureOwner::Q => (&ctx_q, o_q),
                    };
                    (
                        ctx.observe(*lo, *hi),
                        oracle.observe(o_owner, *lo, *hi),
                        PlainInterval::observe(*lo, *hi),
                    )
                }
                FixtureOp::Copy { src } => {
                    let copied = forms[src];
                    let o_ev = oracle.copy(oracle_ids[src]);
                    (Ok(copied), Ok(o_ev), plain_env[src])
                }
                FixtureOp::Add { lhs, rhs } => (
                    forms[lhs].add(&forms[rhs]),
                    oracle.add(oracle_ids[lhs], oracle_ids[rhs]),
                    plain_env[lhs].add(plain_env[rhs]),
                ),
                FixtureOp::Sub { lhs, rhs } => (
                    forms[lhs].sub(&forms[rhs]),
                    oracle.sub(oracle_ids[lhs], oracle_ids[rhs]),
                    plain_env[lhs].sub(plain_env[rhs]),
                ),
                FixtureOp::Scale { src, gain } => (
                    forms[src].scale(*gain),
                    oracle.scale(oracle_ids[src], *gain),
                    plain_env[src].scale(*gain),
                ),
            };

            match &step.expected {
                FixtureExpected::Report(expected_rep) => {
                    let o_ev = oracle_res.unwrap_or_else(|e| {
                        panic!("{label}: oracle unexpectedly failed with {e:?}")
                    });
                    assert_eq!(
                        &o_ev.report, expected_rep,
                        "{label}: fixture vs oracle report mismatch (corners={:?})",
                        o_ev.corners
                    );

                    let form = expect_form_ok(lib_res, &label);
                    let actual_rep = form.report();
                    assert_eq!(
                        &actual_rep, expected_rep,
                        "{label}: library vs fixture report mismatch (oracle corners={:?})",
                        o_ev.corners
                    );
                    assert_eq!(
                        actual_rep, o_ev.report,
                        "{label}: library vs oracle report mismatch (oracle corners={:?})",
                        o_ev.corners
                    );

                    let bound = step
                        .name
                        .as_ref()
                        .expect("success step must carry bound name")
                        .clone();
                    forms.insert(bound.clone(), form);
                    form_snapshots.insert(bound.clone(), actual_rep);
                    oracle_ids.insert(bound.clone(), o_ev.id);
                    plain_env.insert(bound, plain_val);
                }
                FixtureExpected::Error(expected_err) => {
                    let o_err = oracle_res.expect_err(&format!(
                        "{label}: oracle unexpectedly succeeded when {expected_err:?} expected"
                    ));
                    assert_eq!(
                        o_err.as_lib_error(),
                        *expected_err,
                        "{label}: fixture vs oracle error mismatch"
                    );
                    if let OracleError::Overflow { ref witnesses } = o_err {
                        assert!(
                            !witnesses.is_empty(),
                            "{label}: oracle Overflow must record witnessing corners"
                        );
                    }
                    assert_form_err(lib_res, *expected_err, &label);

                    // Re-read every prior report after a failure to ensure unchanged state.
                    for (name, &prev_rep) in &form_snapshots {
                        assert_eq!(
                            forms[name].report(),
                            prev_rep,
                            "{label}: prior form \"{name}\" mutated after error {expected_err:?}"
                        );
                        assert_eq!(
                            oracle.report(oracle_ids[name]),
                            prev_rep,
                            "{label}: oracle state for \"{name}\" drifted after error"
                        );
                    }
                }
            }
        }

        for (name, (exp_lo, exp_hi)) in &case.plain {
            let actual = plain_env[name];
            assert_eq!(
                (actual.lo, actual.hi),
                (i128::from(*exp_lo), i128::from(*exp_hi)),
                "case={} plain comparator mismatch for \"{name}\"",
                case.id
            );
        }
    }
}

#[test]
fn small_box() {
    let mut intervals = Vec::with_capacity(15);
    for lo in -2..=2 {
        for hi in lo..=2 {
            intervals.push((lo, hi));
        }
    }
    assert_eq!(intervals.len(), 15);

    let mut total_programs: usize = 0;
    let mut total_prefixes: usize = 0;
    let mut failed_programs: usize = 0;
    let mut first_discrepancy: Option<String> = None;

    for &(xl, xh) in &intervals {
        for &(yl, yh) in &intervals {
            for a in -2..=2 {
                for b in -2..=2 {
                    for c in -2..=2 {
                        total_programs += 1;
                        let ctx = Context::new();
                        let mut oracle = Oracle::new();
                        let owner = oracle.new_owner();

                        let mut program_failed = false;
                        let mut check_prefix =
                            |step_name: &str,
                             lib_rep: Report,
                             o_rep: Report,
                             o_corners: &[i128]| {
                                total_prefixes += 1;
                                assert!(o_corners.len() <= 4, "small_box corner count exceeded 4");
                                for &v in o_corners {
                                    assert!(
                                        v.abs() <= 12,
                                        "small_box corner value {v} exceeded magnitude 12"
                                    );
                                }
                                if lib_rep != o_rep && !program_failed {
                                    program_failed = true;
                                    failed_programs += 1;
                                    if first_discrepancy.is_none() {
                                        first_discrepancy = Some(format!(
                                        "tuple=(x=[{xl},{xh}], y=[{yl},{yh}], a={a}, b={b}, c={c}) step={step_name} expected={o_rep:?} observed={lib_rep:?} oracle_corners={o_corners:?}"
                                    ));
                                    }
                                }
                            };

                        let x = expect_form_ok(ctx.observe(xl, xh), "small_box observe x");
                        let ox = oracle.observe(owner, xl, xh).expect("oracle x");
                        check_prefix("observe_x", x.report(), ox.report, &ox.corners);

                        let y = expect_form_ok(ctx.observe(yl, yh), "small_box observe y");
                        let oy = oracle.observe(owner, yl, yh).expect("oracle y");
                        check_prefix("observe_y", y.report(), oy.report, &oy.corners);

                        let ax = expect_form_ok(x.scale(a), "small_box ax");
                        let oax = oracle.scale(ox.id, a).expect("oracle ax");
                        check_prefix("scale_ax", ax.report(), oax.report, &oax.corners);

                        let bx = expect_form_ok(x.scale(b), "small_box bx");
                        let obx = oracle.scale(ox.id, b).expect("oracle bx");
                        check_prefix("scale_bx", bx.report(), obx.report, &obx.corners);

                        let cy = expect_form_ok(y.scale(c), "small_box cy");
                        let ocy = oracle.scale(oy.id, c).expect("oracle cy");
                        check_prefix("scale_cy", cy.report(), ocy.report, &ocy.corners);

                        let rhs = expect_form_ok(bx.add(&cy), "small_box bx + cy");
                        let orhs = oracle.add(obx.id, ocy.id).expect("oracle rhs");
                        check_prefix("add_rhs", rhs.report(), orhs.report, &orhs.corners);

                        let res = expect_form_ok(ax.sub(&rhs), "small_box ax - (bx + cy)");
                        let ores = oracle.sub(oax.id, orhs.id).expect("oracle res");
                        check_prefix("sub_res", res.report(), ores.report, &ores.corners);
                    }
                }
            }
        }
    }

    assert_eq!(total_programs, 28_125);
    assert_eq!(total_prefixes, 196_875);
    assert_eq!(
        failed_programs,
        0,
        "small_box: {failed_programs} of {total_programs} programs failed; first discrepancy: {}",
        first_discrepancy.as_deref().unwrap_or("<none>")
    );
}

#[test]
fn boundaries() {
    // 1. i64 extrema endpoints -> InputRange (including precedence over Reversed).
    let ctx = Context::new();
    let mut oracle = Oracle::new();
    let owner = oracle.new_owner();

    for &(lo, hi) in &[
        (i64::MIN, 0),
        (0, i64::MAX),
        (i64::MIN, i64::MAX),
        (i64::MAX, i64::MIN),
        (i64::MIN, i64::MIN),
        (i64::MAX, i64::MAX),
        (-TICK_CAP - 1, 0),
        (0, TICK_CAP + 1),
    ] {
        assert_form_err(
            ctx.observe(lo, hi),
            Error::InputRange,
            &format!("observe({lo}, {hi})"),
        );
        assert_eq!(
            oracle.observe(owner, lo, hi).unwrap_err().as_lib_error(),
            Error::InputRange
        );
    }

    // 2. i64 extrema gains -> ScaleRange on both zero and nonzero forms.
    let zero = expect_form_ok(ctx.observe(0, 0), "boundaries zero");
    let o_zero = oracle.observe(owner, 0, 0).expect("oracle zero");
    let nonzero = expect_form_ok(ctx.observe(-3, 5), "boundaries nonzero");
    let o_nonzero = oracle.observe(owner, -3, 5).expect("oracle nonzero");
    assert_eq!(zero.report(), o_zero.report);
    assert_eq!(nonzero.report(), o_nonzero.report);

    let zero_before = zero.report();
    let nonzero_before = nonzero.report();

    for &gain in &[i64::MIN, i64::MAX, -TICK_CAP - 1, TICK_CAP + 1] {
        assert_form_err(
            zero.scale(gain),
            Error::ScaleRange,
            &format!("zero.scale({gain})"),
        );
        assert_eq!(
            oracle.scale(o_zero.id, gain).unwrap_err().as_lib_error(),
            Error::ScaleRange
        );
        assert_form_err(
            nonzero.scale(gain),
            Error::ScaleRange,
            &format!("nonzero.scale({gain})"),
        );
        assert_eq!(
            oracle.scale(o_nonzero.id, gain).unwrap_err().as_lib_error(),
            Error::ScaleRange
        );
    }
    assert_eq!(zero.report(), zero_before);
    assert_eq!(nonzero.report(), nonzero_before);

    // 3. ContextMismatch for add and sub in both operand orders (zeros, points, full-width).
    let ctx_p = Context::new();
    let ctx_q = Context::new();
    let p_wide = expect_form_ok(ctx_p.observe(-TICK_CAP, TICK_CAP), "p_wide");
    let q_wide = expect_form_ok(ctx_q.observe(-TICK_CAP, TICK_CAP), "q_wide");
    let p_zero = expect_form_ok(p_wide.scale(0), "p_zero");
    let q_zero = expect_form_ok(q_wide.scale(0), "q_zero");
    let p_point = expect_form_ok(ctx_p.observe(7, 7), "p_point");
    let q_point = expect_form_ok(ctx_q.observe(7, 7), "q_point");

    for &(label, a, b) in &[
        ("wide p,q", p_wide, q_wide),
        ("wide q,p", q_wide, p_wide),
        ("zero p,q", p_zero, q_zero),
        ("zero q,p", q_zero, p_zero),
        ("point p,q", p_point, q_point),
        ("point q,p", q_point, p_point),
    ] {
        assert_form_err(a.add(&b), Error::ContextMismatch, &format!("add {label}"));
        assert_form_err(a.sub(&b), Error::ContextMismatch, &format!("sub {label}"));
    }

    // 4. Drop eight distinct nonpoints, then ninth is still Exhausted; points still work.
    let drop_ctx = Context::new();
    for slot_idx in 0..SLOT_COUNT {
        let ephemeral = expect_form_ok(
            drop_ctx.observe(0, 1),
            &format!("drop_ctx observe slot {slot_idx}"),
        );
        let mut expected_coeff = [0i64; SLOT_COUNT];
        expected_coeff[slot_idx] = 1;
        assert_eq!(ephemeral.report().coeff2, expected_coeff);
        let _ = ephemeral; // dropped immediately at end of iteration
    }
    assert_form_err(
        drop_ctx.observe(0, 1),
        Error::Exhausted,
        "ninth nonpoint after dropping eight",
    );
    assert_form_err(
        drop_ctx.observe(i64::MIN, 0),
        Error::InputRange,
        "InputRange precedence over Exhausted",
    );
    assert_form_err(
        drop_ctx.observe(5, 4),
        Error::Reversed,
        "Reversed precedence over Exhausted",
    );
    let pt_at_cap = expect_form_ok(drop_ctx.observe(42, 42), "point at capacity");
    assert_eq!(
        pt_at_cap.report(),
        Report {
            lo: 42,
            hi: 42,
            mid2: 84,
            coeff2: [0; SLOT_COUNT],
        }
    );
    let max_pt_at_cap = expect_form_ok(
        drop_ctx.observe(TICK_CAP, TICK_CAP),
        "max point at capacity",
    );
    assert_eq!(max_pt_at_cap.report().lo, TICK_CAP);
    assert_eq!(max_pt_at_cap.report().hi, TICK_CAP);

    // 5. Re-observing a nonpoint's reported bounds consumes a new slot and does not cancel.
    let reobs_ctx = Context::new();
    let mut reobs_oracle = Oracle::new();
    let reobs_owner = reobs_oracle.new_owner();

    let first = expect_form_ok(reobs_ctx.observe(1, 4), "reobs first");
    let o_first = reobs_oracle.observe(reobs_owner, 1, 4).expect("o_first");
    let first_rep = first.report();
    assert_eq!(first_rep, o_first.report);

    let second = expect_form_ok(
        reobs_ctx.observe(first_rep.lo, first_rep.hi),
        "reobs second",
    );
    let o_second = reobs_oracle
        .observe(reobs_owner, first_rep.lo, first_rep.hi)
        .expect("o_second");
    assert_eq!(second.report(), o_second.report);
    assert_eq!(second.report().coeff2, [0, 3, 0, 0, 0, 0, 0, 0]);

    let diff = expect_form_ok(first.sub(&second), "reobs diff");
    let o_diff = reobs_oracle.sub(o_first.id, o_second.id).expect("o_diff");
    assert_eq!(diff.report(), o_diff.report);
    assert_eq!(
        diff.report(),
        Report {
            lo: -3,
            hi: 3,
            mid2: 0,
            coeff2: [3, -3, 0, 0, 0, 0, 0, 0],
        }
    );

    // 6. Exact-cap cancellation, one-tick excess, and no failed call perturbs next valid report.
    let cap_ctx = Context::new();
    let mut cap_oracle = Oracle::new();
    let cap_owner = cap_oracle.new_owner();

    let wide = expect_form_ok(cap_ctx.observe(-TICK_CAP, TICK_CAP), "cap wide");
    let o_wide = cap_oracle
        .observe(cap_owner, -TICK_CAP, TICK_CAP)
        .expect("o_wide");
    let one = expect_form_ok(cap_ctx.observe(1, 1), "cap one");
    let o_one = cap_oracle.observe(cap_owner, 1, 1).expect("o_one");
    let max_pt = expect_form_ok(cap_ctx.observe(TICK_CAP, TICK_CAP), "cap max_pt");
    let o_max_pt = cap_oracle
        .observe(cap_owner, TICK_CAP, TICK_CAP)
        .expect("o_max_pt");
    let min_pt = expect_form_ok(cap_ctx.observe(-TICK_CAP, -TICK_CAP), "cap min_pt");
    let o_min_pt = cap_oracle
        .observe(cap_owner, -TICK_CAP, -TICK_CAP)
        .expect("o_min_pt");

    // One-tick excess errors + oracle witnesses.
    for (label, lib_res, o_res) in [
        (
            "max_pt + one",
            max_pt.add(&one),
            cap_oracle.add(o_max_pt.id, o_one.id),
        ),
        (
            "min_pt - one",
            min_pt.sub(&one),
            cap_oracle.sub(o_min_pt.id, o_one.id),
        ),
        (
            "wide + one",
            wide.add(&one),
            cap_oracle.add(o_wide.id, o_one.id),
        ),
        (
            "wide - one",
            wide.sub(&one),
            cap_oracle.sub(o_wide.id, o_one.id),
        ),
    ] {
        assert_form_err(lib_res, Error::Overflow, label);
        match o_res {
            Err(OracleError::Overflow { witnesses }) => {
                assert!(!witnesses.is_empty(), "{label}: missing oracle witness");
            }
            other => panic!("{label}: expected oracle Overflow, got {other:?}"),
        }
    }

    // Exact-cap cancellations.
    let cancel_sub = expect_form_ok(wide.sub(&wide), "wide - wide");
    let o_cancel_sub = cap_oracle.sub(o_wide.id, o_wide.id).expect("o wide - wide");
    assert_eq!(cancel_sub.report(), o_cancel_sub.report);
    assert_eq!(
        cancel_sub.report(),
        Report {
            lo: 0,
            hi: 0,
            mid2: 0,
            coeff2: [0; SLOT_COUNT],
        }
    );

    let cancel_pts = expect_form_ok(max_pt.add(&min_pt), "max_pt + min_pt");
    let o_cancel_pts = cap_oracle
        .add(o_max_pt.id, o_min_pt.id)
        .expect("o max_pt + min_pt");
    assert_eq!(cancel_pts.report(), o_cancel_pts.report);
    assert_eq!(cancel_pts.report().lo, 0);
    assert_eq!(cancel_pts.report().hi, 0);

    let neg_wide = expect_form_ok(wide.scale(-1), "wide.scale(-1)");
    let o_neg_wide = cap_oracle.scale(o_wide.id, -1).expect("o wide.scale(-1)");
    assert_eq!(neg_wide.report(), o_neg_wide.report);

    let cancel_add = expect_form_ok(wide.add(&neg_wide), "wide + (-wide)");
    let o_cancel_add = cap_oracle
        .add(o_wide.id, o_neg_wide.id)
        .expect("o wide + (-wide)");
    assert_eq!(cancel_add.report(), o_cancel_add.report);
    assert_eq!(cancel_add.report().lo, 0);
    assert_eq!(cancel_add.report().hi, 0);

    // Trigger additional errors on cap_ctx and confirm next valid observation takes slot 1.
    assert_form_err(cap_ctx.observe(i64::MIN, 0), Error::InputRange, "cap err 1");
    assert_form_err(cap_ctx.observe(3, 2), Error::Reversed, "cap err 2");
    assert_form_err(wide.scale(i64::MAX), Error::ScaleRange, "cap err 3");
    assert_eq!(wide.report(), o_wide.report);
    assert_eq!(max_pt.report(), o_max_pt.report);
    assert_eq!(min_pt.report(), o_min_pt.report);

    let next_valid = expect_form_ok(cap_ctx.observe(-5, 7), "next valid after failures");
    let o_next_valid = cap_oracle
        .observe(cap_owner, -5, 7)
        .expect("o next valid after failures");
    assert_eq!(next_valid.report(), o_next_valid.report);
    assert_eq!(
        next_valid.report(),
        Report {
            lo: -5,
            hi: 7,
            mid2: 2,
            coeff2: [0, 12, 0, 0, 0, 0, 0, 0],
        }
    );
}
