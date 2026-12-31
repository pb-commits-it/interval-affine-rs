#![forbid(unsafe_code)]

use std::cmp::Ordering;

use interval_affine_rs::{
    check_joint_bounds, CalibrationChain, CalibrationStage, CondensedForm, CondensedReport,
    ContextN, Error, Feasibility, FormN, Interval, JointFeasibility, RatioReading, ReportN,
    MAX_TICK,
};

// ---------------------------------------------------------------------------
// Deterministic SplitMix64 PRNG (zero external crates).
// ---------------------------------------------------------------------------

struct Rng(u64);

impl Rng {
    fn new(seed: u64) -> Self {
        Self(seed)
    }

    fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    fn range_usize(&mut self, upper: usize) -> usize {
        (self.next_u64() as usize) % upper
    }

    fn range_i64(&mut self, lo: i64, hi: i64) -> i64 {
        let span = (i128::from(hi) - i128::from(lo) + 1) as u64;
        lo + (self.next_u64() % span) as i64
    }
}

// ---------------------------------------------------------------------------
// Self-contained exact rational arithmetic: fast i128 path with automatic
// arbitrary-precision BigInt/BigRat fallback so zero samples are ever skipped.
// ---------------------------------------------------------------------------

fn gcd_u128(mut a: u128, mut b: u128) -> u128 {
    while b != 0 {
        let r = a % b;
        a = b;
        b = r;
    }
    a
}

#[derive(Clone, PartialEq, Eq)]
struct BigUint {
    limbs: Vec<u32>,
}

impl BigUint {
    fn zero() -> Self {
        Self { limbs: Vec::new() }
    }

    fn from_u128(mut v: u128) -> Self {
        let mut limbs = Vec::new();
        while v != 0 {
            limbs.push(v as u32);
            v >>= 32;
        }
        Self { limbs }
    }

    fn normalize(&mut self) {
        while self.limbs.last() == Some(&0) {
            self.limbs.pop();
        }
    }

    fn is_zero(&self) -> bool {
        self.limbs.is_empty()
    }

    fn cmp_mag(&self, other: &Self) -> Ordering {
        if self.limbs.len() != other.limbs.len() {
            return self.limbs.len().cmp(&other.limbs.len());
        }
        for (&a, &b) in self.limbs.iter().rev().zip(other.limbs.iter().rev()) {
            if a != b {
                return a.cmp(&b);
            }
        }
        Ordering::Equal
    }

    fn add(&self, other: &Self) -> Self {
        let max_len = self.limbs.len().max(other.limbs.len());
        let mut out = Vec::with_capacity(max_len + 1);
        let mut carry: u64 = 0;
        for i in 0..max_len {
            let a = u64::from(*self.limbs.get(i).unwrap_or(&0));
            let b = u64::from(*other.limbs.get(i).unwrap_or(&0));
            let sum = a + b + carry;
            out.push(sum as u32);
            carry = sum >> 32;
        }
        if carry != 0 {
            out.push(carry as u32);
        }
        Self { limbs: out }
    }

    fn sub(&self, other: &Self) -> Self {
        let mut out = Vec::with_capacity(self.limbs.len());
        let mut borrow: i64 = 0;
        for (i, &limb) in self.limbs.iter().enumerate() {
            let a = i64::from(limb);
            let b = i64::from(*other.limbs.get(i).unwrap_or(&0));
            let diff = a - b - borrow;
            if diff < 0 {
                out.push((diff + (1i64 << 32)) as u32);
                borrow = 1;
            } else {
                out.push(diff as u32);
                borrow = 0;
            }
        }
        let mut res = Self { limbs: out };
        res.normalize();
        res
    }

    fn mul(&self, other: &Self) -> Self {
        if self.is_zero() || other.is_zero() {
            return Self::zero();
        }
        let mut out = vec![0u32; self.limbs.len() + other.limbs.len()];
        for (i, &a) in self.limbs.iter().enumerate() {
            let mut carry: u64 = 0;
            let a64 = u64::from(a);
            for (j, &b) in other.limbs.iter().enumerate() {
                let prod = a64 * u64::from(b) + u64::from(out[i + j]) + carry;
                out[i + j] = prod as u32;
                carry = prod >> 32;
            }
            out[i + other.limbs.len()] = carry as u32;
        }
        let mut res = Self { limbs: out };
        res.normalize();
        res
    }
}

#[derive(Clone, PartialEq, Eq)]
struct BigInt {
    neg: bool,
    mag: BigUint,
}

impl BigInt {
    fn from_i128(v: i128) -> Self {
        let mag = BigUint::from_u128(v.unsigned_abs());
        Self {
            neg: v < 0 && !mag.is_zero(),
            mag,
        }
    }

    fn from_mag(mag: BigUint) -> Self {
        Self { neg: false, mag }
    }

    fn is_zero(&self) -> bool {
        self.mag.is_zero()
    }

    fn neg(&self) -> Self {
        Self {
            neg: !self.neg && !self.mag.is_zero(),
            mag: self.mag.clone(),
        }
    }

    fn add(&self, other: &Self) -> Self {
        if self.neg == other.neg {
            let mag = self.mag.add(&other.mag);
            Self {
                neg: self.neg && !mag.is_zero(),
                mag,
            }
        } else {
            match self.mag.cmp_mag(&other.mag) {
                Ordering::Equal => Self {
                    neg: false,
                    mag: BigUint::zero(),
                },
                Ordering::Greater => Self {
                    neg: self.neg,
                    mag: self.mag.sub(&other.mag),
                },
                Ordering::Less => Self {
                    neg: other.neg,
                    mag: other.mag.sub(&self.mag),
                },
            }
        }
    }

    fn mul(&self, other: &Self) -> Self {
        let mag = self.mag.mul(&other.mag);
        Self {
            neg: (self.neg ^ other.neg) && !mag.is_zero(),
            mag,
        }
    }

    fn cmp_val(&self, other: &Self) -> Ordering {
        match (self.neg, other.neg) {
            (true, false) => Ordering::Less,
            (false, true) => Ordering::Greater,
            (false, false) => self.mag.cmp_mag(&other.mag),
            (true, true) => other.mag.cmp_mag(&self.mag),
        }
    }
}

#[derive(Clone)]
enum Rat {
    Small(i128, i128),
    Big(BigInt, BigUint),
}

impl Rat {
    fn from_i128(v: i128) -> Self {
        Self::Small(v, 1)
    }

    fn from_ratio(num: i128, den: i128) -> Self {
        assert_ne!(den, 0);
        if let (Some(n), Some(d)) = if den < 0 {
            (num.checked_neg(), den.checked_neg())
        } else {
            (Some(num), Some(den))
        } {
            if n == 0 {
                return Self::Small(0, 1);
            }
            let g = gcd_u128(n.unsigned_abs(), d.unsigned_abs()) as i128;
            Self::Small(n / g, d / g)
        } else {
            let bn = BigInt::from_i128(num);
            let bd = BigUint::from_u128(den.unsigned_abs());
            if den < 0 {
                Self::Big(bn.neg(), bd)
            } else {
                Self::Big(bn, bd)
            }
        }
    }

    fn into_big(self) -> (BigInt, BigUint) {
        match self {
            Self::Small(n, d) => (BigInt::from_i128(n), BigUint::from_u128(d as u128)),
            Self::Big(n, d) => (n, d),
        }
    }

    fn neg(&self) -> Self {
        match self {
            Self::Small(n, d) => match n.checked_neg() {
                Some(nn) => Self::Small(nn, *d),
                None => Self::Big(BigInt::from_i128(*n).neg(), BigUint::from_u128(*d as u128)),
            },
            Self::Big(n, d) => Self::Big(n.neg(), d.clone()),
        }
    }

    fn add(&self, other: &Self) -> Self {
        if let (Self::Small(n1, d1), Self::Small(n2, d2)) = (self, other) {
            let g = gcd_u128(d1.unsigned_abs(), d2.unsigned_abs()) as i128;
            let d1r = *d1 / g;
            let d2r = *d2 / g;
            if let (Some(den), Some(t1), Some(t2)) = (
                d1r.checked_mul(*d2),
                n1.checked_mul(d2r),
                n2.checked_mul(d1r),
            ) {
                if let Some(num) = t1.checked_add(t2) {
                    return Self::from_ratio(num, den);
                }
            }
        }
        let (n1, d1) = self.clone().into_big();
        let (n2, d2) = other.clone().into_big();
        let num = n1
            .mul(&BigInt::from_mag(d2.clone()))
            .add(&n2.mul(&BigInt::from_mag(d1.clone())));
        let den = d1.mul(&d2);
        Self::Big(num, den)
    }

    fn sub(&self, other: &Self) -> Self {
        self.add(&other.neg())
    }

    fn mul(&self, other: &Self) -> Self {
        if let (Self::Small(n1, d1), Self::Small(n2, d2)) = (self, other) {
            if *n1 == 0 || *n2 == 0 {
                return Self::Small(0, 1);
            }
            let g1 = gcd_u128(n1.unsigned_abs(), d2.unsigned_abs()) as i128;
            let g2 = gcd_u128(n2.unsigned_abs(), d1.unsigned_abs()) as i128;
            if let (Some(num), Some(den)) = (
                (*n1 / g1).checked_mul(*n2 / g2),
                (*d1 / g2).checked_mul(*d2 / g1),
            ) {
                return Self::from_ratio(num, den);
            }
        }
        let (n1, d1) = self.clone().into_big();
        let (n2, d2) = other.clone().into_big();
        Self::Big(n1.mul(&n2), d1.mul(&d2))
    }

    fn div(&self, other: &Self) -> Self {
        if let (Self::Small(n1, d1), Self::Small(n2, d2)) = (self, other) {
            assert_ne!(*n2, 0);
            if *n1 == 0 {
                return Self::Small(0, 1);
            }
            let g1 = gcd_u128(n1.unsigned_abs(), n2.unsigned_abs()) as i128;
            let g2 = gcd_u128(d1.unsigned_abs(), d2.unsigned_abs()) as i128;
            if let (Some(num), Some(den)) = (
                (*n1 / g1).checked_mul(*d2 / g2),
                (*d1 / g2).checked_mul(*n2 / g1),
            ) {
                return Self::from_ratio(num, den);
            }
        }
        let (n1, d1) = self.clone().into_big();
        let (n2, d2) = other.clone().into_big();
        assert!(!n2.is_zero());
        let num = n1.mul(&BigInt::from_mag(d2));
        let den = d1.mul(&n2.mag);
        if n2.neg {
            Self::Big(num.neg(), den)
        } else {
            Self::Big(num, den)
        }
    }

    fn is_within(&self, lo: i64, hi: i64) -> bool {
        match self {
            Self::Small(n, d) => {
                if let (Some(lo_d), Some(hi_d)) = (
                    i128::from(lo).checked_mul(*d),
                    i128::from(hi).checked_mul(*d),
                ) {
                    return lo_d <= *n && *n <= hi_d;
                }
                let bn = BigInt::from_i128(*n);
                let bd = BigInt::from_mag(BigUint::from_u128(*d as u128));
                let lo_d = BigInt::from_i128(i128::from(lo)).mul(&bd);
                let hi_d = BigInt::from_i128(i128::from(hi)).mul(&bd);
                lo_d.cmp_val(&bn) != Ordering::Greater && bn.cmp_val(&hi_d) != Ordering::Greater
            }
            Self::Big(n, d) => {
                let bd = BigInt::from_mag(d.clone());
                let lo_d = BigInt::from_i128(i128::from(lo)).mul(&bd);
                let hi_d = BigInt::from_i128(i128::from(hi)).mul(&bd);
                lo_d.cmp_val(n) != Ordering::Greater && n.cmp_val(&hi_d) != Ordering::Greater
            }
        }
    }
}

fn assert_report_invariants<const N: usize>(rep: &ReportN<N>) {
    let mut radius: i128 = 0;
    let mut coeff_sum: i128 = 0;
    for &w in &rep.coeff2 {
        radius += i128::from(w).abs();
        coeff_sum += i128::from(w);
    }
    let mid2 = i128::from(rep.mid2);
    assert!(mid2.abs() + radius <= 2 * i128::from(MAX_TICK));
    assert_eq!((mid2 - coeff_sum) & 1, 0);
    assert_eq!(i128::from(rep.lo), (mid2 - radius) / 2);
    assert_eq!(i128::from(rep.hi), (mid2 + radius) / 2);
    assert!(rep.lo >= -MAX_TICK && rep.hi <= MAX_TICK && rep.lo <= rep.hi);
}

fn assert_condensed_invariants<const N: usize>(rep: &CondensedReport<N>) {
    assert!(rep.err2 >= 0);
    let mut radius: i128 = i128::from(rep.err2);
    let mut coeff_sum: i128 = i128::from(rep.err2);
    for &w in &rep.coeff2 {
        radius += i128::from(w).abs();
        coeff_sum += i128::from(w);
    }
    let mid2 = i128::from(rep.mid2);
    assert!(mid2.abs() + radius <= 2 * i128::from(MAX_TICK));
    assert_eq!((mid2 - coeff_sum) & 1, 0);
    assert_eq!(i128::from(rep.lo), (mid2 - radius) / 2);
    assert_eq!(i128::from(rep.hi), (mid2 + radius) / 2);
    assert!(rep.lo >= -MAX_TICK && rep.hi <= MAX_TICK && rep.lo <= rep.hi);
}

fn eval_interval_at_e(lo: i64, hi: i64, e_num: i128, e_den: i128) -> Rat {
    // (lo + hi)/2 + ((hi - lo)/2) * (e_num / e_den)
    let num = i128::from(lo + hi) * e_den + i128::from(hi - lo) * e_num;
    Rat::from_ratio(num, 2 * e_den)
}

fn eval_chain_rat<const K: usize>(chain: &CalibrationChain<K>, x: &Rat) -> Rat {
    let mut cur = x.clone();
    for &stage in chain.stages() {
        cur = match stage {
            CalibrationStage::OffsetTicks(off) => cur.add(&Rat::from_i128(i128::from(off))),
            CalibrationStage::IntegerGain(g) => cur.mul(&Rat::from_i128(i128::from(g))),
            CalibrationStage::GainRational { num, den } => {
                cur.mul(&Rat::from_ratio(i128::from(num), i128::from(den)))
            }
            CalibrationStage::AffineTransfer {
                gain_num,
                gain_den,
                offset_ticks,
            } => cur
                .mul(&Rat::from_ratio(i128::from(gain_num), i128::from(gain_den)))
                .add(&Rat::from_i128(i128::from(offset_ticks))),
        };
    }
    cur
}

// ---------------------------------------------------------------------------
// Test 1: Exhaustive 28-interval small-box nonlinear + rational soundness.
// ---------------------------------------------------------------------------

#[test]
fn exhaustive_small_box_nonlinear_soundness() {
    let mut intervals = Vec::with_capacity(28);
    let mut nonpoint_count = 0usize;
    let mut point_count = 0usize;
    for lo in -3i64..=3 {
        for hi in lo..=3 {
            intervals.push((lo, hi));
            if lo == hi {
                point_count += 1;
            } else {
                nonpoint_count += 1;
            }
        }
    }
    assert_eq!(intervals.len(), 28);
    assert_eq!(nonpoint_count, 21);
    assert_eq!(point_count, 7);

    let grid: [i128; 3] = [-1, 0, 1];
    // Zero-skip holds by construction: every operation below is unwrapped with `.expect(...)`
    // and `Rat` falls back automatically from `i128` to arbitrary-precision `BigInt`/`BigUint`.
    let mut mul_ok: usize = 0;
    let mut square_ok: usize = 0;
    let mut scale_rational_ok: usize = 0;
    let mut div_ok: usize = 0;
    let mut condensed_ok: usize = 0;
    let mut total_enclosure_checks: usize = 0;

    // 1. mul: all 28 x 28 = 784 pairs.
    for &(xl, xh) in &intervals {
        for &(yl, yh) in &intervals {
            let ctx = ContextN::<4>::new();
            let x = ctx.observe(xl, xh).expect("x");
            let y = ctx.observe(yl, yh).expect("y");
            let p = x.mul(&y).expect("mul");
            let p_rep = p.report();
            assert_report_invariants(&p_rep);
            mul_ok += 1;

            let pc = x
                .into_condensed()
                .mul(&y.into_condensed())
                .expect("cond mul");
            let pc_rep = pc.report();
            assert_condensed_invariants(&pc_rep);
            condensed_ok += 1;

            for &e0 in &grid {
                let xv = eval_interval_at_e(xl, xh, e0, 1);
                for &e1 in &grid {
                    let yv = eval_interval_at_e(yl, yh, e1, 1);
                    let exact = xv.mul(&yv);
                    assert!(exact.is_within(p_rep.lo, p_rep.hi));
                    assert!(exact.is_within(pc_rep.lo, pc_rep.hi));
                    total_enclosure_checks += 2;
                }
            }
        }
    }

    // 2. square: all 28 intervals (grid + critical point x = 0).
    for &(xl, xh) in &intervals {
        let ctx = ContextN::<4>::new();
        let x = ctx.observe(xl, xh).expect("x");
        let sq = x.square().expect("square");
        let sq_rep = sq.report();
        assert_report_invariants(&sq_rep);
        square_ok += 1;

        let sqc = x.into_condensed().square().expect("cond square");
        let sqc_rep = sqc.report();
        assert_condensed_invariants(&sqc_rep);
        condensed_ok += 1;

        for &e0 in &grid {
            let xv = eval_interval_at_e(xl, xh, e0, 1);
            let exact = xv.mul(&xv);
            assert!(exact.is_within(sq_rep.lo, sq_rep.hi));
            assert!(exact.is_within(sqc_rep.lo, sqc_rep.hi));
            total_enclosure_checks += 2;
        }
        if xl <= 0 && xh >= 0 {
            let zero = Rat::from_i128(0);
            assert!(zero.is_within(sq_rep.lo, sq_rep.hi));
            assert!(zero.is_within(sqc_rep.lo, sqc_rep.hi));
            total_enclosure_checks += 2;
        }
    }

    // 3. scale_rational: all 28 intervals x num in -3..=3 x den in {-5..=-1, 1..=5}.
    let dens: [i64; 10] = [-5, -4, -3, -2, -1, 1, 2, 3, 4, 5];
    for &(xl, xh) in &intervals {
        for num in -3i64..=3 {
            for &den in &dens {
                let ctx = ContextN::<4>::new();
                let x = ctx.observe(xl, xh).expect("x");
                let r = x.scale_rational(num, den).expect("scale_rational");
                let r_rep = r.report();
                assert_report_invariants(&r_rep);
                scale_rational_ok += 1;

                let rc = x
                    .into_condensed()
                    .scale_rational(num, den)
                    .expect("cond scale_rational");
                let rc_rep = rc.report();
                assert_condensed_invariants(&rc_rep);
                condensed_ok += 1;

                let factor = Rat::from_ratio(i128::from(num), i128::from(den));
                for &e0 in &grid {
                    let exact = eval_interval_at_e(xl, xh, e0, 1).mul(&factor);
                    assert!(exact.is_within(r_rep.lo, r_rep.hi));
                    assert!(exact.is_within(rc_rep.lo, rc_rep.hi));
                    total_enclosure_checks += 2;
                }
            }
        }
    }

    // 4. affine_div / scaled_affine_div over all non-zero-straddling denominators (12 of 28).
    let nonzero_intervals: Vec<(i64, i64)> = intervals
        .iter()
        .copied()
        .filter(|&(lo, hi)| hi < 0 || lo > 0)
        .collect();
    assert_eq!(nonzero_intervals.len(), 12);

    for &(xl, xh) in &intervals {
        for &(yl, yh) in &nonzero_intervals {
            for &scale in &[1i64, -10, 10] {
                let ctx = ContextN::<4>::new();
                let x = ctx.observe(xl, xh).expect("x");
                let y = ctx.observe(yl, yh).expect("y");
                let q = if scale == 1 {
                    x.affine_div(&y).expect("affine_div")
                } else {
                    x.scaled_affine_div(&y, scale).expect("scaled_affine_div")
                };
                let q_rep = q.report();
                assert_report_invariants(&q_rep);
                div_ok += 1;

                let qc = if scale == 1 {
                    x.into_condensed()
                        .affine_div(&y.into_condensed())
                        .expect("cond affine_div")
                } else {
                    x.into_condensed()
                        .scaled_affine_div(&y.into_condensed(), scale)
                        .expect("cond scaled_affine_div")
                };
                let qc_rep = qc.report();
                assert_condensed_invariants(&qc_rep);
                condensed_ok += 1;

                let s_rat = Rat::from_i128(i128::from(scale));
                for &e0 in &grid {
                    let xv = eval_interval_at_e(xl, xh, e0, 1);
                    for &e1 in &grid {
                        let yv = eval_interval_at_e(yl, yh, e1, 1);
                        let exact = s_rat.mul(&xv).div(&yv);
                        assert!(exact.is_within(q_rep.lo, q_rep.hi));
                        assert!(exact.is_within(qc_rep.lo, qc_rep.hi));
                        total_enclosure_checks += 2;
                    }
                }
            }
        }
    }

    // Correlated self-division x / x over all 12 nonzero intervals.
    for &(xl, xh) in &nonzero_intervals {
        let ctx = ContextN::<4>::new();
        let x = ctx.observe(xl, xh).expect("x");
        let q = x.scaled_affine_div(&x, 100).expect("self div");
        let q_rep = q.report();
        assert_report_invariants(&q_rep);
        div_ok += 1;

        let qc = x
            .into_condensed()
            .scaled_affine_div(&x.into_condensed(), 100)
            .expect("cond self div");
        let qc_rep = qc.report();
        assert_condensed_invariants(&qc_rep);
        condensed_ok += 1;

        let exact_100 = Rat::from_i128(100);
        for &e0 in &grid {
            let _ = e0;
            assert!(exact_100.is_within(q_rep.lo, q_rep.hi));
            assert!(exact_100.is_within(qc_rep.lo, qc_rep.hi));
            total_enclosure_checks += 2;
        }
    }

    assert_eq!(mul_ok, 784);
    assert_eq!(square_ok, 28);
    assert_eq!(scale_rational_ok, 1_960);
    assert_eq!(div_ok, 1_020);
    assert_eq!(condensed_ok, 3_792);
    // Expected enclosure checks:
    // mul: 784 * 9 * 2 = 14_112
    // square: 28 * 3 * 2 + 16 * 2 = 200 (16 intervals in [-3, 3] contain 0: lo in -3..=0, hi in 0..=3)
    // scale_rational: 1_960 * 3 * 2 = 11_760
    // div pairs: 1_008 * 9 * 2 = 18_144
    // self div: 12 * 3 * 2 = 72
    assert_eq!(total_enclosure_checks, 44_288);
}

// ---------------------------------------------------------------------------
// Test 2: Deterministic seeded Monte-Carlo DAG soundness with parallel
// outward Interval reference evaluation and mandatory coverage counters.
// ---------------------------------------------------------------------------

#[derive(Clone)]
enum DagOp {
    Input { slot: usize, lo: i64, hi: i64 },
    Add(usize, usize),
    Sub(usize, usize),
    Neg(usize),
    Shift(usize, i64),
    Scale(usize, i64),
    LinearComb(Vec<(usize, i64)>),
    Mul(usize, usize),
    Square(usize),
    ScaleRational(usize, i64, i64),
    ScaledDiv(usize, usize, i64),
    ChainFused(usize, CalibrationChain<3>),
}

#[derive(Default)]
struct McCounters {
    total_enclosure_checks: usize,
    mul_ok: usize,
    square_ok: usize,
    scale_rational_ok: usize,
    scaled_affine_div_ok: usize,
    apply_fused_ok: usize,
    condensed_ops_ok: usize,
    cond_scale_neg_ok: usize,
    hybrid_checks: usize,
    joint_checks: usize,
    joint_infeasible_count: usize,
    definitely_satisfied_count: usize,
    possibly_satisfied_count: usize,
    definitely_violated_count: usize,
}

fn expect_cond_err(err: Error, allow_div_zero: bool, op_name: &str) {
    match err {
        Error::Overflow => {}
        Error::DivisionByZero if allow_div_zero => {}
        other => panic!("unexpected CondensedForm error in {op_name}: {other:?}"),
    }
}

fn expect_form_err(err: Error, allow_div_zero: bool, op_name: &str) {
    match err {
        Error::Overflow | Error::Exhausted => {}
        Error::DivisionByZero if allow_div_zero => {}
        other => panic!("unexpected FormN error in {op_name}: {other:?}"),
    }
}

fn build_random_chain(rng: &mut Rng) -> CalibrationChain<3> {
    let mut chain = CalibrationChain::<3>::new();
    let count = rng.range_usize(3) + 1;
    for _ in 0..count {
        let stage = match rng.range_usize(4) {
            0 => CalibrationStage::OffsetTicks(rng.range_i64(-15, 15)),
            1 => CalibrationStage::IntegerGain(rng.range_i64(-3, 3)),
            2 => {
                let mut den = rng.range_i64(-12, 12);
                if den == 0 {
                    den = 5;
                }
                CalibrationStage::GainRational {
                    num: rng.range_i64(-10, 10),
                    den,
                }
            }
            _ => {
                let mut den = rng.range_i64(-10, 10);
                if den == 0 {
                    den = 4;
                }
                CalibrationStage::AffineTransfer {
                    gain_num: rng.range_i64(-8, 8),
                    gain_den: den,
                    offset_ticks: rng.range_i64(-12, 12),
                }
            }
        };
        chain.push(stage).expect("valid random stage");
    }
    chain
}

fn run_monte_carlo_for_dim<const N: usize>(
    rng: &mut Rng,
    dag_count: usize,
    input_slots: usize,
    steps_per_dag: usize,
    samples_per_dag: usize,
    counters: &mut McCounters,
) {
    let interior_nums: [i128; 7] = [-3, -2, -1, 0, 1, 2, 3];

    for _ in 0..dag_count {
        let ctx = ContextN::<N>::new();
        let mut ops: Vec<DagOp> = Vec::with_capacity(input_slots + steps_per_dag);
        let mut forms: Vec<Option<FormN<'_, N>>> = Vec::with_capacity(input_slots + steps_per_dag);
        let mut conds: Vec<CondensedForm<'_, N>> = Vec::with_capacity(input_slots + steps_per_dag);
        let mut ref_ivs: Vec<Option<Interval>> = Vec::with_capacity(input_slots + steps_per_dag);

        for slot in 0..input_slots {
            let lo = rng.range_i64(-25, 25);
            let width = rng.range_i64(0, 12);
            let hi = lo + width;
            let f = ctx.observe(lo, hi).expect("input observe");
            ops.push(DagOp::Input { slot, lo, hi });
            forms.push(Some(f));
            conds.push(f.into_condensed());
            ref_ivs.push(Some(Interval::new(lo, hi).expect("input iv")));
        }

        for step in 0..steps_per_dag {
            let n_nodes = ops.len();
            let a = rng.range_usize(n_nodes);
            let b = rng.range_usize(n_nodes);

            // Cycle op selection cleanly across all operation families.
            let choice = (step + rng.range_usize(3)) % 11;
            let candidate: Option<(
                DagOp,
                Option<FormN<'_, N>>,
                CondensedForm<'_, N>,
                Option<Interval>,
            )> = match choice {
                0 => match conds[a].add(&conds[b]) {
                    Ok(c_res) => {
                        let f_res = forms[a].and_then(|fa| {
                            forms[b].and_then(|fb| match fa.add(&fb) {
                                Ok(v) => Some(v),
                                Err(e) => {
                                    expect_form_err(e, false, "add");
                                    None
                                }
                            })
                        });
                        let i_res =
                            ref_ivs[a].and_then(|ia| ref_ivs[b].and_then(|ib| ia.add(ib).ok()));
                        counters.condensed_ops_ok += 1;
                        Some((DagOp::Add(a, b), f_res, c_res, i_res))
                    }
                    Err(e) => {
                        expect_cond_err(e, false, "add");
                        None
                    }
                },
                1 => match conds[a].sub(&conds[b]) {
                    Ok(c_res) => {
                        let f_res = forms[a].and_then(|fa| {
                            forms[b].and_then(|fb| match fa.sub(&fb) {
                                Ok(v) => Some(v),
                                Err(e) => {
                                    expect_form_err(e, false, "sub");
                                    None
                                }
                            })
                        });
                        let i_res =
                            ref_ivs[a].and_then(|ia| ref_ivs[b].and_then(|ib| ia.sub(ib).ok()));
                        counters.condensed_ops_ok += 1;
                        Some((DagOp::Sub(a, b), f_res, c_res, i_res))
                    }
                    Err(e) => {
                        expect_cond_err(e, false, "sub");
                        None
                    }
                },
                2 => {
                    let c_res = conds[a].neg();
                    let f_res = forms[a].map(|fa| fa.neg());
                    let i_res = ref_ivs[a].and_then(|ia| ia.scale(-1).ok());
                    counters.condensed_ops_ok += 1;
                    Some((DagOp::Neg(a), f_res, c_res, i_res))
                }
                3 => {
                    let delta = rng.range_i64(-20, 20);
                    match conds[a].shift(delta) {
                        Ok(c_res) => {
                            let f_res = forms[a].and_then(|fa| match fa.shift(delta) {
                                Ok(v) => Some(v),
                                Err(e) => {
                                    expect_form_err(e, false, "shift");
                                    None
                                }
                            });
                            let i_res = ref_ivs[a].and_then(|ia| {
                                Interval::point(delta).ok().and_then(|d| ia.add(d).ok())
                            });
                            counters.condensed_ops_ok += 1;
                            Some((DagOp::Shift(a, delta), f_res, c_res, i_res))
                        }
                        Err(e) => {
                            expect_cond_err(e, false, "shift");
                            None
                        }
                    }
                }
                4 => {
                    let gain = rng.range_i64(-4, 4);
                    let src_rep = conds[a].report();
                    match conds[a].scale(gain) {
                        Ok(c_res) => {
                            if gain < 0 && src_rep.err2 > 0 {
                                counters.cond_scale_neg_ok += 1;
                            }
                            let f_res = forms[a].and_then(|fa| match fa.scale(gain) {
                                Ok(v) => Some(v),
                                Err(e) => {
                                    expect_form_err(e, false, "scale");
                                    None
                                }
                            });
                            let i_res = ref_ivs[a].and_then(|ia| ia.scale(gain).ok());
                            counters.condensed_ops_ok += 1;
                            Some((DagOp::Scale(a, gain), f_res, c_res, i_res))
                        }
                        Err(e) => {
                            expect_cond_err(e, false, "scale");
                            // A scale within tick bounds must never spuriously return Overflow.
                            let max_mag = i128::from(src_rep.lo)
                                .abs()
                                .max(i128::from(src_rep.hi).abs());
                            assert!(
                                max_mag * i128::from(gain).abs() > i128::from(MAX_TICK),
                                "spurious CondensedForm::scale Overflow on gain={gain}, rep={src_rep:?}"
                            );
                            None
                        }
                    }
                }
                5 => {
                    let g1 = rng.range_i64(-3, 3);
                    let g2 = rng.range_i64(-3, 3);
                    match (conds[a].scale(g1), conds[b].scale(g2)) {
                        (Ok(t1), Ok(t2)) => match t1.add(&t2) {
                            Ok(c_res) => {
                                let f_res = forms[a].and_then(|fa| {
                                    forms[b].and_then(|fb| {
                                        match ctx.linear_comb(&[(fa, g1), (fb, g2)]) {
                                            Ok(v) => Some(v),
                                            Err(e) => {
                                                expect_form_err(e, false, "linear_comb");
                                                None
                                            }
                                        }
                                    })
                                });
                                let i_res = ref_ivs[a].and_then(|ia| {
                                    ref_ivs[b].and_then(|ib| {
                                        ia.scale(g1)
                                            .and_then(|u| ib.scale(g2).and_then(|v| u.add(v)))
                                            .ok()
                                    })
                                });
                                counters.condensed_ops_ok += 1;
                                Some((
                                    DagOp::LinearComb(vec![(a, g1), (b, g2)]),
                                    f_res,
                                    c_res,
                                    i_res,
                                ))
                            }
                            Err(e) => {
                                expect_cond_err(e, false, "linear_comb add");
                                None
                            }
                        },
                        (Err(e), _) | (_, Err(e)) => {
                            expect_cond_err(e, false, "linear_comb scale");
                            None
                        }
                    }
                }
                6 => match conds[a].mul(&conds[b]) {
                    Ok(c_res) => {
                        let f_res = forms[a].and_then(|fa| {
                            forms[b].and_then(|fb| match fa.mul(&fb) {
                                Ok(v) => Some(v),
                                Err(e) => {
                                    expect_form_err(e, false, "mul");
                                    None
                                }
                            })
                        });
                        if f_res.is_some() {
                            counters.mul_ok += 1;
                        }
                        let i_res =
                            ref_ivs[a].and_then(|ia| ref_ivs[b].and_then(|ib| ia.mul(ib).ok()));
                        counters.condensed_ops_ok += 1;
                        Some((DagOp::Mul(a, b), f_res, c_res, i_res))
                    }
                    Err(e) => {
                        expect_cond_err(e, false, "mul");
                        None
                    }
                },
                7 => match conds[a].square() {
                    Ok(c_res) => {
                        let f_res = forms[a].and_then(|fa| match fa.square() {
                            Ok(v) => Some(v),
                            Err(e) => {
                                expect_form_err(e, false, "square");
                                None
                            }
                        });
                        if f_res.is_some() {
                            counters.square_ok += 1;
                        }
                        let i_res = ref_ivs[a].and_then(|ia| ia.square().ok());
                        counters.condensed_ops_ok += 1;
                        Some((DagOp::Square(a), f_res, c_res, i_res))
                    }
                    Err(e) => {
                        expect_cond_err(e, false, "square");
                        None
                    }
                },
                8 => {
                    let num = rng.range_i64(-9, 9);
                    let mut den = rng.range_i64(-9, 9);
                    if den == 0 {
                        den = 3;
                    }
                    match conds[a].scale_rational(num, den) {
                        Ok(c_res) => {
                            let f_res = forms[a].and_then(|fa| match fa.scale_rational(num, den) {
                                Ok(v) => Some(v),
                                Err(e) => {
                                    expect_form_err(e, false, "scale_rational");
                                    None
                                }
                            });
                            if f_res.is_some() {
                                counters.scale_rational_ok += 1;
                            }
                            let i_res = ref_ivs[a].and_then(|ia| ia.scale_rational(num, den).ok());
                            counters.condensed_ops_ok += 1;
                            Some((DagOp::ScaleRational(a, num, den), f_res, c_res, i_res))
                        }
                        Err(e) => {
                            expect_cond_err(e, false, "scale_rational");
                            None
                        }
                    }
                }
                9 => {
                    // Pick a denominator whose enclosure does not straddle zero when available.
                    let mut den_idx = b;
                    let rep_b = conds[den_idx].report();
                    if rep_b.lo <= 0 && rep_b.hi >= 0 {
                        for (idx, cf) in conds.iter().enumerate() {
                            let r = cf.report();
                            if r.hi < 0 || r.lo > 0 {
                                den_idx = idx;
                                break;
                            }
                        }
                    }
                    let scale = rng.range_i64(-50, 50);
                    let d_rep = conds[den_idx].report();
                    if d_rep.hi < 0 || d_rep.lo > 0 {
                        match conds[a].scaled_affine_div(&conds[den_idx], scale) {
                            Ok(c_res) => {
                                let f_res = forms[a].and_then(|fa| {
                                    forms[den_idx].and_then(|fd| {
                                        match fa.scaled_affine_div(&fd, scale) {
                                            Ok(v) => Some(v),
                                            Err(e) => {
                                                expect_form_err(e, true, "scaled_affine_div");
                                                None
                                            }
                                        }
                                    })
                                });
                                if f_res.is_some() {
                                    counters.scaled_affine_div_ok += 1;
                                }
                                let i_res = ref_ivs[a].and_then(|ia| {
                                    ref_ivs[den_idx].and_then(|id| ia.scaled_div(id, scale).ok())
                                });
                                counters.condensed_ops_ok += 1;
                                Some((DagOp::ScaledDiv(a, den_idx, scale), f_res, c_res, i_res))
                            }
                            Err(e) => {
                                expect_cond_err(e, false, "scaled_affine_div");
                                None
                            }
                        }
                    } else {
                        None
                    }
                }
                _ => {
                    let chain = build_random_chain(rng);
                    match chain.apply_condensed(conds[a]) {
                        Ok(c_res) => {
                            let f_res = forms[a].and_then(|fa| match chain.apply_fused(fa) {
                                Ok(v) => Some(v),
                                Err(e) => {
                                    expect_form_err(e, false, "apply_fused");
                                    None
                                }
                            });
                            if f_res.is_some() {
                                counters.apply_fused_ok += 1;
                            }
                            let i_res = ref_ivs[a].and_then(|ia| chain.apply_interval(ia).ok());
                            counters.condensed_ops_ok += 1;
                            Some((DagOp::ChainFused(a, chain), f_res, c_res, i_res))
                        }
                        Err(e) => {
                            expect_cond_err(e, false, "apply_condensed");
                            None
                        }
                    }
                }
            };

            if let Some((op, f_opt, c_val, i_opt)) = candidate {
                assert_condensed_invariants(&c_val.report());
                if let Some(f_val) = f_opt {
                    assert_report_invariants(&f_val.report());
                }
                ops.push(op);
                forms.push(f_opt);
                conds.push(c_val);
                ref_ivs.push(i_opt);
            }
        }

        // Prepare one specification interval per live FormN node for margin verification.
        let mut node_specs: Vec<Option<(Interval, Feasibility)>> = vec![None; ops.len()];
        for (idx, f_opt) in forms.iter().enumerate() {
            if let Some(f_val) = f_opt {
                let rep = f_val.report();
                let spec_choice = rng.range_usize(3);
                let (s_lo, s_hi) = match spec_choice {
                    0 => {
                        // Enclosing spec -> DefinitelySatisfied.
                        (
                            rep.lo.saturating_sub(5).max(-MAX_TICK),
                            rep.hi.saturating_add(5).min(MAX_TICK),
                        )
                    }
                    1 => {
                        // Straddling spec (when nonpoint) -> PossiblySatisfied or DefinitelySatisfied.
                        let mid = (i128::from(rep.lo) + i128::from(rep.hi)).div_euclid(2) as i64;
                        (mid, rep.hi.saturating_add(3).min(MAX_TICK))
                    }
                    _ => {
                        // Disjoint spec -> DefinitelyViolated.
                        if rep.hi <= MAX_TICK - 10 {
                            (rep.hi + 2, rep.hi + 8)
                        } else {
                            (rep.lo - 8, rep.lo - 2)
                        }
                    }
                };
                if let Ok(spec) = Interval::new(s_lo, s_hi) {
                    let m = f_val.check_within(spec);
                    match m.feasibility {
                        Feasibility::DefinitelySatisfied => {
                            counters.definitely_satisfied_count += 1
                        }
                        Feasibility::PossiblySatisfied => counters.possibly_satisfied_count += 1,
                        Feasibility::DefinitelyViolated => counters.definitely_violated_count += 1,
                    }
                    node_specs[idx] = Some((spec, m.feasibility));
                }
            }
        }

        // Prepare one pairwise joint-bounds check across two live FormN nodes when available.
        let mut live_spec_nodes: Vec<usize> = Vec::new();
        for (idx, item) in node_specs.iter().enumerate() {
            if item.is_some() {
                live_spec_nodes.push(idx);
            }
        }
        let joint_pair: Option<(usize, Interval, usize, Interval, JointFeasibility)> =
            if live_spec_nodes.len() >= 2 {
                let i_idx = live_spec_nodes[rng.range_usize(live_spec_nodes.len())];
                let k_idx = live_spec_nodes[rng.range_usize(live_spec_nodes.len())];
                let fi = forms[i_idx].expect("live form i");
                let fk = forms[k_idx].expect("live form k");
                let si = node_specs[i_idx].expect("spec i").0;
                let sk = node_specs[k_idx].expect("spec k").0;
                let jv = check_joint_bounds(&[(fi, si), (fk, sk)]).expect("same-ctx joint check");
                counters.joint_checks += 1;
                if matches!(jv, JointFeasibility::DefinitelyInfeasible { .. }) {
                    counters.joint_infeasible_count += 1;
                }
                Some((i_idx, si, k_idx, sk, jv))
            } else {
                None
            };

        // Sample corners and interior rational points and verify EVERY node (zero-skip by construction).
        for sample_idx in 0..samples_per_dag {
            let mut e_vals: Vec<(i128, i128)> = Vec::with_capacity(input_slots);
            for _ in 0..input_slots {
                if sample_idx % 2 == 0 {
                    // Random corner in {-1, +1}.
                    let bit = if (rng.next_u64() & 1) == 0 { -1 } else { 1 };
                    e_vals.push((bit, 1));
                } else {
                    // Random interior rational in {-3/4, -1/2, -1/4, 0, 1/4, 1/2, 3/4}.
                    let num = interior_nums[rng.range_usize(interior_nums.len())];
                    e_vals.push((num, 4));
                }
            }

            let mut exact_vals: Vec<Rat> = Vec::with_capacity(ops.len());
            for (idx, op) in ops.iter().enumerate() {
                let exact = match op {
                    DagOp::Input { slot, lo, hi } => {
                        let (en, ed) = e_vals[*slot];
                        eval_interval_at_e(*lo, *hi, en, ed)
                    }
                    DagOp::Add(a, b) => exact_vals[*a].add(&exact_vals[*b]),
                    DagOp::Sub(a, b) => exact_vals[*a].sub(&exact_vals[*b]),
                    DagOp::Neg(a) => exact_vals[*a].neg(),
                    DagOp::Shift(a, delta) => {
                        exact_vals[*a].add(&Rat::from_i128(i128::from(*delta)))
                    }
                    DagOp::Scale(a, gain) => exact_vals[*a].mul(&Rat::from_i128(i128::from(*gain))),
                    DagOp::LinearComb(terms) => {
                        let mut acc = Rat::from_i128(0);
                        for &(src, g) in terms {
                            acc = acc.add(&exact_vals[src].mul(&Rat::from_i128(i128::from(g))));
                        }
                        acc
                    }
                    DagOp::Mul(a, b) => exact_vals[*a].mul(&exact_vals[*b]),
                    DagOp::Square(a) => exact_vals[*a].mul(&exact_vals[*a]),
                    DagOp::ScaleRational(a, num, den) => {
                        exact_vals[*a].mul(&Rat::from_ratio(i128::from(*num), i128::from(*den)))
                    }
                    DagOp::ScaledDiv(a, b, scale) => exact_vals[*a]
                        .mul(&Rat::from_i128(i128::from(*scale)))
                        .div(&exact_vals[*b]),
                    DagOp::ChainFused(a, chain) => eval_chain_rat(chain, &exact_vals[*a]),
                };

                // 1. CondensedForm soundness.
                let c_rep = conds[idx].report();
                assert!(
                    exact.is_within(c_rep.lo, c_rep.hi),
                    "condensed unsound at node {idx}"
                );
                counters.total_enclosure_checks += 1;

                // 2. FormN soundness + hybrid tightening + margin certification.
                if let Some(f_val) = forms[idx] {
                    let f_rep = f_val.report();
                    assert!(
                        exact.is_within(f_rep.lo, f_rep.hi),
                        "form unsound at node {idx}"
                    );
                    counters.total_enclosure_checks += 1;

                    if let Some(ref_iv) = ref_ivs[idx] {
                        // First confirm independently sound Interval reference encloses exact sample.
                        assert!(
                            exact.is_within(ref_iv.lo(), ref_iv.hi()),
                            "parallel Interval reference unsound at node {idx}"
                        );
                        let tb = f_val.tighten_with(ref_iv);
                        assert!(tb.is_consistent(), "hybrid intersection unexpectedly empty");
                        let tight = tb.tightened.expect("consistent intersection");
                        assert!(
                            exact.is_within(tight.lo(), tight.hi()),
                            "hybrid tightened enclosure unsound at node {idx}"
                        );
                        counters.hybrid_checks += 1;
                    }

                    if let Some((spec, verdict)) = node_specs[idx] {
                        match verdict {
                            Feasibility::DefinitelySatisfied => {
                                assert!(exact.is_within(spec.lo(), spec.hi()));
                            }
                            Feasibility::DefinitelyViolated => {
                                assert!(!exact.is_within(spec.lo(), spec.hi()));
                            }
                            Feasibility::PossiblySatisfied => {}
                        }
                    }
                }

                exact_vals.push(exact);
            }

            if let Some((i_idx, si, k_idx, sk, jv)) = joint_pair {
                let sat_i = exact_vals[i_idx].is_within(si.lo(), si.hi());
                let sat_k = exact_vals[k_idx].is_within(sk.lo(), sk.hi());
                match jv {
                    JointFeasibility::DefinitelyFeasible => {
                        assert!(sat_i && sat_k, "DefinitelyFeasible violated by sample");
                    }
                    JointFeasibility::DefinitelyInfeasible { .. } => {
                        assert!(
                            !(sat_i && sat_k),
                            "DefinitelyInfeasible violated by jointly feasible sample"
                        );
                    }
                    JointFeasibility::Indeterminate => {}
                }
            }
        }
    }
}

#[test]
fn monte_carlo_dag_soundness_form_and_condensed() {
    let mut rng = Rng::new(0x5EED_0200_0000_0001u64);
    let mut counters = McCounters::default();

    // Run across N in {4, 8, 16} with plenty of headroom above every threshold.
    run_monte_carlo_for_dim::<4>(&mut rng, 150, 2, 12, 16, &mut counters);
    run_monte_carlo_for_dim::<8>(&mut rng, 300, 3, 16, 16, &mut counters);
    run_monte_carlo_for_dim::<16>(&mut rng, 650, 4, 22, 16, &mut counters);

    assert!(
        counters.total_enclosure_checks >= 250_000,
        "total_enclosure_checks={} < 250_000",
        counters.total_enclosure_checks
    );
    assert!(
        counters.mul_ok >= 1_000,
        "mul_ok={} < 1_000",
        counters.mul_ok
    );
    assert!(
        counters.square_ok >= 1_000,
        "square_ok={} < 1_000",
        counters.square_ok
    );
    assert!(
        counters.scale_rational_ok >= 1_000,
        "scale_rational_ok={} < 1_000",
        counters.scale_rational_ok
    );
    assert!(
        counters.scaled_affine_div_ok >= 1_000,
        "scaled_affine_div_ok={} < 1_000",
        counters.scaled_affine_div_ok
    );
    assert!(
        counters.apply_fused_ok >= 1_000,
        "apply_fused_ok={} < 1_000",
        counters.apply_fused_ok
    );
    assert!(
        counters.condensed_ops_ok >= 1_000,
        "condensed_ops_ok={} < 1_000",
        counters.condensed_ops_ok
    );
    assert!(
        counters.cond_scale_neg_ok >= 100,
        "cond_scale_neg_ok={} < 100",
        counters.cond_scale_neg_ok
    );
    assert!(
        counters.hybrid_checks >= 1_000,
        "hybrid_checks={} < 1_000",
        counters.hybrid_checks
    );
    assert!(
        counters.joint_checks >= 500,
        "joint_checks={} < 500",
        counters.joint_checks
    );
    assert!(counters.joint_infeasible_count >= 1);
    assert!(counters.definitely_satisfied_count >= 1);
    assert!(counters.possibly_satisfied_count >= 1);
    assert!(counters.definitely_violated_count >= 1);
}

// ---------------------------------------------------------------------------
// Test 3: Adversarial extreme bounds, overflow, parity, and error atomicity.
// ---------------------------------------------------------------------------

#[test]
fn adversarial_extreme_bounds_overflow_parity_and_atomicity() {
    // Zero-skip holds by construction via `.expect(...)` and arbitrary-precision `Rat` fallback.
    let mut extreme_div_checks: usize = 0;
    let mut parity_checks: usize = 0;
    let mut error_atomicity_checks: usize = 0;

    let extrema: [i64; 10] = [
        i64::MIN,
        i64::MAX,
        -MAX_TICK - 1,
        MAX_TICK + 1,
        -MAX_TICK,
        MAX_TICK,
        -(MAX_TICK - 1),
        MAX_TICK - 1,
        -1,
        0,
    ];

    // 1. Torture extrema across ContextN<0>, <1>, <8>, <64>, Interval, and CalibrationChain.
    let ctx0 = ContextN::<0>::new();
    let ctx1 = ContextN::<1>::new();
    let ctx8 = ContextN::<8>::new();
    let ctx64 = ContextN::<64>::new();
    for &v in &extrema {
        let _ = ctx0.observe(v, v);
        let _ = ctx0.observe(v, v.saturating_add(1));
        let _ = ctx1.constant(v);
        let _ = Interval::new(v, v);
        let _ = Interval::point(v);
        let _ = CalibrationStage::OffsetTicks(v).validate();
        let _ = CalibrationStage::IntegerGain(v).validate();
        let _ = CalibrationStage::GainRational { num: v, den: 1 }.validate();
        let _ = CalibrationStage::GainRational { num: 1, den: v }.validate();
    }
    let f8 = ctx8.observe(-MAX_TICK, MAX_TICK).expect("f8");
    let f64 = ctx64.observe(-1, 1).expect("f64");
    for &v in &extrema {
        let _ = f8.scale(v);
        let _ = f8.shift(v);
        let _ = f8.scale_rational(v, 2);
        let _ = f8.scale_rational(2, v);
        let _ = f8.check_upper_bound(v);
        let _ = f8.check_lower_bound(v);
        let _ = f8.check_difference_within(&f8, v);
        let _ = f64.into_condensed().scale(v);
        let _ = f64.into_condensed().shift(v);
        let _ = f64.into_condensed().scale_rational(v, 3);
    }

    // 2. Extreme scaled_affine_div divisors exercising u128::isqrt extremes.
    let extreme_divisors: [(i64, i64); 4] = [
        (999_999_999, 1_000_000_000),
        (1, 1_000_000_000),
        (-1_000_000_000, -1),
        (-1_000_000_000, -999_999_999),
    ];
    let extreme_nums: [(i64, i64); 3] = [(-10, -5), (-3, 4), (5, 10)];
    let extreme_scales: [i64; 3] = [-100, 1, 100];

    for &(dl, dh) in &extreme_divisors {
        for &(nl, nh) in &extreme_nums {
            for &scale in &extreme_scales {
                let dctx = ContextN::<8>::new();
                let num = dctx.observe(nl, nh).expect("num");
                let den = dctx.observe(dl, dh).expect("den");
                let res = num
                    .scaled_affine_div(&den, scale)
                    .expect("extreme div must succeed without panic");
                let rep = res.report();
                assert_report_invariants(&rep);

                let cres = num
                    .into_condensed()
                    .scaled_affine_div(&den.into_condensed(), scale)
                    .expect("extreme cond div");
                let crep = cres.report();
                assert_condensed_invariants(&crep);

                let s_rat = Rat::from_i128(i128::from(scale));
                for &nv in &[nl, nh] {
                    for &dv in &[dl, dh] {
                        let exact = s_rat
                            .mul(&Rat::from_i128(i128::from(nv)))
                            .div(&Rat::from_i128(i128::from(dv)));
                        assert!(exact.is_within(rep.lo, rep.hi));
                        assert!(exact.is_within(crep.lo, crep.hi));
                    }
                }
                extreme_div_checks += 1;
            }
        }
    }

    // 3. Exhaustive odd/even parity combinations across all nonlinear and rational ops.
    let parity_intervals: [(i64, i64); 4] = [
        (2, 4), // even mid2=6, even coeff2=2
        (2, 5), // odd mid2=7, odd coeff2=3
        (3, 5), // even mid2=8, even coeff2=2
        (3, 6), // odd mid2=9, odd coeff2=3
    ];
    let chain = CalibrationChain::<2>::try_from_slice(&[
        CalibrationStage::GainRational { num: 3, den: 5 },
        CalibrationStage::OffsetTicks(1),
    ])
    .expect("chain");

    for &(al, ah) in &parity_intervals {
        for &(bl, bh) in &parity_intervals {
            let pctx = ContextN::<16>::new();
            let a = pctx.observe(al, ah).expect("a");
            let b = pctx.observe(bl, bh).expect("b");

            assert_report_invariants(&a.mul(&b).expect("mul").report());
            assert_report_invariants(&a.square().expect("sq").report());
            assert_report_invariants(&a.scale_rational(3, 4).expect("sr").report());
            assert_report_invariants(&a.scaled_affine_div(&b, 17).expect("div").report());
            assert_report_invariants(&chain.apply_fused(a).expect("fused").report());

            let ca = a.into_condensed();
            let cb = b.into_condensed();
            assert_condensed_invariants(&ca.mul(&cb).expect("cmul").report());
            assert_condensed_invariants(&ca.square().expect("csq").report());
            assert_condensed_invariants(&ca.scale_rational(3, 4).expect("csr").report());
            assert_condensed_invariants(&ca.scaled_affine_div(&cb, 17).expect("cdiv").report());
            assert_condensed_invariants(&chain.apply_condensed(ca).expect("cfused").report());

            parity_checks += 1;
        }
    }

    // 4. Error atomicity across all 7 Error variants.
    let actx = ContextN::<2>::new();
    let other_ctx = ContextN::<2>::new();
    let f0 = actx.observe(100_000, 200_000).expect("f0");
    let f1 = actx.observe(-5, 5).expect("f1");
    let foreign = other_ctx.observe(1, 2).expect("foreign");
    let snap0 = f0.report();
    let snap1 = f1.report();
    assert_eq!(actx.used_slots(), 2);

    let err_cases: [(Result<_, Error>, Error); 7] = [
        (actx.observe(MAX_TICK + 1, MAX_TICK + 1), Error::InputRange),
        (actx.observe(5, 4), Error::Reversed),
        (actx.observe(1, 2), Error::Exhausted),
        (f0.mul(&foreign), Error::ContextMismatch),
        (f0.scale_rational(i64::MIN, 2), Error::ScaleRange),
        (f0.square(), Error::Overflow),
        (f0.scaled_affine_div(&f1, 10), Error::DivisionByZero),
    ];
    for (res, expected) in err_cases {
        assert_eq!(res.err(), Some(expected));
        assert_eq!(actx.used_slots(), 2);
        assert_eq!(f0.report(), snap0);
        assert_eq!(f1.report(), snap1);
        error_atomicity_checks += 1;
    }

    assert_eq!(extreme_div_checks, 36);
    assert_eq!(parity_checks, 16);
    assert_eq!(error_atomicity_checks, 7);
}

// ---------------------------------------------------------------------------
// Test 4: Tightness properties and concrete regression witnesses.
// ---------------------------------------------------------------------------

#[test]
fn tightness_and_regression_witnesses() {
    // 1. Single-slot scale_rational(3, 4) on [0, 1] yields [0, 1], and swept single-slot
    // scale_rational is never wider than outward Interval::scale_rational.
    let ctx = ContextN::<8>::new();
    let unit = ctx.observe(0, 1).expect("[0, 1]");
    let scaled = unit.scale_rational(3, 4).expect("3/4").report();
    assert_eq!((scaled.lo, scaled.hi), (0, 1));

    for lo in -4i64..=4 {
        for hi in lo..=4 {
            for num in -5i64..=5 {
                for den in [-4i64, -3, -2, -1, 1, 2, 3, 4] {
                    let sctx = ContextN::<4>::new();
                    let f = sctx.observe(lo, hi).expect("f");
                    let fr = f.scale_rational(num, den).expect("f sr").report();
                    let iv = Interval::new(lo, hi)
                        .expect("iv")
                        .scale_rational(num, den)
                        .expect("iv sr");
                    assert_eq!((fr.lo, fr.hi), (iv.lo(), iv.hi()));
                }
            }
        }
    }

    // 2. 3-stage apply_fused witness + deterministic sweep of multi-stage chains.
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

    let wctx1 = ContextN::<4>::new();
    let wf = witness_chain
        .apply_fused(wctx1.observe(417, 2475).expect("wx"))
        .expect("fused")
        .report();
    let wctx2 = ContextN::<4>::new();
    let ws = witness_chain
        .apply_form(wctx2.observe(417, 2475).expect("wx"))
        .expect("seq")
        .report();
    assert_eq!((wf.lo, wf.hi), (-13, -12));
    assert_eq!((ws.lo, ws.hi), (-14, -12));
    assert!(wf.width() < ws.width());

    let mut rng = Rng::new(0x5EED_0200_0000_0004u64);
    let mut strictly_tighter_chains = 0usize;
    for _ in 0..200 {
        let chain = build_random_chain(&mut rng);
        let lo = rng.range_i64(-500, 500);
        let hi = lo + rng.range_i64(1, 500);
        let c1 = ContextN::<8>::new();
        let c2 = ContextN::<8>::new();
        let f1 = c1.observe(lo, hi).expect("f1");
        let f2 = c2.observe(lo, hi).expect("f2");
        if let (Ok(r_fused), Ok(r_seq)) = (chain.apply_fused(f1), chain.apply_form(f2)) {
            let rf = r_fused.report();
            let rs = r_seq.report();
            assert!(rf.width() <= rs.width());
            assert!(rf.lo >= rs.lo && rf.hi <= rs.hi);
            if rf.width() < rs.width() {
                strictly_tighter_chains += 1;
            }
        }
    }
    assert!(strictly_tighter_chains >= 20);

    // 3. Negative-ratio outward Interval::scaled_div and RatioReading large-drift witness.
    assert_eq!(
        Interval::new(-7, -5)
            .expect("n")
            .div(Interval::new(2, 3).expect("d"))
            .expect("div"),
        Interval::new(-4, -1).expect("-4..-1")
    );
    assert_eq!(
        Interval::new(5, 7)
            .expect("n")
            .div(Interval::new(-3, -2).expect("d"))
            .expect("div"),
        Interval::new(-4, -1).expect("-4..-1")
    );
    assert_eq!(
        Interval::new(-7, -5)
            .expect("n")
            .div(Interval::new(-3, -2).expect("d"))
            .expect("div"),
        Interval::new(1, 4).expect("1..4")
    );

    let rctx = ContextN::<8>::new();
    let z = rctx.observe(-50, 50).expect("z");
    let ref_r = rctx.observe(10, 12).expect("ref").add(&z).expect("ref+z");
    let sig_r = rctx.observe(5, 6).expect("sig").add(&z).expect("sig+z");
    let rr = RatioReading::compute(&sig_r, &ref_r, &z, 1000).expect("large drift ratio");
    assert_eq!((rr.ratio.report().lo, rr.ratio.report().hi), (404, 600));
    assert_eq!(rr.comparison, None);

    // 4. square never wider than mul(x, x) and strictly tighter on correlated 2-slot witness.
    let sctx = ContextN::<8>::new();
    let s0 = sctx.observe(0, 4).expect("s0");
    let s1 = sctx.observe(0, 6).expect("s1");
    let sum = s0.add(&s1).expect("s0+s1");
    let sq_r = sum.square().expect("sq").report();
    let mm_r = sum.mul(&sum).expect("mul").report();
    assert!(sq_r.width() < mm_r.width());
    assert!(sq_r.lo >= mm_r.lo && sq_r.hi <= mm_r.hi);

    // 5. Correlated self-ratio 1000 * x / x on [100, 104]: width 2 vs naive 79.
    let dctx = ContextN::<4>::new();
    let dx = dctx.observe(100, 104).expect("dx");
    let self_q = dx.scaled_affine_div(&dx, 1000).expect("1000*x/x").report();
    let naive_q = Interval::new(100, 104)
        .expect("iv")
        .scaled_div(Interval::new(100, 104).expect("iv"), 1000)
        .expect("naive");
    assert_eq!((self_q.lo, self_q.hi), (999, 1001));
    assert_eq!((naive_q.lo(), naive_q.hi()), (961, 1040));
    assert_eq!(self_q.width(), 2);
    assert_eq!(naive_q.width(), 79);

    // 6. check_joint_bounds detects correlated pairwise infeasibility missed per-variable.
    let jctx = ContextN::<4>::new();
    let jz = jctx.observe(0, 20).expect("jz");
    let ja = jctx.constant(105).expect("105").sub(&jz).expect("ja");
    let jb = jctx.constant(100).expect("100").sub(&jz).expect("jb");
    let spec_a = Interval::new(90, 92).expect("90..92");
    let spec_b = Interval::new(95, 98).expect("95..98");
    assert_eq!(
        ja.check_within(spec_a).feasibility,
        Feasibility::PossiblySatisfied
    );
    assert_eq!(
        jb.check_within(spec_b).feasibility,
        Feasibility::PossiblySatisfied
    );
    assert_eq!(
        check_joint_bounds(&[(ja, spec_a), (jb, spec_b)]).expect("joint"),
        JointFeasibility::DefinitelyInfeasible {
            primary: 0,
            secondary: Some(1),
        }
    );
}
