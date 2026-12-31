//! Deterministic `#![no_std]` fixed-point and rational sensor-calibration
//! pipelines, algebraic chain composition, and correlated multi-channel
//! reading helpers.

use crate::hybrid::{Interval, MarginReport, TightenedBounds};
use crate::nonlinear::{enclose_rational_doubled, lin_parity_wide, CondensedForm};
use crate::{in_tick_range, Error, FormN, ReportN, SensitivityEntry, MAX_TICK};

const MAX_TICK_WIDE: i128 = MAX_TICK as i128;

fn gcd_u128(mut a: u128, mut b: u128) -> u128 {
    while b != 0 {
        let r = a % b;
        a = b;
        b = r;
    }
    a
}

fn reduce_rat(num: i128, den: i128) -> Result<(i128, i128), Error> {
    if den == 0 {
        return Err(Error::DivisionByZero);
    }
    let (n, d) = if den < 0 {
        (
            num.checked_neg().ok_or(Error::Overflow)?,
            den.checked_neg().ok_or(Error::Overflow)?,
        )
    } else {
        (num, den)
    };
    if n == 0 {
        return Ok((0, 1));
    }
    let g = gcd_u128(n.unsigned_abs(), d.unsigned_abs());
    let g_i = i128::try_from(g).map_err(|_| Error::Overflow)?;
    Ok((n / g_i, d / g_i))
}

fn mul_rat(lhs: (i128, i128), rhs: (i128, i128)) -> Result<(i128, i128), Error> {
    let (n1, d1) = lhs;
    let (n2, d2) = rhs;
    if n1 == 0 || n2 == 0 {
        return Ok((0, 1));
    }
    let g1 = i128::try_from(gcd_u128(n1.unsigned_abs(), d2.unsigned_abs()))
        .map_err(|_| Error::Overflow)?;
    let g2 = i128::try_from(gcd_u128(n2.unsigned_abs(), d1.unsigned_abs()))
        .map_err(|_| Error::Overflow)?;
    let num = (n1 / g1).checked_mul(n2 / g2).ok_or(Error::Overflow)?;
    let den = (d1 / g2).checked_mul(d2 / g1).ok_or(Error::Overflow)?;
    reduce_rat(num, den)
}

fn add_rat(lhs: (i128, i128), rhs: (i128, i128)) -> Result<(i128, i128), Error> {
    let (n1, d1) = lhs;
    let (n2, d2) = rhs;
    if n1 == 0 {
        return Ok((n2, d2));
    }
    if n2 == 0 {
        return Ok((n1, d1));
    }
    let g = i128::try_from(gcd_u128(d1.unsigned_abs(), d2.unsigned_abs()))
        .map_err(|_| Error::Overflow)?;
    let d1_red = d1 / g;
    let d2_red = d2 / g;
    let den = d1_red.checked_mul(d2).ok_or(Error::Overflow)?;
    let t1 = n1.checked_mul(d2_red).ok_or(Error::Overflow)?;
    let t2 = n2.checked_mul(d1_red).ok_or(Error::Overflow)?;
    let num = t1.checked_add(t2).ok_or(Error::Overflow)?;
    reduce_rat(num, den)
}

fn apply_rational_affine_to_coords<const N: usize>(
    m_x: i64,
    c_x: &[i64; N],
    err2_x: i64,
    a: i128,
    b: i128,
    c: i128,
    d: i128,
) -> Result<(i128, [i128; N], i128), Error> {
    let mut q = [0i128; N];
    let mut rem_b: i128 = 0;
    for j in 0..N {
        let p_j = a.checked_mul(i128::from(c_x[j])).ok_or(Error::Overflow)?;
        let q_j = p_j / b;
        let qb = q_j.checked_mul(b).ok_or(Error::Overflow)?;
        let r_j = p_j.checked_sub(qb).ok_or(Error::Overflow)?;
        q[j] = q_j;
        let abs_r = r_j.checked_abs().ok_or(Error::Overflow)?;
        rem_b = rem_b.checked_add(abs_r).ok_or(Error::Overflow)?;
    }

    let abs_a = a.checked_abs().ok_or(Error::Overflow)?;
    let anon_rem = abs_a
        .checked_mul(i128::from(err2_x))
        .ok_or(Error::Overflow)?;
    rem_b = rem_b.checked_add(anon_rem).ok_or(Error::Overflow)?;

    let g = i128::try_from(gcd_u128(b.unsigned_abs(), d.unsigned_abs()))
        .map_err(|_| Error::Overflow)?;
    let scale_b = d / g;
    let scale_d = b / g;
    let lcm_bd = scale_d.checked_mul(d).ok_or(Error::Overflow)?;

    let amx = a.checked_mul(i128::from(m_x)).ok_or(Error::Overflow)?;
    let c2 = c.checked_mul(2).ok_or(Error::Overflow)?;
    let center = amx
        .checked_mul(scale_b)
        .ok_or(Error::Overflow)?
        .checked_add(c2.checked_mul(scale_d).ok_or(Error::Overflow)?)
        .ok_or(Error::Overflow)?;
    let rem_l = rem_b.checked_mul(scale_b).ok_or(Error::Overflow)?;
    let lo_num = center.checked_sub(rem_l).ok_or(Error::Overflow)?;
    let hi_num = center.checked_add(rem_l).ok_or(Error::Overflow)?;

    let parity = lin_parity_wide(&q);
    let (mid2_new, err2_new) = enclose_rational_doubled(lo_num, hi_num, lcm_bd, parity)?;
    Ok((mid2_new, q, err2_new))
}

fn apply_affine_transfer_interval(
    input: Interval,
    gain_num: i64,
    gain_den: i64,
    offset_ticks: i64,
) -> Result<Interval, Error> {
    if gain_den == 0 {
        return Err(Error::DivisionByZero);
    }
    if !in_tick_range(gain_num) || !in_tick_range(gain_den) {
        return Err(Error::ScaleRange);
    }
    if !in_tick_range(offset_ticks) {
        return Err(Error::InputRange);
    }
    let (n, d) = reduce_rat(i128::from(gain_num), i128::from(gain_den))?;
    let p0 = i128::from(input.lo())
        .checked_mul(n)
        .ok_or(Error::Overflow)?;
    let p1 = i128::from(input.hi())
        .checked_mul(n)
        .ok_or(Error::Overflow)?;
    let (p_min, p_max) = if p0 <= p1 { (p0, p1) } else { (p1, p0) };

    let off = i128::from(offset_ticks);
    let lo = p_min
        .div_euclid(d)
        .checked_add(off)
        .ok_or(Error::Overflow)?;
    let neg_max = p_max.checked_neg().ok_or(Error::Overflow)?;
    let hi = neg_max
        .div_euclid(d)
        .checked_neg()
        .ok_or(Error::Overflow)?
        .checked_add(off)
        .ok_or(Error::Overflow)?;

    if lo < -MAX_TICK_WIDE || hi > MAX_TICK_WIDE {
        return Err(Error::Overflow);
    }
    Interval::new(lo as i64, hi as i64)
}

/// One deterministic fixed-point or rational calibration stage.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CalibrationStage {
    /// Adds a constant integer offset `offset_ticks` in
    /// `[-1_000_000_000, 1_000_000_000]`.
    OffsetTicks(i64),
    /// Multiplies by an exact integer gain in
    /// `[-1_000_000_000, 1_000_000_000]`.
    IntegerGain(i64),
    /// Multiplies by an exact rational `num / den`.
    GainRational {
        /// Numerator in `[-1_000_000_000, 1_000_000_000]`.
        num: i64,
        /// Nonzero denominator in `[-1_000_000_000, 1_000_000_000]`.
        den: i64,
    },
    /// Applies `(gain_num / gain_den) * x + offset_ticks` in one fused pass.
    AffineTransfer {
        /// Gain numerator in `[-1_000_000_000, 1_000_000_000]`.
        gain_num: i64,
        /// Nonzero gain denominator in `[-1_000_000_000, 1_000_000_000]`.
        gain_den: i64,
        /// Integer offset in `[-1_000_000_000, 1_000_000_000]`.
        offset_ticks: i64,
    },
}

impl CalibrationStage {
    /// Validates stage parameters without applying the stage.
    ///
    /// Precedence on error: [`Error::DivisionByZero`] for `den == 0`, then
    /// [`Error::ScaleRange`] for out-of-range gains or denominators, then
    /// [`Error::InputRange`] for out-of-range offsets.
    pub fn validate(&self) -> Result<(), Error> {
        match *self {
            Self::OffsetTicks(offset) => {
                if !in_tick_range(offset) {
                    return Err(Error::InputRange);
                }
            }
            Self::IntegerGain(gain) => {
                if !in_tick_range(gain) {
                    return Err(Error::ScaleRange);
                }
            }
            Self::GainRational { num, den } => {
                if den == 0 {
                    return Err(Error::DivisionByZero);
                }
                if !in_tick_range(num) || !in_tick_range(den) {
                    return Err(Error::ScaleRange);
                }
            }
            Self::AffineTransfer {
                gain_num,
                gain_den,
                offset_ticks,
            } => {
                if gain_den == 0 {
                    return Err(Error::DivisionByZero);
                }
                if !in_tick_range(gain_num) || !in_tick_range(gain_den) {
                    return Err(Error::ScaleRange);
                }
                if !in_tick_range(offset_ticks) {
                    return Err(Error::InputRange);
                }
            }
        }
        Ok(())
    }
}

/// Fixed-capacity sequence of up to `K` validated [`CalibrationStage`] steps
/// with zero heap allocation.
///
/// Equality compares strictly the active stage slice (`self.stages() ==
/// other.stages()`).
#[derive(Debug, Clone, Copy)]
pub struct CalibrationChain<const K: usize> {
    stages: [CalibrationStage; K],
    len: usize,
}

impl<const K: usize> Default for CalibrationChain<K> {
    fn default() -> Self {
        Self::new()
    }
}

impl<const K: usize> PartialEq for CalibrationChain<K> {
    fn eq(&self, other: &Self) -> bool {
        self.stages() == other.stages()
    }
}

impl<const K: usize> Eq for CalibrationChain<K> {}

impl<const K: usize> CalibrationChain<K> {
    /// Creates an empty calibration chain with capacity `K`.
    pub const fn new() -> Self {
        Self {
            stages: [CalibrationStage::OffsetTicks(0); K],
            len: 0,
        }
    }

    /// Constructs a chain by validating every stage in `stages`.
    ///
    /// Precedence on error: stage validation errors first, then
    /// [`Error::Exhausted`] when `stages.len() > K`.
    pub fn try_from_slice(stages: &[CalibrationStage]) -> Result<Self, Error> {
        for stage in stages {
            stage.validate()?;
        }
        if stages.len() > K {
            return Err(Error::Exhausted);
        }
        let mut chain = Self::new();
        for &stage in stages {
            chain.stages[chain.len] = stage;
            chain.len += 1;
        }
        Ok(chain)
    }

    /// Appends one validated stage to the chain without mutating on error.
    ///
    /// Precedence on error: stage validation errors first, then
    /// [`Error::Exhausted`] when `self.len() == K`.
    pub fn push(&mut self, stage: CalibrationStage) -> Result<(), Error> {
        stage.validate()?;
        if self.len >= K {
            return Err(Error::Exhausted);
        }
        self.stages[self.len] = stage;
        self.len += 1;
        Ok(())
    }

    /// Returns the number of active stages in this chain.
    #[inline]
    pub const fn len(&self) -> usize {
        self.len
    }

    /// Returns `true` when this chain contains zero stages.
    #[inline]
    pub const fn is_empty(&self) -> bool {
        self.len == 0
    }

    /// Returns the compile-time stage capacity `K`.
    #[inline]
    pub const fn capacity(&self) -> usize {
        K
    }

    /// Returns the slice of active stages in execution order.
    #[inline]
    pub fn stages(&self) -> &[CalibrationStage] {
        &self.stages[..self.len]
    }

    fn fold_rational(&self) -> Result<(i128, i128, i128, i128), Error> {
        let mut a: i128 = 1;
        let mut b: i128 = 1;
        let mut c: i128 = 0;
        let mut d: i128 = 1;

        for &stage in self.stages() {
            match stage {
                CalibrationStage::OffsetTicks(off) => {
                    let (nc, nd) = add_rat((c, d), (i128::from(off), 1))?;
                    c = nc;
                    d = nd;
                }
                CalibrationStage::IntegerGain(g) => {
                    let factor = (i128::from(g), 1);
                    let (na, nb) = mul_rat((a, b), factor)?;
                    let (nc, nd) = mul_rat((c, d), factor)?;
                    a = na;
                    b = nb;
                    c = nc;
                    d = nd;
                }
                CalibrationStage::GainRational { num, den } => {
                    let factor = reduce_rat(i128::from(num), i128::from(den))?;
                    let (na, nb) = mul_rat((a, b), factor)?;
                    let (nc, nd) = mul_rat((c, d), factor)?;
                    a = na;
                    b = nb;
                    c = nc;
                    d = nd;
                }
                CalibrationStage::AffineTransfer {
                    gain_num,
                    gain_den,
                    offset_ticks,
                } => {
                    let factor = reduce_rat(i128::from(gain_num), i128::from(gain_den))?;
                    let (na, nb) = mul_rat((a, b), factor)?;
                    let (mc, md) = mul_rat((c, d), factor)?;
                    let (nc, nd) = add_rat((mc, md), (i128::from(offset_ticks), 1))?;
                    a = na;
                    b = nb;
                    c = nc;
                    d = nd;
                }
            }
        }
        Ok((a, b, c, d))
    }

    /// Algebraically folds all active stages into a single exact
    /// [`CalibrationStage::AffineTransfer`] when representable.
    ///
    /// Returns:
    /// - `Err(Error::Overflow)` when `i128` folding overflows, the reduced
    ///   gain `(gain_num, gain_den)` falls outside `[-MAX_TICK, MAX_TICK]`, or
    ///   the folded offset magnitude exceeds `MAX_TICK` (checked before
    ///   non-integer offset detection);
    /// - `Ok(None)` when the reduced gain and offset magnitude are in range
    ///   but the exact folded offset is non-integer (call [`Self::apply_fused`]
    ///   to evaluate exact rational offsets natively);
    /// - `Ok(Some(CalibrationStage::AffineTransfer { .. }))` when the exact
    ///   folded stage fits cleanly in tick-bounded integer parameters.
    pub fn compose_exact(&self) -> Result<Option<CalibrationStage>, Error> {
        let (a, b, c, d) = self.fold_rational()?;
        let abs_a = a.checked_abs().ok_or(Error::Overflow)?;
        if abs_a > MAX_TICK_WIDE || b > MAX_TICK_WIDE {
            return Err(Error::Overflow);
        }
        let abs_c = c.checked_abs().ok_or(Error::Overflow)?;
        let max_c = MAX_TICK_WIDE.checked_mul(d).ok_or(Error::Overflow)?;
        if abs_c > max_c {
            return Err(Error::Overflow);
        }
        if d != 1 {
            return Ok(None);
        }
        Ok(Some(CalibrationStage::AffineTransfer {
            gain_num: a as i64,
            gain_den: b as i64,
            offset_ticks: c as i64,
        }))
    }

    /// Applies every active stage sequentially to `input`.
    ///
    /// Each [`CalibrationStage::AffineTransfer`] performs single-pass fused
    /// gain-and-offset rounding with truncation-toward-zero slot weights.
    ///
    /// Unlike single-step operations and [`Self::apply_fused`], multi-stage
    /// sequential evaluation is not slot-atomic on error: if an earlier
    /// rational stage allocates a rounding residual slot and a later stage
    /// returns [`Error::Overflow`] or [`Error::Exhausted`], the earlier slot
    /// remains consumed in the owning [`crate::ContextN`]. Because each stage
    /// rounds immediately, `apply_form` can still succeed on long chains of
    /// large coprime denominators where [`Self::apply_fused`] overflows `i128`
    /// while folding the exact composite rational.
    pub fn apply_form<'ctx, const N: usize>(
        &self,
        input: FormN<'ctx, N>,
    ) -> Result<FormN<'ctx, N>, Error> {
        let mut cur = input;
        for &stage in self.stages() {
            cur = match stage {
                CalibrationStage::OffsetTicks(off) => cur.shift(off)?,
                CalibrationStage::IntegerGain(g) => cur.scale(g)?,
                CalibrationStage::GainRational { num, den } => cur.scale_rational(num, den)?,
                CalibrationStage::AffineTransfer {
                    gain_num,
                    gain_den,
                    offset_ticks,
                } => {
                    let (a, b) = reduce_rat(i128::from(gain_num), i128::from(gain_den))?;
                    let (mid2_new, q, err2_new) = apply_rational_affine_to_coords(
                        cur.mid2_raw(),
                        cur.coeff2_raw(),
                        0,
                        a,
                        b,
                        i128::from(offset_ticks),
                        1,
                    )?;
                    FormN::from_wide_with_error(cur.ctx_ref(), mid2_new, q, err2_new)?
                }
            };
        }
        Ok(cur)
    }

    /// Algebraically folds the entire chain in exact `i128` rational form
    /// `(A / B) * x + (C / D)` and rounds **once** into at most one fresh
    /// noise slot.
    ///
    /// This method is slot-atomic: on any error, no context slot is consumed.
    /// Because folding multiplies denominators across stages in exact `i128`,
    /// long chains of large coprime denominators may return [`Error::Overflow`]
    /// even when stage-by-stage [`Self::apply_form`] succeeds.
    pub fn apply_fused<'ctx, const N: usize>(
        &self,
        input: FormN<'ctx, N>,
    ) -> Result<FormN<'ctx, N>, Error> {
        if self.is_empty() {
            return Ok(input);
        }
        let (a, b, c, d) = self.fold_rational()?;
        let (mid2_new, q, err2_new) =
            apply_rational_affine_to_coords(input.mid2_raw(), input.coeff2_raw(), 0, a, b, c, d)?;
        FormN::from_wide_with_error(input.ctx_ref(), mid2_new, q, err2_new)
    }

    /// Applies every active stage sequentially to a [`CondensedForm`] without
    /// consuming any context slots across arbitrary chain lengths `K`.
    pub fn apply_condensed<'ctx, const N: usize>(
        &self,
        input: CondensedForm<'ctx, N>,
    ) -> Result<CondensedForm<'ctx, N>, Error> {
        let mut cur = input;
        for &stage in self.stages() {
            cur = match stage {
                CalibrationStage::OffsetTicks(off) => cur.shift(off)?,
                CalibrationStage::IntegerGain(g) => cur.scale(g)?,
                CalibrationStage::GainRational { num, den } => cur.scale_rational(num, den)?,
                CalibrationStage::AffineTransfer {
                    gain_num,
                    gain_den,
                    offset_ticks,
                } => {
                    let (a, b) = reduce_rat(i128::from(gain_num), i128::from(gain_den))?;
                    let (mid2_new, q, err2_new) = apply_rational_affine_to_coords(
                        cur.mid2_raw(),
                        cur.coeff2_raw(),
                        cur.err2_raw(),
                        a,
                        b,
                        i128::from(offset_ticks),
                        1,
                    )?;
                    CondensedForm::from_wide_condensed(cur.ctx_ref(), mid2_new, q, err2_new)?
                }
            };
        }
        Ok(cur)
    }

    /// Evaluates the chain over an [`Interval`] using sound outward integer
    /// rounding at every stage.
    pub fn apply_interval(&self, input: Interval) -> Result<Interval, Error> {
        let mut cur = input;
        for &stage in self.stages() {
            cur = match stage {
                CalibrationStage::OffsetTicks(off) => cur.add(Interval::point(off)?)?,
                CalibrationStage::IntegerGain(g) => cur.scale(g)?,
                CalibrationStage::GainRational { num, den } => cur.scale_rational(num, den)?,
                CalibrationStage::AffineTransfer {
                    gain_num,
                    gain_den,
                    offset_ticks,
                } => apply_affine_transfer_interval(cur, gain_num, gain_den, offset_ticks)?,
            };
        }
        Ok(cur)
    }

    /// Runs [`Self::apply_fused`] on `input` and certifies the result against
    /// `spec`, bundling the report, dominant sensitivity slot, active slot
    /// count, and specification margin certificate.
    ///
    /// Note that when `apply_fused` allocates a synthetic rounding residual
    /// slot, `dominant_slot` and `margin.worst_case_corner` include that
    /// residual slot alongside source observation slots.
    pub fn audit_with_spec<'ctx, const N: usize>(
        &self,
        input: FormN<'ctx, N>,
        spec: Interval,
    ) -> Result<PipelineReport<N>, Error> {
        let output = self.apply_fused(input)?;
        let report = output.report();
        let dominant_slot = report.dominant_slot();
        let active_slots = report.active_slot_count();
        let margin = output.check_within(spec);
        Ok(PipelineReport {
            report,
            dominant_slot,
            active_slots,
            margin,
        })
    }
}

/// Combined calibration output, sensitivity summary, and specification margin
/// certificate produced by [`CalibrationChain::audit_with_spec`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct PipelineReport<const N: usize> {
    /// Detached enclosure report of the fused pipeline output.
    pub report: ReportN<N>,
    /// Active slot with largest noise weight (may be a synthetic rounding slot
    /// if the chain introduced rounding error).
    pub dominant_slot: Option<SensitivityEntry>,
    /// Total count of active noise slots in `report`.
    pub active_slots: usize,
    /// Specification margin certificate against the target `spec` interval.
    pub margin: MarginReport<N>,
}

/// Correlated two-channel differential calibration result with optional naive
/// interval comparison.
///
/// `comparison` is `Some(TightenedBounds)` whenever the independently sound
/// naive interval evaluation stays within `[-1_000_000_000, 1_000_000_000]`,
/// and `None` when naive interval blowup overflows even though the correlated
/// affine result succeeds.
#[derive(Clone, Copy)]
pub struct DifferentialReading<'ctx, const N: usize> {
    /// Correlated difference `(left_raw - shared_offset) - (right_raw - shared_offset)`
    /// (optionally passed through a shared [`CalibrationChain`]).
    pub difference: FormN<'ctx, N>,
    /// Optional hybrid comparison against the independently sound naive
    /// interval evaluation of the same expression.
    pub comparison: Option<TightenedBounds>,
}

impl<'ctx, const N: usize> DifferentialReading<'ctx, N> {
    /// Computes the correlated differential reading
    /// `(left_raw - shared_offset) - (right_raw - shared_offset)`.
    ///
    /// Returns [`Error::ContextMismatch`] if the three forms do not share the
    /// same [`crate::ContextN`], or [`Error::Overflow`] if the correlated
    /// affine arithmetic exceeds the tick cap. If only the naive interval
    /// comparison overflows, the call still succeeds with `comparison: None`.
    pub fn compute(
        left_raw: &FormN<'ctx, N>,
        right_raw: &FormN<'ctx, N>,
        shared_offset: &FormN<'ctx, N>,
    ) -> Result<Self, Error> {
        let owner = left_raw.ctx_ref();
        if !core::ptr::eq(owner, right_raw.ctx_ref())
            || !core::ptr::eq(owner, shared_offset.ctx_ref())
        {
            return Err(Error::ContextMismatch);
        }

        let cal_left = left_raw.sub(shared_offset)?;
        let cal_right = right_raw.sub(shared_offset)?;
        let difference = cal_left.sub(&cal_right)?;

        let naive_ref = left_raw
            .interval()
            .sub(shared_offset.interval())
            .and_then(|l| {
                right_raw
                    .interval()
                    .sub(shared_offset.interval())
                    .and_then(|r| l.sub(r))
            })
            .ok();
        let comparison = naive_ref.map(|reference| difference.tighten_with(reference));

        Ok(Self {
            difference,
            comparison,
        })
    }

    /// Computes the correlated differential reading after subtracting
    /// `shared_offset` and applying `chain` to both channels via
    /// [`CalibrationChain::apply_fused`].
    ///
    /// If the naive interval evaluation overflows while the correlated affine
    /// path succeeds, returns `Ok` with `comparison: None`.
    ///
    /// This multi-step helper is not slot-atomic across channels on error: if
    /// the left channel allocates a rounding residual slot and the right
    /// channel or final subtraction returns [`Error::Overflow`] or
    /// [`Error::Exhausted`], the left channel's slot remains consumed in the
    /// owning [`crate::ContextN`].
    pub fn compute_with_chain<const K: usize>(
        left_raw: &FormN<'ctx, N>,
        right_raw: &FormN<'ctx, N>,
        shared_offset: &FormN<'ctx, N>,
        chain: &CalibrationChain<K>,
    ) -> Result<Self, Error> {
        let owner = left_raw.ctx_ref();
        if !core::ptr::eq(owner, right_raw.ctx_ref())
            || !core::ptr::eq(owner, shared_offset.ctx_ref())
        {
            return Err(Error::ContextMismatch);
        }

        let cal_left = chain.apply_fused(left_raw.sub(shared_offset)?)?;
        let cal_right = chain.apply_fused(right_raw.sub(shared_offset)?)?;
        let difference = cal_left.sub(&cal_right)?;

        let naive_ref = left_raw
            .interval()
            .sub(shared_offset.interval())
            .and_then(|l| chain.apply_interval(l))
            .and_then(|cl| {
                right_raw
                    .interval()
                    .sub(shared_offset.interval())
                    .and_then(|r| chain.apply_interval(r))
                    .and_then(|cr| cl.sub(cr))
            })
            .ok();
        let comparison = naive_ref.map(|reference| difference.tighten_with(reference));

        Ok(Self {
            difference,
            comparison,
        })
    }
}

/// Correlated ratiometric calibration result with optional naive interval
/// comparison.
///
/// `comparison` is `Some(TightenedBounds)` when the independently sound naive
/// interval evaluation succeeds, and `None` when large shared drift causes the
/// naive interval denominator to straddle zero or overflow while the
/// correlated affine denominator stays bounded away from zero.
#[derive(Clone, Copy)]
pub struct RatioReading<'ctx, const N: usize> {
    /// Correlated ratio `scale * (signal_raw - zero_offset) / (reference_raw - zero_offset)`.
    pub ratio: FormN<'ctx, N>,
    /// Optional hybrid comparison against the independently sound outward-rounded
    /// naive interval evaluation of the same expression.
    pub comparison: Option<TightenedBounds>,
}

impl<'ctx, const N: usize> RatioReading<'ctx, N> {
    /// Computes `scale * (signal_raw - zero_offset) / (reference_raw - zero_offset)`
    /// via [`FormN::scaled_affine_div`].
    ///
    /// Precedence on error: [`Error::ContextMismatch`] across all three forms,
    /// then [`Error::ScaleRange`] on `scale`, then errors from correlated
    /// subtraction and [`FormN::scaled_affine_div`] (including
    /// [`Error::DivisionByZero`] when the correlated denominator contains zero).
    ///
    /// When the correlated affine ratio succeeds but the naive interval
    /// reference fails (for example because large shared drift makes the naive
    /// denominator straddle zero or overflow), returns `Ok` with
    /// `comparison: None`.
    pub fn compute(
        signal_raw: &FormN<'ctx, N>,
        reference_raw: &FormN<'ctx, N>,
        zero_offset: &FormN<'ctx, N>,
        scale: i64,
    ) -> Result<Self, Error> {
        let owner = signal_raw.ctx_ref();
        if !core::ptr::eq(owner, reference_raw.ctx_ref())
            || !core::ptr::eq(owner, zero_offset.ctx_ref())
        {
            return Err(Error::ContextMismatch);
        }
        if !in_tick_range(scale) {
            return Err(Error::ScaleRange);
        }

        let num = signal_raw.sub(zero_offset)?;
        let den = reference_raw.sub(zero_offset)?;
        let ratio = num.scaled_affine_div(&den, scale)?;

        let naive_ref = signal_raw
            .interval()
            .sub(zero_offset.interval())
            .and_then(|n| {
                reference_raw
                    .interval()
                    .sub(zero_offset.interval())
                    .and_then(|d| n.scaled_div(d, scale))
            })
            .ok();
        let comparison = naive_ref.map(|reference| ratio.tighten_with(reference));

        Ok(Self { ratio, comparison })
    }
}
