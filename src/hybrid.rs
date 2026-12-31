//! Bounded exact interval arithmetic, hybrid interval-affine tightening,
//! single-slot domain contraction, and zero-allocation margin certification.

use crate::nonlinear::{CondensedForm, CondensedReport};
use crate::{in_tick_range, ContextN, Error, FormN, ReportN, MAX_TICK};

fn gcd_u128(mut a: u128, mut b: u128) -> u128 {
    while b != 0 {
        let r = a % b;
        a = b;
        b = r;
    }
    a
}

fn bounded_interval_from_wide(lo: i128, hi: i128) -> Result<Interval, Error> {
    let cap = i128::from(MAX_TICK);
    if lo < -cap || hi > cap || lo > hi {
        return Err(Error::Overflow);
    }
    let lo_i64 = i64::try_from(lo).map_err(|_| Error::Overflow)?;
    let hi_i64 = i64::try_from(hi).map_err(|_| Error::Overflow)?;
    Ok(Interval {
        lo: lo_i64,
        hi: hi_i64,
    })
}

/// Bounded exact integer-tick interval `[lo, hi]` with endpoints in
/// `[-1_000_000_000, 1_000_000_000]`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Interval {
    lo: i64,
    hi: i64,
}

impl Interval {
    /// Constructs a bounded interval `[lo, hi]`.
    ///
    /// Precedence on error: [`Error::InputRange`] if either endpoint falls
    /// outside `[-1_000_000_000, 1_000_000_000]`, then [`Error::Reversed`] if
    /// `lo > hi`.
    pub fn new(lo: i64, hi: i64) -> Result<Self, Error> {
        if !in_tick_range(lo) || !in_tick_range(hi) {
            return Err(Error::InputRange);
        }
        if lo > hi {
            return Err(Error::Reversed);
        }
        Ok(Self { lo, hi })
    }

    /// Constructs a degenerate point interval `[value, value]`.
    ///
    /// Returns [`Error::InputRange`] if `value` lies outside
    /// `[-1_000_000_000, 1_000_000_000]`.
    pub fn point(value: i64) -> Result<Self, Error> {
        Self::new(value, value)
    }

    /// Returns the lower endpoint in ticks.
    #[inline]
    pub const fn lo(&self) -> i64 {
        self.lo
    }

    /// Returns the upper endpoint in ticks.
    #[inline]
    pub const fn hi(&self) -> i64 {
        self.hi
    }

    /// Returns the interval width `hi - lo` in ticks.
    #[inline]
    pub const fn width(&self) -> i64 {
        self.hi.saturating_sub(self.lo)
    }

    /// Returns `true` if `tick` lies in `[self.lo(), self.hi()]`.
    #[inline]
    pub const fn contains(&self, tick: i64) -> bool {
        self.lo <= tick && tick <= self.hi
    }

    /// Returns `true` if every tick in `other` lies in `self`.
    #[inline]
    pub const fn contains_interval(&self, other: Self) -> bool {
        self.lo <= other.lo && other.hi <= self.hi
    }

    /// Returns the exact set intersection of `self` and `other`, or `None`
    /// when the two intervals are disjoint.
    pub fn intersect(&self, other: Self) -> Option<Self> {
        let lo = self.lo.max(other.lo);
        let hi = self.hi.min(other.hi);
        if lo <= hi {
            Some(Self { lo, hi })
        } else {
            None
        }
    }

    /// Returns the tightest interval enclosing both `self` and `other`.
    pub fn hull(&self, other: Self) -> Self {
        Self {
            lo: self.lo.min(other.lo),
            hi: self.hi.max(other.hi),
        }
    }

    /// Adds two intervals in exact integer arithmetic, returning
    /// [`Error::Overflow`] if either endpoint exceeds
    /// `[-1_000_000_000, 1_000_000_000]`.
    pub fn add(&self, other: Self) -> Result<Self, Error> {
        let lo = i128::from(self.lo)
            .checked_add(i128::from(other.lo))
            .ok_or(Error::Overflow)?;
        let hi = i128::from(self.hi)
            .checked_add(i128::from(other.hi))
            .ok_or(Error::Overflow)?;
        bounded_interval_from_wide(lo, hi)
    }

    /// Subtracts `other` from `self` in exact integer arithmetic.
    pub fn sub(&self, other: Self) -> Result<Self, Error> {
        let lo = i128::from(self.lo)
            .checked_sub(i128::from(other.hi))
            .ok_or(Error::Overflow)?;
        let hi = i128::from(self.hi)
            .checked_sub(i128::from(other.lo))
            .ok_or(Error::Overflow)?;
        bounded_interval_from_wide(lo, hi)
    }

    /// Multiplies `self` by an integer `gain` in
    /// `[-1_000_000_000, 1_000_000_000]`.
    ///
    /// Precedence on error: [`Error::ScaleRange`], then [`Error::Overflow`].
    pub fn scale(&self, gain: i64) -> Result<Self, Error> {
        if !in_tick_range(gain) {
            return Err(Error::ScaleRange);
        }
        let g = i128::from(gain);
        let p0 = i128::from(self.lo).checked_mul(g).ok_or(Error::Overflow)?;
        let p1 = i128::from(self.hi).checked_mul(g).ok_or(Error::Overflow)?;
        let (lo, hi) = if p0 <= p1 { (p0, p1) } else { (p1, p0) };
        bounded_interval_from_wide(lo, hi)
    }

    /// Multiplies two intervals in exact integer arithmetic.
    pub fn mul(&self, other: Self) -> Result<Self, Error> {
        let a = i128::from(self.lo);
        let b = i128::from(self.hi);
        let c = i128::from(other.lo);
        let d = i128::from(other.hi);

        let p0 = a.checked_mul(c).ok_or(Error::Overflow)?;
        let p1 = a.checked_mul(d).ok_or(Error::Overflow)?;
        let p2 = b.checked_mul(c).ok_or(Error::Overflow)?;
        let p3 = b.checked_mul(d).ok_or(Error::Overflow)?;

        let lo = p0.min(p1).min(p2).min(p3);
        let hi = p0.max(p1).max(p2).max(p3);
        bounded_interval_from_wide(lo, hi)
    }

    /// Computes the exact tight interval image of `x -> x * x` over `self`.
    pub fn square(&self) -> Result<Self, Error> {
        let a = i128::from(self.lo);
        let b = i128::from(self.hi);
        let aa = a.checked_mul(a).ok_or(Error::Overflow)?;
        let bb = b.checked_mul(b).ok_or(Error::Overflow)?;
        let (lo, hi) = if self.lo <= 0 && self.hi >= 0 {
            (0, aa.max(bb))
        } else if aa <= bb {
            (aa, bb)
        } else {
            (bb, aa)
        };
        bounded_interval_from_wide(lo, hi)
    }

    /// Multiplies `self` by `num / den` with sound outward integer rounding
    /// (floor for the lower endpoint, ceiling for the upper endpoint).
    ///
    /// Precedence on error: [`Error::DivisionByZero`] when `den == 0`, then
    /// [`Error::ScaleRange`] when `num` or `den` falls outside
    /// `[-1_000_000_000, 1_000_000_000]`, then [`Error::Overflow`].
    pub fn scale_rational(&self, num: i64, den: i64) -> Result<Self, Error> {
        if den == 0 {
            return Err(Error::DivisionByZero);
        }
        if !in_tick_range(num) || !in_tick_range(den) {
            return Err(Error::ScaleRange);
        }

        let d = i128::from(den).abs();
        let n = if den < 0 {
            -i128::from(num)
        } else {
            i128::from(num)
        };
        let p0 = i128::from(self.lo).checked_mul(n).ok_or(Error::Overflow)?;
        let p1 = i128::from(self.hi).checked_mul(n).ok_or(Error::Overflow)?;
        let (p_min, p_max) = if p0 <= p1 { (p0, p1) } else { (p1, p0) };

        let lo = p_min.div_euclid(d);
        let neg_max = p_max.checked_neg().ok_or(Error::Overflow)?;
        let hi = neg_max.div_euclid(d).checked_neg().ok_or(Error::Overflow)?;
        bounded_interval_from_wide(lo, hi)
    }

    /// Computes a sound outward-rounded interval enclosure of
    /// `scale * self / denom`.
    ///
    /// Both endpoints round outward (mathematical floor on the lower bound,
    /// mathematical ceiling on the upper bound), including for negative
    /// quotients.
    ///
    /// Precedence on error: [`Error::ScaleRange`], then
    /// [`Error::DivisionByZero`] when `denom` contains `0` (even if
    /// `scale == 0`), then [`Error::Overflow`].
    pub fn scaled_div(&self, denom: Self, scale: i64) -> Result<Self, Error> {
        if !in_tick_range(scale) {
            return Err(Error::ScaleRange);
        }
        let strictly_pos = denom.lo > 0 && denom.hi > 0;
        let strictly_neg = denom.lo < 0 && denom.hi < 0;
        if !(strictly_pos || strictly_neg) {
            return Err(Error::DivisionByZero);
        }
        if scale == 0 {
            return Ok(Self { lo: 0, hi: 0 });
        }

        let s = i128::from(scale);
        let xs = [i128::from(self.lo), i128::from(self.hi)];
        let ys = [i128::from(denom.lo), i128::from(denom.hi)];

        let mut lo = i128::MAX;
        let mut hi = i128::MIN;
        for &x in &xs {
            let sx = s.checked_mul(x).ok_or(Error::Overflow)?;
            for &y in &ys {
                let (num, d) = if y < 0 {
                    (
                        sx.checked_neg().ok_or(Error::Overflow)?,
                        y.checked_neg().ok_or(Error::Overflow)?,
                    )
                } else {
                    (sx, y)
                };
                let c_lo = num.div_euclid(d);
                let neg_num = num.checked_neg().ok_or(Error::Overflow)?;
                let c_hi = neg_num.div_euclid(d).checked_neg().ok_or(Error::Overflow)?;
                if c_lo < lo {
                    lo = c_lo;
                }
                if c_hi > hi {
                    hi = c_hi;
                }
            }
        }
        bounded_interval_from_wide(lo, hi)
    }

    /// Computes a sound outward-rounded interval enclosure of `self / denom`
    /// (`scale = 1`).
    pub fn div(&self, denom: Self) -> Result<Self, Error> {
        self.scaled_div(denom, 1)
    }
}

fn normalize_interval(raw_lo: i64, raw_hi: i64) -> Interval {
    let (ordered_lo, ordered_hi) = if raw_lo <= raw_hi {
        (raw_lo, raw_hi)
    } else {
        (raw_hi, raw_lo)
    };
    Interval {
        lo: ordered_lo.clamp(-MAX_TICK, MAX_TICK),
        hi: ordered_hi.clamp(-MAX_TICK, MAX_TICK),
    }
}

/// Converts a detached [`ReportN`] into a bounded [`Interval`].
///
/// Endpoints are normalized by ordering `(min, max)` and clamping both bounds
/// to `[-1_000_000_000, 1_000_000_000]`, preserving the [`Interval`] invariant
/// even if a caller manually constructed a report with reversed or out-of-range
/// fields. This normalization is a no-op for every library-produced report.
impl<const N: usize> From<ReportN<N>> for Interval {
    fn from(rep: ReportN<N>) -> Self {
        normalize_interval(rep.lo, rep.hi)
    }
}

/// Converts a detached [`CondensedReport`] into a bounded [`Interval`].
///
/// Endpoints are normalized by ordering `(min, max)` and clamping both bounds
/// to `[-1_000_000_000, 1_000_000_000]`, preserving the [`Interval`] invariant
/// even if a caller manually constructed a report with reversed or out-of-range
/// fields. This normalization is a no-op for every library-produced report.
impl<const N: usize> From<CondensedReport<N>> for Interval {
    fn from(rep: CondensedReport<N>) -> Self {
        normalize_interval(rep.lo, rep.hi)
    }
}

impl<const N: usize> ContextN<N> {
    /// Observes a bounded [`Interval`] as a fresh observation in this context.
    ///
    /// A point interval consumes zero slots; a nonpoint interval consumes the
    /// next available slot.
    pub fn observe_interval(&self, interval: Interval) -> Result<FormN<'_, N>, Error> {
        self.observe(interval.lo(), interval.hi())
    }
}

/// Result of intersecting an affine enclosure with an independently sound
/// reference enclosure of the exact same physical quantity.
///
/// # Soundness precondition
///
/// `reference` MUST be an independently sound, outward-rounded enclosure of
/// the exact same quantity (for example, an interval-arithmetic evaluation of
/// the same expression). Never pass a specification window or requirement
/// target as `reference`; specification checks belong in
/// [`FormN::check_within`] or [`check_joint_bounds`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct TightenedBounds {
    /// Enclosure computed by the affine form.
    pub affine: Interval,
    /// Independently sound reference enclosure of the same quantity.
    pub reference: Interval,
    /// Intersection of `affine` and `reference`, or `None` when disjoint.
    pub tightened: Option<Interval>,
}

impl TightenedBounds {
    /// Returns `true` when `affine` and `reference` intersect.
    ///
    /// A `false` result indicates a violated soundness precondition (such as
    /// an unsound `reference` or a reused calibration form whose underlying
    /// sensor offset has drifted), never "specification infeasible".
    #[inline]
    pub const fn is_consistent(&self) -> bool {
        self.tightened.is_some()
    }

    /// Returns ticks of width saved relative to `reference`, or `None` when
    /// inconsistent.
    pub fn width_saved_vs_reference(&self) -> Option<i64> {
        self.tightened
            .map(|t| self.reference.width().saturating_sub(t.width()))
    }

    /// Returns ticks of width saved relative to `affine`, or `None` when
    /// inconsistent.
    pub fn width_saved_vs_affine(&self) -> Option<i64> {
        self.tightened
            .map(|t| self.affine.width().saturating_sub(t.width()))
    }

    /// Returns floor parts-per-million of `reference.width()` saved by the
    /// tightened enclosure (`Some(0)` when `reference.width() == 0`, `None`
    /// when inconsistent).
    pub fn tightening_ratio_ppm(&self) -> Option<u32> {
        let tightened = self.tightened?;
        let ref_w = u128::try_from(self.reference.width()).unwrap_or(0);
        let saved =
            u128::try_from(self.reference.width().saturating_sub(tightened.width())).unwrap_or(0);
        Some(
            saved
                .saturating_mul(1_000_000)
                .checked_div(ref_w)
                .unwrap_or(0) as u32,
        )
    }
}

/// Exact rational sub-interval `[lo_num / den, hi_num / den] subseteq [-1, 1]`
/// restricting a single active noise coordinate `e_slot` to satisfy an
/// [`Interval`] bound.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct SlotRestriction {
    /// Zero-based index of the sole active slot in the affine form.
    pub slot: usize,
    /// Reduced numerator of the lower bound on `e_slot`.
    pub lo_num: i64,
    /// Reduced numerator of the upper bound on `e_slot`.
    pub hi_num: i64,
    /// Strictly positive reduced denominator (`-den <= lo_num <= hi_num <= den`).
    pub den: i64,
}

/// Three-valued certification verdict for an enclosure against a specification
/// bound.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Feasibility {
    /// Every point in the enclosure satisfies the specification.
    DefinitelySatisfied,
    /// The enclosure straddles the specification boundary.
    PossiblySatisfied,
    /// Every point in the enclosure violates the specification.
    DefinitelyViolated,
}

/// Specification margin certificate for a [`FormN`].
///
/// `worst_case_corner` is an exact vertex of the **affine enclosure** in
/// `{-1, 0, +1}^N` attaining `worst_case_margin`. It corresponds to a
/// physically realizable input combination only when every nonzero slot in the
/// form came from a source observation (not from a synthetic nonlinear or
/// rounding residual slot).
///
/// For interval specs (`check_within`, `check_difference_within`),
/// `best_case_margin` is the floor of the real supremum of
/// `min(v - spec.lo, spec.hi - v)` over the enclosure.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct MarginReport<const N: usize> {
    /// Three-valued satisfaction verdict.
    pub feasibility: Feasibility,
    /// Worst-case signed margin in ticks (`>= 0` iff `DefinitelySatisfied`).
    pub worst_case_margin: i64,
    /// Best-case signed margin in ticks (`< 0` iff `DefinitelyViolated`).
    pub best_case_margin: i64,
    /// Affine-enclosure corner in `{-1, 0, +1}^N` attaining `worst_case_margin`.
    pub worst_case_corner: [i8; N],
}

/// Specification margin certificate for a [`CondensedForm`].
///
/// Omits a slot-corner witness because anonymous error `err2` is unshared.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CondensedMarginReport {
    /// Three-valued satisfaction verdict.
    pub feasibility: Feasibility,
    /// Worst-case signed margin in ticks (`>= 0` iff `DefinitelySatisfied`).
    pub worst_case_margin: i64,
    /// Best-case signed margin in ticks (`< 0` iff `DefinitelyViolated`).
    pub best_case_margin: i64,
}

/// Joint feasibility verdict over a slice of `(FormN, Interval)` constraints.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum JointFeasibility {
    /// Every constraint is individually `DefinitelySatisfied`.
    DefinitelyFeasible,
    /// Either constraint `primary` is individually impossible (`secondary: None`),
    /// or the correlated pair `(primary, secondary)` cannot hold simultaneously.
    DefinitelyInfeasible {
        /// Index of the primary witnessing constraint.
        primary: usize,
        /// Optional second constraint index for pairwise correlated conflict.
        secondary: Option<usize>,
    },
    /// Individual and pairwise correlated checks did not prove satisfaction or
    /// infeasibility.
    Indeterminate,
}

fn corners_from_wide<const N: usize>(coeff2: &[i128; N]) -> ([i8; N], [i8; N]) {
    let mut lo_corner = [0i8; N];
    let mut hi_corner = [0i8; N];
    for j in 0..N {
        if coeff2[j] > 0 {
            lo_corner[j] = -1;
            hi_corner[j] = 1;
        } else if coeff2[j] < 0 {
            lo_corner[j] = 1;
            hi_corner[j] = -1;
        }
    }
    (lo_corner, hi_corner)
}

fn margins_within_wide(
    lo: i128,
    hi: i128,
    spec_lo: i128,
    spec_hi: i128,
) -> (Feasibility, i64, i64, bool) {
    let low_margin = lo - spec_lo;
    let high_margin = spec_hi - hi;
    let use_lo_corner = low_margin <= high_margin;
    let worst = if use_lo_corner {
        low_margin
    } else {
        high_margin
    };

    let spec_mid = (spec_lo + spec_hi).div_euclid(2);
    let v_star = spec_mid.clamp(lo, hi);
    let best = (v_star - spec_lo).min(spec_hi - v_star);

    let feasibility = if hi < spec_lo || lo > spec_hi {
        Feasibility::DefinitelyViolated
    } else if lo >= spec_lo && hi <= spec_hi {
        Feasibility::DefinitelySatisfied
    } else {
        Feasibility::PossiblySatisfied
    };

    (feasibility, worst as i64, best as i64, use_lo_corner)
}

impl<'ctx, const N: usize> FormN<'ctx, N> {
    /// Returns this form's tight enclosure as an [`Interval`].
    pub fn interval(&self) -> Interval {
        Interval::from(self.report())
    }

    /// Intersects this form's enclosure with an independently sound
    /// `reference` enclosure of the exact same physical quantity.
    ///
    /// # Soundness precondition
    ///
    /// `reference` MUST be an independently sound, outward-rounded enclosure
    /// of the same quantity. Do not pass a specification target window here;
    /// use [`FormN::check_within`] or [`check_joint_bounds`] instead.
    pub fn tighten_with(&self, reference: Interval) -> TightenedBounds {
        let affine = self.interval();
        let tightened = affine.intersect(reference);
        TightenedBounds {
            affine,
            reference,
            tightened,
        }
    }

    /// Computes the exact rational restriction on the sole active noise slot
    /// required for `self` to lie within `bound`.
    ///
    /// Returns `None` if `self` has `0` or more than `1` active slots (to
    /// avoid forging multi-slot correlations) or if the restriction is empty.
    pub fn slot_domain_restriction(&self, bound: Interval) -> Option<SlotRestriction> {
        let mut active_slot: Option<(usize, i64)> = None;
        for (idx, &weight) in self.coeff2_raw().iter().enumerate() {
            if weight != 0 {
                if active_slot.is_some() {
                    return None;
                }
                active_slot = Some((idx, weight));
            }
        }
        let (slot, weight) = active_slot?;

        let mid2 = i128::from(self.mid2_raw());
        let a = 2 * i128::from(bound.lo()) - mid2;
        let b = 2 * i128::from(bound.hi()) - mid2;
        let c = i128::from(weight);

        let (raw_lo, raw_hi, den) = if c > 0 { (a, b, c) } else { (-b, -a, -c) };

        let clamped_lo = raw_lo.max(-den);
        let clamped_hi = raw_hi.min(den);
        if clamped_lo > clamped_hi {
            return None;
        }

        let g = gcd_u128(
            gcd_u128(clamped_lo.unsigned_abs(), clamped_hi.unsigned_abs()),
            den.unsigned_abs(),
        );
        let g_i = i128::try_from(g).ok().filter(|&v| v > 0)?;

        Some(SlotRestriction {
            slot,
            lo_num: (clamped_lo / g_i) as i64,
            hi_num: (clamped_hi / g_i) as i64,
            den: (den / g_i) as i64,
        })
    }

    /// Checks whether `self <= limit` in ticks, returning a [`MarginReport`].
    ///
    /// Returns [`Error::InputRange`] if `limit` falls outside
    /// `[-1_000_000_000, 1_000_000_000]`.
    pub fn check_upper_bound(&self, limit: i64) -> Result<MarginReport<N>, Error> {
        if !in_tick_range(limit) {
            return Err(Error::InputRange);
        }
        let rep = self.report();
        let mut wide = [0i128; N];
        for (dst, &w) in wide.iter_mut().zip(rep.coeff2.iter()) {
            *dst = i128::from(w);
        }
        let (_, hi_corner) = corners_from_wide(&wide);
        let worst = limit - rep.hi;
        let best = limit - rep.lo;
        let feasibility = if worst >= 0 {
            Feasibility::DefinitelySatisfied
        } else if best >= 0 {
            Feasibility::PossiblySatisfied
        } else {
            Feasibility::DefinitelyViolated
        };
        Ok(MarginReport {
            feasibility,
            worst_case_margin: worst,
            best_case_margin: best,
            worst_case_corner: hi_corner,
        })
    }

    /// Checks whether `self >= limit` in ticks, returning a [`MarginReport`].
    ///
    /// Returns [`Error::InputRange`] if `limit` falls outside
    /// `[-1_000_000_000, 1_000_000_000]`.
    pub fn check_lower_bound(&self, limit: i64) -> Result<MarginReport<N>, Error> {
        if !in_tick_range(limit) {
            return Err(Error::InputRange);
        }
        let rep = self.report();
        let mut wide = [0i128; N];
        for (dst, &w) in wide.iter_mut().zip(rep.coeff2.iter()) {
            *dst = i128::from(w);
        }
        let (lo_corner, _) = corners_from_wide(&wide);
        let worst = rep.lo - limit;
        let best = rep.hi - limit;
        let feasibility = if worst >= 0 {
            Feasibility::DefinitelySatisfied
        } else if best >= 0 {
            Feasibility::PossiblySatisfied
        } else {
            Feasibility::DefinitelyViolated
        };
        Ok(MarginReport {
            feasibility,
            worst_case_margin: worst,
            best_case_margin: best,
            worst_case_corner: lo_corner,
        })
    }

    /// Checks whether `self` lies within the specification interval `spec`.
    ///
    /// `best_case_margin` is the floor of the real supremum of
    /// `min(v - spec.lo, spec.hi - v)` over `[self.lo, self.hi]`.
    pub fn check_within(&self, spec: Interval) -> MarginReport<N> {
        let rep = self.report();
        let mut wide = [0i128; N];
        for (dst, &w) in wide.iter_mut().zip(rep.coeff2.iter()) {
            *dst = i128::from(w);
        }
        let (lo_corner, hi_corner) = corners_from_wide(&wide);
        let (feasibility, worst_case_margin, best_case_margin, use_lo) = margins_within_wide(
            i128::from(rep.lo),
            i128::from(rep.hi),
            i128::from(spec.lo()),
            i128::from(spec.hi()),
        );
        MarginReport {
            feasibility,
            worst_case_margin,
            best_case_margin,
            worst_case_corner: if use_lo { lo_corner } else { hi_corner },
        }
    }

    /// Checks whether `|self - other| <= max_abs_diff` with exact `i128`
    /// cancellation of shared offsets before margin testing.
    ///
    /// Evaluates `self - other` directly in wide `i128` arithmetic so
    /// differences up to `+/- 2_000_000_000` ticks never trigger spurious
    /// [`Error::Overflow`].
    ///
    /// Precedence on error: [`Error::ContextMismatch`], then
    /// [`Error::InputRange`] when `max_abs_diff` falls outside
    /// `0..=1_000_000_000`.
    pub fn check_difference_within(
        &self,
        other: &FormN<'ctx, N>,
        max_abs_diff: i64,
    ) -> Result<MarginReport<N>, Error> {
        if !core::ptr::eq(self.ctx_ref(), other.ctx_ref()) {
            return Err(Error::ContextMismatch);
        }
        if !(0..=MAX_TICK).contains(&max_abs_diff) {
            return Err(Error::InputRange);
        }

        let mid2_diff = i128::from(self.mid2_raw()) - i128::from(other.mid2_raw());
        let mut c_diff = [0i128; N];
        let mut radius: i128 = 0;
        for ((dst, &lhs), &rhs) in c_diff
            .iter_mut()
            .zip(self.coeff2_raw().iter())
            .zip(other.coeff2_raw().iter())
        {
            let w = i128::from(lhs) - i128::from(rhs);
            *dst = w;
            radius += w.abs();
        }
        let diff_lo = (mid2_diff - radius) / 2;
        let diff_hi = (mid2_diff + radius) / 2;
        let (lo_corner, hi_corner) = corners_from_wide(&c_diff);
        let limit = i128::from(max_abs_diff);
        let (feasibility, worst_case_margin, best_case_margin, use_lo) =
            margins_within_wide(diff_lo, diff_hi, -limit, limit);

        Ok(MarginReport {
            feasibility,
            worst_case_margin,
            best_case_margin,
            worst_case_corner: if use_lo { lo_corner } else { hi_corner },
        })
    }
}

impl<'ctx, const N: usize> CondensedForm<'ctx, N> {
    /// Returns this condensed form's tight enclosure as an [`Interval`].
    pub fn interval(&self) -> Interval {
        Interval::from(self.report())
    }

    /// Intersects this condensed form's enclosure with an independently sound
    /// `reference` enclosure of the exact same physical quantity.
    ///
    /// # Soundness precondition
    ///
    /// `reference` MUST be an independently sound, outward-rounded enclosure
    /// of the same quantity. Do not pass a specification window here; use
    /// [`CondensedForm::check_within`] instead.
    pub fn tighten_with(&self, reference: Interval) -> TightenedBounds {
        let affine = self.interval();
        let tightened = affine.intersect(reference);
        TightenedBounds {
            affine,
            reference,
            tightened,
        }
    }

    /// Checks whether `self <= limit` in ticks, returning a
    /// [`CondensedMarginReport`].
    pub fn check_upper_bound(&self, limit: i64) -> Result<CondensedMarginReport, Error> {
        if !in_tick_range(limit) {
            return Err(Error::InputRange);
        }
        let rep = self.report();
        let worst = limit - rep.hi;
        let best = limit - rep.lo;
        let feasibility = if worst >= 0 {
            Feasibility::DefinitelySatisfied
        } else if best >= 0 {
            Feasibility::PossiblySatisfied
        } else {
            Feasibility::DefinitelyViolated
        };
        Ok(CondensedMarginReport {
            feasibility,
            worst_case_margin: worst,
            best_case_margin: best,
        })
    }

    /// Checks whether `self >= limit` in ticks, returning a
    /// [`CondensedMarginReport`].
    pub fn check_lower_bound(&self, limit: i64) -> Result<CondensedMarginReport, Error> {
        if !in_tick_range(limit) {
            return Err(Error::InputRange);
        }
        let rep = self.report();
        let worst = rep.lo - limit;
        let best = rep.hi - limit;
        let feasibility = if worst >= 0 {
            Feasibility::DefinitelySatisfied
        } else if best >= 0 {
            Feasibility::PossiblySatisfied
        } else {
            Feasibility::DefinitelyViolated
        };
        Ok(CondensedMarginReport {
            feasibility,
            worst_case_margin: worst,
            best_case_margin: best,
        })
    }

    /// Checks whether `self` lies within the specification interval `spec`.
    pub fn check_within(&self, spec: Interval) -> CondensedMarginReport {
        let rep = self.report();
        let (feasibility, worst_case_margin, best_case_margin, _) = margins_within_wide(
            i128::from(rep.lo),
            i128::from(rep.hi),
            i128::from(spec.lo()),
            i128::from(spec.hi()),
        );
        CondensedMarginReport {
            feasibility,
            worst_case_margin,
            best_case_margin,
        }
    }
}

/// Checks joint feasibility of `constraints = [(form_i, spec_i), ...]` within
/// a single [`ContextN`] without heap allocation.
///
/// Validates [`Error::ContextMismatch`] across all entries first, then checks
/// single-constraint violations, universal satisfaction, and pairwise correlated
/// `i128` differences and sums (`form_i - form_k` and `form_i + form_k`) in
/// `O(M^2 * N)` time.
pub fn check_joint_bounds<'ctx, const N: usize>(
    constraints: &[(FormN<'ctx, N>, Interval)],
) -> Result<JointFeasibility, Error> {
    if let Some((first, _)) = constraints.first() {
        let owner = first.ctx_ref();
        for (form, _) in constraints.iter().skip(1) {
            if !core::ptr::eq(owner, form.ctx_ref()) {
                return Err(Error::ContextMismatch);
            }
        }
    } else {
        return Ok(JointFeasibility::DefinitelyFeasible);
    }

    let mut all_satisfied = true;
    for (idx, &(form, spec)) in constraints.iter().enumerate() {
        let rep = form.report();
        if rep.hi < spec.lo() || rep.lo > spec.hi() {
            return Ok(JointFeasibility::DefinitelyInfeasible {
                primary: idx,
                secondary: None,
            });
        }
        if rep.lo < spec.lo() || rep.hi > spec.hi() {
            all_satisfied = false;
        }
    }

    if all_satisfied {
        return Ok(JointFeasibility::DefinitelyFeasible);
    }

    for (i, &(fi, si)) in constraints.iter().enumerate() {
        let mi = i128::from(fi.mid2_raw());
        let ci = fi.coeff2_raw();
        let si_lo = i128::from(si.lo());
        let si_hi = i128::from(si.hi());

        for (k, &(fk, sk)) in constraints.iter().enumerate().skip(i + 1) {
            let mk = i128::from(fk.mid2_raw());
            let ck = fk.coeff2_raw();
            let sk_lo = i128::from(sk.lo());
            let sk_hi = i128::from(sk.hi());

            let mid_diff = mi - mk;
            let mid_sum = mi + mk;
            let mut r_diff: i128 = 0;
            let mut r_sum: i128 = 0;
            for j in 0..N {
                let a = i128::from(ci[j]);
                let b = i128::from(ck[j]);
                r_diff += (a - b).abs();
                r_sum += (a + b).abs();
            }

            let diff_lo = (mid_diff - r_diff) / 2;
            let diff_hi = (mid_diff + r_diff) / 2;
            if diff_hi < si_lo - sk_hi || diff_lo > si_hi - sk_lo {
                return Ok(JointFeasibility::DefinitelyInfeasible {
                    primary: i,
                    secondary: Some(k),
                });
            }

            let sum_lo = (mid_sum - r_sum) / 2;
            let sum_hi = (mid_sum + r_sum) / 2;
            if sum_hi < si_lo + sk_lo || sum_lo > si_hi + sk_hi {
                return Ok(JointFeasibility::DefinitelyInfeasible {
                    primary: i,
                    secondary: Some(k),
                });
            }
        }
    }

    Ok(JointFeasibility::Indeterminate)
}
