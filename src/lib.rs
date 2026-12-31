//! Bounded exact integer-tick linear calibration with const-generic source
//! slots.
//!
//! Each [`ContextN`] owns a namespace of up to `N` independent nonpoint
//! observations (defaulting to [`DEFAULT_SLOTS`] = `8` via the [`Context`],
//! [`Form`], and [`Report`] aliases). Every nonpoint observation reserves the
//! next slot `j` in `0..N` and introduces one fixed unknown noise coordinate
//! `e_j` in `[-1, 1]` for the lifetime of that context. Copies of a [`FormN`]
//! and all linear descendants share the same coordinates; re-observing equal
//! bounds creates a distinct coordinate.
//!
//! Internally a [`FormN`] stores doubled integer coordinates `(mid2, coeff2)`
//! representing `(mid2 + sum_j coeff2[j] * e_j) / 2` ticks, where
//! `|mid2| + sum_j |coeff2[j]| <= 2 * 1_000_000_000` and `mid2` matches the
//! parity of `sum_j coeff2[j]`. Observation endpoints and integer gains must
//! lie in `[-1_000_000_000, 1_000_000_000]`.
//!
//! # Provenance and limits
//!
//! Reusing a calibration form asserts that both readings share the exact same
//! physical offset. Reusing a form after the underlying sensor drifted can make
//! bounds unsound; keep provenance outside this library and model drift as a
//! fresh observation. The library imposes no global cap on contexts, forms, or
//! calls, and performs no heap allocation, recursion, or I/O.
//!
//! # Example: shared vs. fresh calibration offset
//!
//! ```
//! use interval_affine_rs::Context;
//!
//! // One reused offset cancels in the gap between two corrected readings:
//! let shared_ctx = Context::new();
//! let offset = shared_ctx.observe(1, 4).unwrap();
//! let reused_offset = offset;
//! let raw_left = shared_ctx.observe(105, 105).unwrap();
//! let raw_right = shared_ctx.observe(101, 101).unwrap();
//! let cal_left = raw_left.sub(&offset).unwrap();
//! let cal_right = raw_right.sub(&reused_offset).unwrap();
//! let shared_gap = cal_left.sub(&cal_right).unwrap().report();
//! assert_eq!((shared_gap.lo, shared_gap.hi), (4, 4));
//! assert_eq!(shared_gap.coeff2, [0; 8]);
//!
//! // Two separately observed offsets with identical bounds stay independent:
//! let fresh_ctx = Context::new();
//! let offset_left = fresh_ctx.observe(1, 4).unwrap();
//! let offset_right = fresh_ctx.observe(1, 4).unwrap();
//! let raw_left = fresh_ctx.observe(105, 105).unwrap();
//! let raw_right = fresh_ctx.observe(101, 101).unwrap();
//! let cal_left = raw_left.sub(&offset_left).unwrap();
//! let cal_right = raw_right.sub(&offset_right).unwrap();
//! let fresh_gap = cal_left.sub(&cal_right).unwrap().report();
//! assert_eq!((fresh_gap.lo, fresh_gap.hi), (1, 7));
//! assert_eq!(fresh_gap.coeff2, [-3, 3, 0, 0, 0, 0, 0, 0]);
//! ```

#![forbid(unsafe_code)]
#![no_std]

use core::cell::Cell;
use core::fmt;

/// Maximum magnitude in ticks permitted for endpoints, gains, and results.
pub const MAX_TICK: i64 = 1_000_000_000;

/// Default source-slot capacity used by [`Context`], [`Form`], and [`Report`].
pub const DEFAULT_SLOTS: usize = 8;

pub(crate) const MAX_DOUBLED_TICK: i128 = 2 * (MAX_TICK as i128);

#[inline]
pub(crate) fn in_tick_range(value: i64) -> bool {
    (-MAX_TICK..=MAX_TICK).contains(&value)
}

pub mod calibration;
pub mod hybrid;
pub mod nonlinear;

pub use calibration::{
    CalibrationChain, CalibrationStage, DifferentialReading, PipelineReport, RatioReading,
};
pub use hybrid::{
    check_joint_bounds, CondensedMarginReport, Feasibility, Interval, JointFeasibility,
    MarginReport, SlotRestriction, TightenedBounds,
};
pub use nonlinear::{CondensedForm, CondensedReport};

/// Fallible operation errors returned by [`ContextN`] and [`FormN`]
/// operations.
///
/// Every variant is fieldless. On [`Error::Overflow`], witnessing corner
/// assignments (when desired for diagnostics) come from an external scalar
/// corner oracle rather than from this error value.
#[non_exhaustive]
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Error {
    /// An observation endpoint or shift delta fell outside
    /// `[-1_000_000_000, 1_000_000_000]`.
    InputRange,
    /// An observation satisfied `lo > hi`.
    Reversed,
    /// Fixed slot or stage capacity was already exhausted.
    Exhausted,
    /// Operands belonged to distinct [`ContextN`] owners.
    ContextMismatch,
    /// A multiplier fell outside `[-1_000_000_000, 1_000_000_000]`.
    ScaleRange,
    /// A candidate exceeded the per-call tick cap `[-1_000_000_000,
    /// 1_000_000_000]` (equivalently `|mid2| + sum |coeff2[j]| > 2_000_000_000`),
    /// or a checked integer intermediate failed.
    Overflow,
    /// A rational denominator was zero or a divisor enclosure contained zero.
    DivisionByZero,
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let msg = match self {
            Self::InputRange => "observation endpoint outside [-1_000_000_000, 1_000_000_000]",
            Self::Reversed => "reversed observation endpoints (lo > hi)",
            Self::Exhausted => "fixed slot or stage capacity is exhausted",
            Self::ContextMismatch => "binary operands belong to different contexts",
            Self::ScaleRange => "scale gain outside [-1_000_000_000, 1_000_000_000]",
            Self::Overflow => "result exceeds [-1_000_000_000, 1_000_000_000] tick cap",
            Self::DivisionByZero => "division by zero or divisor enclosure containing zero",
        };
        f.write_str(msg)
    }
}

impl core::error::Error for Error {}

/// One active noise slot's contribution to a [`ReportN`]'s doubled radius.
///
/// Attribution covers all active noise slots in the form, including any
/// synthetic approximation or rounding slots introduced when nonlinear or
/// rational operations are used. Entries represent physical input sources only
/// when the corresponding slot came from a source observation.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct SensitivityEntry {
    /// Zero-based slot index within the owning [`ContextN`].
    pub slot: usize,
    /// Signed doubled noise weight `coeff2[slot]`.
    pub coeff2: i64,
    /// Non-negative magnitude `|coeff2[slot]|`.
    pub abs_coeff2: i64,
    /// Floor parts-per-million share of total doubled radius (`0..=1_000_000`).
    pub share_ppm: u32,
}

const ZERO_SENSITIVITY: SensitivityEntry = SensitivityEntry {
    slot: 0,
    coeff2: 0,
    abs_coeff2: 0,
    share_ppm: 0,
};

/// Detached inspection snapshot of a [`FormN`].
///
/// A [`ReportN`] carries exact integer endpoints `lo` and `hi`, doubled center
/// `mid2`, and `N` signed doubled slot weights `coeff2` in issuance order.
/// Reports cannot be converted back into [`FormN`] values.
///
/// ```compile_fail,E0308
/// use interval_affine_rs::{Context, Form};
///
/// let ctx = Context::new();
/// let rep = ctx.observe(1, 4).unwrap().report();
/// let _back: Form<'_> = Form::from(rep);
/// ```
///
/// ```compile_fail,E0451
/// use interval_affine_rs::{Context, Form};
///
/// let ctx = Context::new();
/// let rep = ctx.observe(1, 4).unwrap().report();
/// let _forged = Form {
///     ctx: &ctx,
///     mid2: rep.mid2,
///     coeff2: rep.coeff2,
/// };
/// ```
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ReportN<const N: usize> {
    /// Tight lower enclosure endpoint in ticks.
    pub lo: i64,
    /// Tight upper enclosure endpoint in ticks.
    pub hi: i64,
    /// Doubled center coordinate (`lo + hi`).
    pub mid2: i64,
    /// Signed doubled noise weights in slot issuance order; unused slots are 0.
    pub coeff2: [i64; N],
}

impl<const N: usize> ReportN<N> {
    /// Returns the total doubled noise radius `sum_j |coeff2[j]|`.
    pub fn radius2(&self) -> i64 {
        let mut total: u128 = 0;
        for &weight in &self.coeff2 {
            total = total.saturating_add(u128::from(weight.unsigned_abs()));
        }
        i64::try_from(total).unwrap_or(i64::MAX)
    }

    /// Returns the enclosure width `hi - lo` in ticks.
    pub fn width(&self) -> i64 {
        self.hi.saturating_sub(self.lo)
    }

    /// Returns the count of slots with nonzero weight in `coeff2`.
    pub fn active_slot_count(&self) -> usize {
        let mut active = 0usize;
        for &weight in &self.coeff2 {
            if weight != 0 {
                active += 1;
            }
        }
        active
    }

    /// Returns the active slot with largest `|coeff2[slot]|`, breaking ties by
    /// lowest slot index, or `None` when all weights are zero.
    ///
    /// Attribution covers all active noise slots, including any synthetic
    /// rounding or nonlinear residual slots.
    pub fn dominant_slot(&self) -> Option<SensitivityEntry> {
        let mut total: u128 = 0;
        let mut best: Option<(usize, i64, u128)> = None;

        for (slot, &weight) in self.coeff2.iter().enumerate() {
            if weight != 0 {
                let abs_u = u128::from(weight.unsigned_abs());
                total = total.saturating_add(abs_u);
                match best {
                    None => best = Some((slot, weight, abs_u)),
                    Some((_, _, best_abs)) if abs_u > best_abs => {
                        best = Some((slot, weight, abs_u));
                    }
                    Some(_) => {}
                }
            }
        }

        let (slot, coeff2, abs_u) = best?;
        let share_ppm = abs_u
            .saturating_mul(1_000_000)
            .checked_div(total)
            .unwrap_or(0) as u32;
        Some(SensitivityEntry {
            slot,
            coeff2,
            abs_coeff2: i64::try_from(abs_u).unwrap_or(i64::MAX),
            share_ppm,
        })
    }

    /// Returns all active noise slots sorted descending by `abs_coeff2` and
    /// ascending by `slot` index in `entries[..count]`, together with `count`.
    ///
    /// Uses an iterative in-place insertion sort with zero heap allocation and
    /// zero recursion. Attribution covers all active noise slots, including
    /// any synthetic rounding or nonlinear residual slots.
    pub fn sensitivity_breakdown(&self) -> ([SensitivityEntry; N], usize) {
        let mut total: u128 = 0;
        for &weight in &self.coeff2 {
            total = total.saturating_add(u128::from(weight.unsigned_abs()));
        }

        let mut entries = [ZERO_SENSITIVITY; N];
        let mut count = 0usize;
        for (slot, &weight) in self.coeff2.iter().enumerate() {
            if weight != 0 {
                let abs_u = u128::from(weight.unsigned_abs());
                let share_ppm = abs_u
                    .saturating_mul(1_000_000)
                    .checked_div(total)
                    .unwrap_or(0) as u32;
                entries[count] = SensitivityEntry {
                    slot,
                    coeff2: weight,
                    abs_coeff2: i64::try_from(abs_u).unwrap_or(i64::MAX),
                    share_ppm,
                };
                count += 1;
            }
        }

        let mut i = 1usize;
        while i < count {
            let key = entries[i];
            let mut j = i;
            while j > 0 {
                let prev = entries[j - 1];
                let prev_ranks_after = prev.abs_coeff2 < key.abs_coeff2
                    || (prev.abs_coeff2 == key.abs_coeff2 && prev.slot > key.slot);
                if prev_ranks_after {
                    entries[j] = prev;
                    j -= 1;
                } else {
                    break;
                }
            }
            entries[j] = key;
            i += 1;
        }

        (entries, count)
    }
}

/// Owner of one bounded `N`-slot calibration experiment.
///
/// `ContextN` is intentionally non-zero-sized (even for `N == 0`), non-`Clone`,
/// `!Sync`, and does not implement `PartialEq`, `Eq`, or `Hash`. Binary
/// operations compare live owners strictly by pointer identity
/// (`core::ptr::eq`), never by value.
///
/// Cloning a context is forbidden:
///
/// ```compile_fail,E0599
/// use interval_affine_rs::Context;
///
/// let ctx = Context::new();
/// let _dup = ctx.clone();
/// ```
///
/// Value equality on contexts is forbidden:
///
/// ```compile_fail,E0369
/// use interval_affine_rs::Context;
///
/// let left = Context::new();
/// let right = Context::new();
/// let _ = left == right;
/// ```
pub struct ContextN<const N: usize> {
    next_slot: Cell<usize>,
}

impl<const N: usize> Default for ContextN<N> {
    fn default() -> Self {
        Self::new()
    }
}

impl<const N: usize> ContextN<N> {
    /// Creates a fresh empty context with next slot index `0`.
    pub const fn new() -> Self {
        Self {
            next_slot: Cell::new(0),
        }
    }

    /// Returns the total number of nonpoint slots supported by this context.
    pub const fn capacity(&self) -> usize {
        N
    }

    /// Returns how many nonpoint slots have been issued so far.
    pub fn used_slots(&self) -> usize {
        self.next_slot.get()
    }

    /// Returns how many nonpoint slots remain available.
    pub fn remaining_slots(&self) -> usize {
        N.saturating_sub(self.next_slot.get())
    }

    #[inline]
    pub(crate) fn next_slot_index(&self) -> usize {
        self.next_slot.get()
    }

    #[inline]
    pub(crate) fn commit_next_slot(&self, next: usize) {
        self.next_slot.set(next);
    }

    /// Creates an exact point form with value `value` without consuming a slot.
    ///
    /// Returns [`Error::InputRange`] if `value` lies outside
    /// `[-1_000_000_000, 1_000_000_000]`.
    pub fn constant(&self, value: i64) -> Result<FormN<'_, N>, Error> {
        self.observe(value, value)
    }

    /// Observes a bounded integer-tick interval `[lo, hi]` owned by this
    /// context.
    ///
    /// - A point (`lo == hi`) produces an exact constant form without consuming
    ///   a slot, even when all `N` slots have been issued (or `N == 0`).
    /// - A nonpoint (`lo < hi`) reserves the next slot in issuance order.
    ///
    /// Precedence on error (first wins): [`Error::InputRange`], then
    /// [`Error::Reversed`], then [`Error::Exhausted`]. On any error, no slot
    /// is consumed.
    pub fn observe(&self, lo: i64, hi: i64) -> Result<FormN<'_, N>, Error> {
        if !in_tick_range(lo) || !in_tick_range(hi) {
            return Err(Error::InputRange);
        }
        if lo > hi {
            return Err(Error::Reversed);
        }

        let mid2_wide = i128::from(lo)
            .checked_add(i128::from(hi))
            .ok_or(Error::Overflow)?;
        let mid2 = i64::try_from(mid2_wide).map_err(|_| Error::Overflow)?;

        if lo == hi {
            return Ok(FormN {
                ctx: self,
                mid2,
                coeff2: [0; N],
            });
        }

        let slot = self.next_slot.get();
        if slot >= N {
            return Err(Error::Exhausted);
        }
        let next = slot.checked_add(1).ok_or(Error::Exhausted)?;
        let width_wide = i128::from(hi)
            .checked_sub(i128::from(lo))
            .ok_or(Error::Overflow)?;
        let width = i64::try_from(width_wide).map_err(|_| Error::Overflow)?;

        let mut coeff2 = [0i64; N];
        coeff2[slot] = width;
        self.next_slot.set(next);

        Ok(FormN {
            ctx: self,
            mid2,
            coeff2,
        })
    }

    /// Evaluates the exact integer linear combination `sum_k gain_k * form_k`
    /// in wide `i128` arithmetic before checking the final tick cap.
    ///
    /// Intermediate partial sums may exceed `[-1_000_000_000, 1_000_000_000]`
    /// and cancel cleanly before the final range check. An empty slice returns
    /// the zero form owned by `self`.
    ///
    /// Precedence on error (first wins): [`Error::ContextMismatch`] across all
    /// terms, then [`Error::ScaleRange`] across all gains, then
    /// [`Error::Overflow`].
    pub fn linear_comb<'ctx>(
        &'ctx self,
        terms: &[(FormN<'ctx, N>, i64)],
    ) -> Result<FormN<'ctx, N>, Error> {
        for &(form, _) in terms {
            if !core::ptr::eq(self, form.ctx) {
                return Err(Error::ContextMismatch);
            }
        }
        for &(_, gain) in terms {
            if !in_tick_range(gain) {
                return Err(Error::ScaleRange);
            }
        }

        let mut mid2: i128 = 0;
        let mut coeff2 = [0i128; N];
        for &(form, gain) in terms {
            let gain_wide = i128::from(gain);
            let mid_term = i128::from(form.mid2)
                .checked_mul(gain_wide)
                .ok_or(Error::Overflow)?;
            mid2 = mid2.checked_add(mid_term).ok_or(Error::Overflow)?;
            for (dst, &weight) in coeff2.iter_mut().zip(form.coeff2.iter()) {
                let term_w = i128::from(weight)
                    .checked_mul(gain_wide)
                    .ok_or(Error::Overflow)?;
                *dst = dst.checked_add(term_w).ok_or(Error::Overflow)?;
            }
        }
        FormN::from_wide(self, mid2, coeff2)
    }
}

/// Opaque, immutable, `Copy` affine form borrowing its owning [`ContextN`].
///
/// A `Form` cannot outlive its [`Context`]:
///
/// ```compile_fail,E0597
/// use interval_affine_rs::Context;
///
/// let escaped = {
///     let ctx = Context::new();
///     ctx.observe(1, 4).unwrap()
/// };
/// let _ = escaped.report();
/// ```
///
/// A `Form` cannot be sent to another thread (`Context` is `!Sync`, so
/// `&Context` and `Form` are `!Send` and `!Sync`):
///
/// ```compile_fail,E0277
/// use interval_affine_rs::Context;
///
/// let ctx = Context::new();
/// let form = ctx.observe(1, 4).unwrap();
/// std::thread::scope(|scope| {
///     scope.spawn(move || {
///         let _ = form.report();
///     });
/// });
/// ```
///
/// Value equality on `Form` is forbidden:
///
/// ```compile_fail,E0369
/// use interval_affine_rs::Context;
///
/// let ctx = Context::new();
/// let first = ctx.observe(1, 4).unwrap();
/// let second = ctx.observe(1, 4).unwrap();
/// let _ = first == second;
/// ```
#[derive(Clone, Copy)]
pub struct FormN<'ctx, const N: usize> {
    ctx: &'ctx ContextN<N>,
    mid2: i64,
    coeff2: [i64; N],
}

impl<'ctx, const N: usize> FormN<'ctx, N> {
    #[inline]
    pub(crate) fn ctx_ref(&self) -> &'ctx ContextN<N> {
        self.ctx
    }

    #[inline]
    pub(crate) fn mid2_raw(&self) -> i64 {
        self.mid2
    }

    #[inline]
    pub(crate) fn coeff2_raw(&self) -> &[i64; N] {
        &self.coeff2
    }

    pub(crate) fn from_wide(
        ctx: &'ctx ContextN<N>,
        mid2_wide: i128,
        coeff2_wide: [i128; N],
    ) -> Result<Self, Error> {
        let abs_mid = mid2_wide.checked_abs().ok_or(Error::Overflow)?;
        let mut radius: i128 = 0;
        for &weight in &coeff2_wide {
            let abs_weight = weight.checked_abs().ok_or(Error::Overflow)?;
            radius = radius.checked_add(abs_weight).ok_or(Error::Overflow)?;
        }
        let span = abs_mid.checked_add(radius).ok_or(Error::Overflow)?;
        if span > MAX_DOUBLED_TICK {
            return Err(Error::Overflow);
        }

        let mid2 = i64::try_from(mid2_wide).map_err(|_| Error::Overflow)?;
        let mut coeff2 = [0i64; N];
        for (dst, &weight) in coeff2.iter_mut().zip(coeff2_wide.iter()) {
            *dst = i64::try_from(weight).map_err(|_| Error::Overflow)?;
        }
        Ok(Self { ctx, mid2, coeff2 })
    }

    pub(crate) fn from_wide_with_error(
        ctx: &'ctx ContextN<N>,
        mid2_wide: i128,
        coeff2_wide: [i128; N],
        err2_wide: i128,
    ) -> Result<Self, Error> {
        if err2_wide < 0 {
            return Err(Error::Overflow);
        }
        let abs_mid = mid2_wide.checked_abs().ok_or(Error::Overflow)?;
        let mut radius: i128 = 0;
        for &weight in &coeff2_wide {
            let abs_weight = weight.checked_abs().ok_or(Error::Overflow)?;
            radius = radius.checked_add(abs_weight).ok_or(Error::Overflow)?;
        }
        let span = abs_mid
            .checked_add(radius)
            .ok_or(Error::Overflow)?
            .checked_add(err2_wide)
            .ok_or(Error::Overflow)?;
        if span > MAX_DOUBLED_TICK {
            return Err(Error::Overflow);
        }

        let mid2 = i64::try_from(mid2_wide).map_err(|_| Error::Overflow)?;
        let mut coeff2 = [0i64; N];
        for (dst, &weight) in coeff2.iter_mut().zip(coeff2_wide.iter()) {
            *dst = i64::try_from(weight).map_err(|_| Error::Overflow)?;
        }
        let err2 = i64::try_from(err2_wide).map_err(|_| Error::Overflow)?;

        if err2 == 0 {
            return Ok(Self { ctx, mid2, coeff2 });
        }

        let slot = ctx.next_slot_index();
        if slot >= N {
            return Err(Error::Exhausted);
        }
        let next = slot.checked_add(1).ok_or(Error::Exhausted)?;
        if coeff2[slot] != 0 {
            return Err(Error::Overflow);
        }
        coeff2[slot] = err2;
        ctx.commit_next_slot(next);
        Ok(Self { ctx, mid2, coeff2 })
    }

    /// Adds two forms belonging to the same [`ContextN`].
    ///
    /// Precedence on error: [`Error::ContextMismatch`] before any arithmetic or
    /// shortcut (even for points or zeros), then [`Error::Overflow`].
    pub fn add(&self, other: &FormN<'ctx, N>) -> Result<FormN<'ctx, N>, Error> {
        if !core::ptr::eq(self.ctx, other.ctx) {
            return Err(Error::ContextMismatch);
        }

        let mid2 = i128::from(self.mid2)
            .checked_add(i128::from(other.mid2))
            .ok_or(Error::Overflow)?;
        let mut coeff2 = [0i128; N];
        for ((dst, &lhs), &rhs) in coeff2
            .iter_mut()
            .zip(self.coeff2.iter())
            .zip(other.coeff2.iter())
        {
            *dst = i128::from(lhs)
                .checked_add(i128::from(rhs))
                .ok_or(Error::Overflow)?;
        }
        Self::from_wide(self.ctx, mid2, coeff2)
    }

    /// Subtracts `other` from `self` within the same [`ContextN`].
    ///
    /// Precedence on error: [`Error::ContextMismatch`] before any arithmetic or
    /// shortcut (even for points or zeros), then [`Error::Overflow`].
    pub fn sub(&self, other: &FormN<'ctx, N>) -> Result<FormN<'ctx, N>, Error> {
        if !core::ptr::eq(self.ctx, other.ctx) {
            return Err(Error::ContextMismatch);
        }

        let mid2 = i128::from(self.mid2)
            .checked_sub(i128::from(other.mid2))
            .ok_or(Error::Overflow)?;
        let mut coeff2 = [0i128; N];
        for ((dst, &lhs), &rhs) in coeff2
            .iter_mut()
            .zip(self.coeff2.iter())
            .zip(other.coeff2.iter())
        {
            *dst = i128::from(lhs)
                .checked_sub(i128::from(rhs))
                .ok_or(Error::Overflow)?;
        }
        Self::from_wide(self.ctx, mid2, coeff2)
    }

    /// Multiplies `self` by an exact dimensionless integer `gain` in
    /// `[-1_000_000_000, 1_000_000_000]`.
    ///
    /// Scaling by `0` returns the zero form owned by `self`'s context.
    /// Precedence on error: [`Error::ScaleRange`] (even on a zero form), then
    /// [`Error::Overflow`].
    pub fn scale(&self, gain: i64) -> Result<FormN<'ctx, N>, Error> {
        if !in_tick_range(gain) {
            return Err(Error::ScaleRange);
        }

        let gain_wide = i128::from(gain);
        let mid2 = i128::from(self.mid2)
            .checked_mul(gain_wide)
            .ok_or(Error::Overflow)?;
        let mut coeff2 = [0i128; N];
        for (dst, &weight) in coeff2.iter_mut().zip(self.coeff2.iter()) {
            *dst = i128::from(weight)
                .checked_mul(gain_wide)
                .ok_or(Error::Overflow)?;
        }
        Self::from_wide(self.ctx, mid2, coeff2)
    }

    /// Negates `self` exactly without consuming any slot.
    ///
    /// Infallible because every valid [`FormN`] satisfies
    /// `|mid2| + sum_j |coeff2[j]| <= 2_000_000_000`.
    pub fn neg(&self) -> FormN<'ctx, N> {
        let mut coeff2 = [0i64; N];
        for (dst, &weight) in coeff2.iter_mut().zip(self.coeff2.iter()) {
            *dst = -weight;
        }
        FormN {
            ctx: self.ctx,
            mid2: -self.mid2,
            coeff2,
        }
    }

    /// Adds a constant integer offset `delta` ticks to `self` without consuming
    /// any slot.
    ///
    /// Precedence on error: [`Error::InputRange`] if `delta` lies outside
    /// `[-1_000_000_000, 1_000_000_000]`, then [`Error::Overflow`].
    pub fn shift(&self, delta: i64) -> Result<FormN<'ctx, N>, Error> {
        if !in_tick_range(delta) {
            return Err(Error::InputRange);
        }

        let delta2 = i128::from(delta).checked_mul(2).ok_or(Error::Overflow)?;
        let mid2 = i128::from(self.mid2)
            .checked_add(delta2)
            .ok_or(Error::Overflow)?;
        let mut coeff2 = [0i128; N];
        for (dst, &weight) in coeff2.iter_mut().zip(self.coeff2.iter()) {
            *dst = i128::from(weight);
        }
        Self::from_wide(self.ctx, mid2, coeff2)
    }

    /// Returns an exact, detached [`ReportN`] of this form's tight enclosure
    /// and doubled coordinates.
    ///
    /// Infallible: every stored [`FormN`] upholds
    /// `|mid2| + sum_j |coeff2[j]| <= 2_000_000_000` and matching parity
    /// between `mid2` and `sum_j coeff2[j]`, so every intermediate stays well
    /// within `i64` range and both endpoint numerators divide evenly by `2`.
    pub fn report(&self) -> ReportN<N> {
        let mut radius: i64 = 0;
        for &weight in &self.coeff2 {
            radius += weight.abs();
        }
        let lo = (self.mid2 - radius) / 2;
        let hi = (self.mid2 + radius) / 2;
        ReportN {
            lo,
            hi,
            mid2: self.mid2,
            coeff2: self.coeff2,
        }
    }
}

/// Default eight-slot calibration context (`ContextN<8>`).
pub type Context = ContextN<DEFAULT_SLOTS>;

/// Default eight-slot affine form (`FormN<'ctx, 8>`).
pub type Form<'ctx> = FormN<'ctx, DEFAULT_SLOTS>;

/// Default eight-slot detached inspection report (`ReportN<8>`).
pub type Report = ReportN<DEFAULT_SLOTS>;

#[cfg(doctest)]
#[doc = include_str!("../README.md")]
mod readme_doctests {}
