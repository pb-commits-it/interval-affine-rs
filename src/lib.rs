//! Bounded exact integer-tick linear calibration in eight source slots.
//!
//! Each [`Context`] owns a namespace of up to eight independent nonpoint
//! observations. Every nonpoint observation reserves the next slot `j` in
//! `0..8` and introduces one fixed unknown noise coordinate `e_j` in `[-1, 1]`
//! for the lifetime of that context. Copies of a [`Form`] and all linear
//! descendants share the same coordinates; re-observing equal bounds creates a
//! distinct coordinate.
//!
//! Internally a [`Form`] stores doubled integer coordinates `(mid2, coeff2)`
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

const MAX_TICK: i64 = 1_000_000_000;
const SLOTS: usize = 8;
const MAX_DOUBLED_TICK: i128 = 2 * (MAX_TICK as i128);

/// Fallible operation errors returned by [`Context::observe`] and [`Form`]
/// arithmetic.
///
/// Every variant is fieldless. On [`Error::Overflow`], witnessing corner
/// assignments (when desired for diagnostics) come from an external scalar
/// corner oracle rather than from this error value.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Error {
    /// An observation endpoint fell outside `[-1_000_000_000, 1_000_000_000]`.
    InputRange,
    /// An observation satisfied `lo > hi`.
    Reversed,
    /// All eight nonpoint source slots in the owning [`Context`] were already
    /// issued.
    Exhausted,
    /// Binary operands belonged to distinct [`Context`] owners.
    ContextMismatch,
    /// A multiplier fell outside `[-1_000_000_000, 1_000_000_000]`.
    ScaleRange,
    /// A merged candidate exceeded the per-call tick cap `[-1_000_000_000,
    /// 1_000_000_000]` (equivalently `|mid2| + sum |coeff2[j]| > 2_000_000_000`),
    /// or a checked integer intermediate failed.
    Overflow,
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let msg = match self {
            Self::InputRange => "observation endpoint outside [-1_000_000_000, 1_000_000_000]",
            Self::Reversed => "reversed observation endpoints (lo > hi)",
            Self::Exhausted => "all eight nonpoint source slots are exhausted",
            Self::ContextMismatch => "binary operands belong to different contexts",
            Self::ScaleRange => "scale gain outside [-1_000_000_000, 1_000_000_000]",
            Self::Overflow => "result exceeds [-1_000_000_000, 1_000_000_000] tick cap",
        };
        f.write_str(msg)
    }
}

impl core::error::Error for Error {}

/// Detached inspection snapshot of a [`Form`].
///
/// A [`Report`] carries exact integer endpoints `lo` and `hi`, doubled center
/// `mid2`, and eight signed doubled slot weights `coeff2` in issuance order.
/// Reports cannot be converted back into [`Form`] values.
///
/// ```compile_fail,E0277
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
pub struct Report {
    /// Tight lower enclosure endpoint in ticks.
    pub lo: i64,
    /// Tight upper enclosure endpoint in ticks.
    pub hi: i64,
    /// Doubled center coordinate (`lo + hi`).
    pub mid2: i64,
    /// Signed doubled noise weights in slot issuance order; unused slots are 0.
    pub coeff2: [i64; SLOTS],
}

/// Owner of one bounded eight-slot calibration experiment.
///
/// `Context` is intentionally non-zero-sized, non-`Clone`, `!Sync`, and does
/// not implement `PartialEq`, `Eq`, or `Hash`. Binary operations compare live
/// owners strictly by pointer identity (`core::ptr::eq`), never by value.
///
/// Cloning a `Context` is forbidden:
///
/// ```compile_fail,E0599
/// use interval_affine_rs::Context;
///
/// let ctx = Context::new();
/// let _dup = ctx.clone();
/// ```
///
/// Value equality on `Context` is forbidden:
///
/// ```compile_fail,E0369
/// use interval_affine_rs::Context;
///
/// let left = Context::new();
/// let right = Context::new();
/// let _ = left == right;
/// ```
pub struct Context {
    next_slot: Cell<u8>,
}

impl Default for Context {
    fn default() -> Self {
        Self::new()
    }
}

impl Context {
    /// Creates a fresh empty context with next slot index `0`.
    pub const fn new() -> Self {
        Self {
            next_slot: Cell::new(0),
        }
    }

    /// Observes a bounded integer-tick interval `[lo, hi]` owned by this
    /// context.
    ///
    /// - A point (`lo == hi`) produces an exact constant form without consuming
    ///   a slot, even when all eight slots have been issued.
    /// - A nonpoint (`lo < hi`) reserves the next slot in issuance order.
    ///
    /// Precedence on error (first wins): [`Error::InputRange`], then
    /// [`Error::Reversed`], then [`Error::Exhausted`]. On any error, no slot
    /// is consumed.
    pub fn observe(&self, lo: i64, hi: i64) -> Result<Form<'_>, Error> {
        if !(-MAX_TICK..=MAX_TICK).contains(&lo) || !(-MAX_TICK..=MAX_TICK).contains(&hi) {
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
            return Ok(Form {
                ctx: self,
                mid2,
                coeff2: [0; SLOTS],
            });
        }

        let slot = self.next_slot.get();
        if usize::from(slot) >= SLOTS {
            return Err(Error::Exhausted);
        }
        let next = slot.checked_add(1).ok_or(Error::Exhausted)?;
        let width_wide = i128::from(hi)
            .checked_sub(i128::from(lo))
            .ok_or(Error::Overflow)?;
        let width = i64::try_from(width_wide).map_err(|_| Error::Overflow)?;

        let mut coeff2 = [0i64; SLOTS];
        coeff2[usize::from(slot)] = width;
        self.next_slot.set(next);

        Ok(Form {
            ctx: self,
            mid2,
            coeff2,
        })
    }
}

/// Opaque, immutable, `Copy` affine form borrowing its owning [`Context`].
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
pub struct Form<'ctx> {
    ctx: &'ctx Context,
    mid2: i64,
    coeff2: [i64; SLOTS],
}

impl<'ctx> Form<'ctx> {
    fn from_wide(
        ctx: &'ctx Context,
        mid2_wide: i128,
        coeff2_wide: [i128; SLOTS],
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
        let mut coeff2 = [0i64; SLOTS];
        for (dst, &weight) in coeff2.iter_mut().zip(coeff2_wide.iter()) {
            *dst = i64::try_from(weight).map_err(|_| Error::Overflow)?;
        }
        Ok(Self { ctx, mid2, coeff2 })
    }

    /// Adds two forms belonging to the same [`Context`].
    ///
    /// Precedence on error: [`Error::ContextMismatch`] before any arithmetic or
    /// shortcut (even for points or zeros), then [`Error::Overflow`].
    pub fn add(&self, other: &Form<'ctx>) -> Result<Form<'ctx>, Error> {
        if !core::ptr::eq(self.ctx, other.ctx) {
            return Err(Error::ContextMismatch);
        }

        let mid2 = i128::from(self.mid2)
            .checked_add(i128::from(other.mid2))
            .ok_or(Error::Overflow)?;
        let mut coeff2 = [0i128; SLOTS];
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

    /// Subtracts `other` from `self` within the same [`Context`].
    ///
    /// Precedence on error: [`Error::ContextMismatch`] before any arithmetic or
    /// shortcut (even for points or zeros), then [`Error::Overflow`].
    pub fn sub(&self, other: &Form<'ctx>) -> Result<Form<'ctx>, Error> {
        if !core::ptr::eq(self.ctx, other.ctx) {
            return Err(Error::ContextMismatch);
        }

        let mid2 = i128::from(self.mid2)
            .checked_sub(i128::from(other.mid2))
            .ok_or(Error::Overflow)?;
        let mut coeff2 = [0i128; SLOTS];
        for ((dst, &lhs), &rhs) in coeff2
            .iter_mut()
            .zip(self.coeff2.iter())
            .zip(other.coeff2.iter())
        {
            let lhs_wide = i128::from(lhs);
            let rhs_wide = i128::from(rhs);
            *dst = if lhs_wide != 0 && rhs_wide != 0 {
                lhs_wide
                    .checked_abs()
                    .and_then(|a| rhs_wide.checked_abs().and_then(|b| a.checked_add(b)))
                    .ok_or(Error::Overflow)?
            } else {
                lhs_wide.checked_sub(rhs_wide).ok_or(Error::Overflow)?
            };
        }
        Self::from_wide(self.ctx, mid2, coeff2)
    }

    /// Multiplies `self` by an exact dimensionless integer `gain` in
    /// `[-1_000_000_000, 1_000_000_000]`.
    ///
    /// Scaling by `0` returns the zero form owned by `self`'s context.
    /// Precedence on error: [`Error::ScaleRange`] (even on a zero form), then
    /// [`Error::Overflow`].
    pub fn scale(&self, gain: i64) -> Result<Form<'ctx>, Error> {
        if !(-MAX_TICK..=MAX_TICK).contains(&gain) {
            return Err(Error::ScaleRange);
        }

        let gain_wide = i128::from(gain);
        let mid2 = i128::from(self.mid2)
            .checked_mul(gain_wide)
            .ok_or(Error::Overflow)?;
        let mut coeff2 = [0i128; SLOTS];
        for (dst, &weight) in coeff2.iter_mut().zip(self.coeff2.iter()) {
            *dst = i128::from(weight)
                .checked_mul(gain_wide)
                .ok_or(Error::Overflow)?;
        }
        Self::from_wide(self.ctx, mid2, coeff2)
    }

    /// Returns an exact, detached [`Report`] of this form's tight enclosure and
    /// doubled coordinates.
    ///
    /// Infallible: every stored [`Form`] upholds `|mid2| + sum_j |coeff2[j]| <=
    /// 2_000_000_000` and matching parity between `mid2` and `sum_j coeff2[j]`,
    /// so every intermediate stays well within `i64` range and both endpoint
    /// numerators divide evenly by `2`.
    pub fn report(&self) -> Report {
        let mut radius: i64 = 0;
        for &weight in &self.coeff2 {
            radius += weight.abs();
        }
        let lo = (self.mid2 - radius) / 2;
        let hi = (self.mid2 + radius) / 2;
        Report {
            lo,
            hi,
            mid2: self.mid2,
            coeff2: self.coeff2,
        }
    }
}
