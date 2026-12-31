//! Sound exact-integer nonlinear and rational affine operations and the
//! condensed error-budget form ([`CondensedForm`]).
//!
//! Every operation in this module runs in pure `#![no_std]` checked `i128`
//! arithmetic with zero floating-point types, zero heap allocation, and zero
//! recursion. Slot-weight splits truncate toward zero so the linear part never
//! inflates total radius, and every approximation or rounding residual is
//! enclosed outward with parity-aligned doubled-tick rounding.

use crate::{in_tick_range, ContextN, Error, FormN, MAX_DOUBLED_TICK};

const RECIP_PRECISION: i128 = 1024;
const RECIP_PRECISION_U128: u128 = 1024;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct PreRounded<const N: usize> {
    q: [i128; N],
    lo_num: i128,
    hi_num: i128,
    den: i128,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct ReciprocalParams {
    u_p: i128,
    z_p: i128,
    delta_p: i128,
    d_p: i128,
}

#[inline]
pub(crate) fn lin_parity_wide<const N: usize>(q: &[i128; N]) -> i128 {
    let mut parity: i128 = 0;
    for &weight in q {
        parity ^= weight & 1;
    }
    parity & 1
}

/// Minimal parity-aligned outward doubled-tick enclosure of
/// `[lo_num / den, hi_num / den]`.
///
/// Returns `(mid2_new, err2_new)` with `err2_new >= 0` satisfying:
/// - `mid2_new - err2_new <= lo_num / den` and `hi_num / den <= mid2_new + err2_new`
/// - `((mid2_new - err2_new) & 1) == (lin_parity & 1)`.
pub(crate) fn enclose_rational_doubled(
    lo_num: i128,
    hi_num: i128,
    den: i128,
    lin_parity: i128,
) -> Result<(i128, i128), Error> {
    if den <= 0 || lo_num > hi_num {
        return Err(Error::Overflow);
    }
    let parity = lin_parity & 1;
    let l0 = lo_num.div_euclid(den);
    let neg_hi = hi_num.checked_neg().ok_or(Error::Overflow)?;
    let u0 = neg_hi
        .div_euclid(den)
        .checked_neg()
        .ok_or(Error::Overflow)?;

    let l = if (l0 & 1) == parity {
        l0
    } else {
        l0.checked_sub(1).ok_or(Error::Overflow)?
    };
    let u = if (u0 & 1) == parity {
        u0
    } else {
        u0.checked_add(1).ok_or(Error::Overflow)?
    };

    let mid2 = l.checked_add(u).ok_or(Error::Overflow)? / 2;
    let err2 = u.checked_sub(l).ok_or(Error::Overflow)? / 2;
    Ok((mid2, err2))
}

fn chebyshev_reciprocal_params(a: i64, b: i64) -> Result<ReciprocalParams, Error> {
    if a <= 0 || b < a {
        return Err(Error::DivisionByZero);
    }
    let a_u = u128::try_from(a).map_err(|_| Error::Overflow)?;
    let b_u = u128::try_from(b).map_err(|_| Error::Overflow)?;
    let ab_u = a_u.checked_mul(b_u).ok_or(Error::Overflow)?;
    let radicand = 4u128
        .checked_mul(ab_u)
        .ok_or(Error::Overflow)?
        .checked_mul(RECIP_PRECISION_U128)
        .ok_or(Error::Overflow)?
        .checked_mul(RECIP_PRECISION_U128)
        .ok_or(Error::Overflow)?;
    let u_p = i128::try_from(radicand.isqrt()).map_err(|_| Error::Overflow)?;
    let a_plus_b_p = i128::from(a)
        .checked_add(i128::from(b))
        .ok_or(Error::Overflow)?
        .checked_mul(RECIP_PRECISION)
        .ok_or(Error::Overflow)?;
    let delta_p = a_plus_b_p.checked_sub(u_p).ok_or(Error::Overflow)?;
    let z_p = a_plus_b_p.checked_add(u_p).ok_or(Error::Overflow)?;
    let ab_i = i128::try_from(ab_u).map_err(|_| Error::Overflow)?;
    let d_p = 2i128
        .checked_mul(ab_i)
        .ok_or(Error::Overflow)?
        .checked_mul(RECIP_PRECISION)
        .ok_or(Error::Overflow)?;
    Ok(ReciprocalParams {
        u_p,
        z_p,
        delta_p,
        d_p,
    })
}

fn pre_scale_rational<const N: usize>(
    m_x: i64,
    c_x: &[i64; N],
    err2_x: i64,
    num: i64,
    den: i64,
) -> Result<PreRounded<N>, Error> {
    let d = i128::from(den).abs();
    let n = if den < 0 {
        -i128::from(num)
    } else {
        i128::from(num)
    };

    let mut q = [0i128; N];
    let mut rem: i128 = 0;
    for j in 0..N {
        let p_j = n.checked_mul(i128::from(c_x[j])).ok_or(Error::Overflow)?;
        let q_j = p_j / d;
        let qd = q_j.checked_mul(d).ok_or(Error::Overflow)?;
        let r_j = p_j.checked_sub(qd).ok_or(Error::Overflow)?;
        q[j] = q_j;
        let abs_r = r_j.checked_abs().ok_or(Error::Overflow)?;
        rem = rem.checked_add(abs_r).ok_or(Error::Overflow)?;
    }

    let abs_n = n.checked_abs().ok_or(Error::Overflow)?;
    let anon_rem = abs_n
        .checked_mul(i128::from(err2_x))
        .ok_or(Error::Overflow)?;
    rem = rem.checked_add(anon_rem).ok_or(Error::Overflow)?;

    let center = n.checked_mul(i128::from(m_x)).ok_or(Error::Overflow)?;
    let lo_num = center.checked_sub(rem).ok_or(Error::Overflow)?;
    let hi_num = center.checked_add(rem).ok_or(Error::Overflow)?;
    Ok(PreRounded {
        q,
        lo_num,
        hi_num,
        den: d,
    })
}

fn pre_mul<const N: usize>(
    m_x: i64,
    c_x: &[i64; N],
    err2_x: i64,
    m_y: i64,
    c_y: &[i64; N],
    err2_y: i64,
) -> Result<PreRounded<N>, Error> {
    let mx = i128::from(m_x);
    let my = i128::from(m_y);
    let ex = i128::from(err2_x);
    let ey = i128::from(err2_y);

    let mut q = [0i128; N];
    let mut rho_abs: i128 = 0;
    let mut r_x: i128 = 0;
    let mut r_y: i128 = 0;
    let mut d_pos: i128 = 0;
    let mut d_neg: i128 = 0;
    let mut d_abs: i128 = 0;

    for j in 0..N {
        let cx = i128::from(c_x[j]);
        let cy = i128::from(c_y[j]);
        let term_a = mx.checked_mul(cy).ok_or(Error::Overflow)?;
        let term_b = my.checked_mul(cx).ok_or(Error::Overflow)?;
        let w_j = term_a.checked_add(term_b).ok_or(Error::Overflow)?;
        let q_j = w_j / 2;
        let rho_j = w_j - 2 * q_j;
        q[j] = q_j;
        rho_abs = rho_abs.checked_add(rho_j.abs()).ok_or(Error::Overflow)?;

        r_x = r_x.checked_add(cx.abs()).ok_or(Error::Overflow)?;
        r_y = r_y.checked_add(cy.abs()).ok_or(Error::Overflow)?;

        let prod = cx.checked_mul(cy).ok_or(Error::Overflow)?;
        if prod > 0 {
            d_pos = d_pos.checked_add(prod).ok_or(Error::Overflow)?;
            d_abs = d_abs.checked_add(prod).ok_or(Error::Overflow)?;
        } else if prod < 0 {
            d_neg = d_neg.checked_add(prod).ok_or(Error::Overflow)?;
            let neg_prod = prod.checked_neg().ok_or(Error::Overflow)?;
            d_abs = d_abs.checked_add(neg_prod).ok_or(Error::Overflow)?;
        }
    }

    let off = r_x
        .checked_mul(r_y)
        .ok_or(Error::Overflow)?
        .checked_sub(d_abs)
        .ok_or(Error::Overflow)?;

    let e_anon_1 = ex
        .checked_mul(my.abs().checked_add(r_y).ok_or(Error::Overflow)?)
        .ok_or(Error::Overflow)?;
    let e_anon_2 = ey
        .checked_mul(mx.abs().checked_add(r_x).ok_or(Error::Overflow)?)
        .ok_or(Error::Overflow)?;
    let e_anon_3 = ex.checked_mul(ey).ok_or(Error::Overflow)?;
    let e_anon = e_anon_1
        .checked_add(e_anon_2)
        .ok_or(Error::Overflow)?
        .checked_add(e_anon_3)
        .ok_or(Error::Overflow)?;

    let base = mx.checked_mul(my).ok_or(Error::Overflow)?;
    let lo_num = base
        .checked_add(d_neg)
        .ok_or(Error::Overflow)?
        .checked_sub(off)
        .ok_or(Error::Overflow)?
        .checked_sub(rho_abs)
        .ok_or(Error::Overflow)?
        .checked_sub(e_anon)
        .ok_or(Error::Overflow)?;
    let hi_num = base
        .checked_add(d_pos)
        .ok_or(Error::Overflow)?
        .checked_add(off)
        .ok_or(Error::Overflow)?
        .checked_add(rho_abs)
        .ok_or(Error::Overflow)?
        .checked_add(e_anon)
        .ok_or(Error::Overflow)?;

    Ok(PreRounded {
        q,
        lo_num,
        hi_num,
        den: 2,
    })
}

fn pre_square<const N: usize>(
    m_x: i64,
    c_x: &[i64; N],
    err2_x: i64,
) -> Result<PreRounded<N>, Error> {
    let mx = i128::from(m_x);
    let ex = i128::from(err2_x);

    let mut q = [0i128; N];
    let mut r_x: i128 = 0;
    for j in 0..N {
        let cx = i128::from(c_x[j]);
        q[j] = mx.checked_mul(cx).ok_or(Error::Overflow)?;
        r_x = r_x.checked_add(cx.abs()).ok_or(Error::Overflow)?;
    }

    let total_r = r_x.checked_add(ex).ok_or(Error::Overflow)?;
    let quad_max = total_r.checked_mul(total_r).ok_or(Error::Overflow)?;
    let anon_lin = 2i128
        .checked_mul(mx.abs())
        .ok_or(Error::Overflow)?
        .checked_mul(ex)
        .ok_or(Error::Overflow)?;

    let base = mx.checked_mul(mx).ok_or(Error::Overflow)?;
    let lo_num = base.checked_sub(anon_lin).ok_or(Error::Overflow)?;
    let hi_num = base
        .checked_add(anon_lin)
        .ok_or(Error::Overflow)?
        .checked_add(quad_max)
        .ok_or(Error::Overflow)?;

    Ok(PreRounded {
        q,
        lo_num,
        hi_num,
        den: 2,
    })
}

#[allow(clippy::too_many_arguments)]
fn pre_scaled_affine_div<const N: usize>(
    m_x: i64,
    c_x: &[i64; N],
    err2_x: i64,
    m_y: i64,
    c_y: &[i64; N],
    err2_y: i64,
    y_lo: i64,
    y_hi: i64,
    scale: i64,
) -> Result<PreRounded<N>, Error> {
    let (s_norm, my_norm, neg_y, a, b) = if y_hi < 0 {
        (-i128::from(scale), -i128::from(m_y), true, -y_hi, -y_lo)
    } else {
        (i128::from(scale), i128::from(m_y), false, y_lo, y_hi)
    };

    let params = chebyshev_reciprocal_params(a, b)?;
    let p_my = RECIP_PRECISION
        .checked_mul(my_norm)
        .ok_or(Error::Overflow)?;
    let k_p = params.z_p.checked_sub(p_my).ok_or(Error::Overflow)?;
    let d_p = params.d_p;

    let mx = i128::from(m_x);
    let ex = i128::from(err2_x);
    let ey = i128::from(err2_y);
    let p_mx = RECIP_PRECISION.checked_mul(mx).ok_or(Error::Overflow)?;

    let mut q = [0i128; N];
    let mut rho_sum: i128 = 0;
    let mut r_x: i128 = 0;
    let mut r_y: i128 = 0;
    let mut d_pos: i128 = 0;
    let mut d_neg: i128 = 0;
    let mut d_abs: i128 = 0;

    for j in 0..N {
        let cx = i128::from(c_x[j]);
        let cy = if neg_y {
            -i128::from(c_y[j])
        } else {
            i128::from(c_y[j])
        };
        let kp_cx = k_p.checked_mul(cx).ok_or(Error::Overflow)?;
        let pmx_cy = p_mx.checked_mul(cy).ok_or(Error::Overflow)?;
        let diff = kp_cx.checked_sub(pmx_cy).ok_or(Error::Overflow)?;
        let w_j = s_norm.checked_mul(diff).ok_or(Error::Overflow)?;
        let q_j = w_j / d_p;
        let qd = q_j.checked_mul(d_p).ok_or(Error::Overflow)?;
        let rho_j = w_j.checked_sub(qd).ok_or(Error::Overflow)?;
        q[j] = q_j;
        let abs_rho = rho_j.checked_abs().ok_or(Error::Overflow)?;
        rho_sum = rho_sum.checked_add(abs_rho).ok_or(Error::Overflow)?;

        r_x = r_x.checked_add(cx.abs()).ok_or(Error::Overflow)?;
        r_y = r_y.checked_add(cy.abs()).ok_or(Error::Overflow)?;

        let prod = cx.checked_mul(cy).ok_or(Error::Overflow)?;
        if prod > 0 {
            d_pos = d_pos.checked_add(prod).ok_or(Error::Overflow)?;
            d_abs = d_abs.checked_add(prod).ok_or(Error::Overflow)?;
        } else if prod < 0 {
            d_neg = d_neg.checked_add(prod).ok_or(Error::Overflow)?;
            let neg_prod = prod.checked_neg().ok_or(Error::Overflow)?;
            d_abs = d_abs.checked_add(neg_prod).ok_or(Error::Overflow)?;
        }
    }

    let off = r_x
        .checked_mul(r_y)
        .ok_or(Error::Overflow)?
        .checked_sub(d_abs)
        .ok_or(Error::Overflow)?;
    let q_min = d_neg.checked_sub(off).ok_or(Error::Overflow)?;
    let q_max = d_pos.checked_add(off).ok_or(Error::Overflow)?;

    let neg_s_p = s_norm
        .checked_neg()
        .ok_or(Error::Overflow)?
        .checked_mul(RECIP_PRECISION)
        .ok_or(Error::Overflow)?;
    let t1 = neg_s_p.checked_mul(q_min).ok_or(Error::Overflow)?;
    let t2 = neg_s_p.checked_mul(q_max).ok_or(Error::Overflow)?;
    let (t_min, t_max) = if t1 <= t2 { (t1, t2) } else { (t2, t1) };

    let abs_s = s_norm.checked_abs().ok_or(Error::Overflow)?;
    let delta_eff = params
        .delta_p
        .checked_add(RECIP_PRECISION.checked_mul(ey).ok_or(Error::Overflow)?)
        .ok_or(Error::Overflow)?;
    let m_x_total = mx
        .abs()
        .checked_add(r_x)
        .ok_or(Error::Overflow)?
        .checked_add(ex)
        .ok_or(Error::Overflow)?;
    let e_recip_1 = abs_s
        .checked_mul(delta_eff)
        .ok_or(Error::Overflow)?
        .checked_mul(m_x_total)
        .ok_or(Error::Overflow)?;
    let kp_plus_pry = k_p
        .checked_abs()
        .ok_or(Error::Overflow)?
        .checked_add(RECIP_PRECISION.checked_mul(r_y).ok_or(Error::Overflow)?)
        .ok_or(Error::Overflow)?;
    let e_recip_2 = abs_s
        .checked_mul(ex)
        .ok_or(Error::Overflow)?
        .checked_mul(kp_plus_pry)
        .ok_or(Error::Overflow)?;
    let e_recip = e_recip_1.checked_add(e_recip_2).ok_or(Error::Overflow)?;

    let center = s_norm
        .checked_mul(mx)
        .ok_or(Error::Overflow)?
        .checked_mul(k_p)
        .ok_or(Error::Overflow)?;
    let lo_num = center
        .checked_add(t_min)
        .ok_or(Error::Overflow)?
        .checked_sub(e_recip)
        .ok_or(Error::Overflow)?
        .checked_sub(rho_sum)
        .ok_or(Error::Overflow)?;
    let hi_num = center
        .checked_add(t_max)
        .ok_or(Error::Overflow)?
        .checked_add(e_recip)
        .ok_or(Error::Overflow)?
        .checked_add(rho_sum)
        .ok_or(Error::Overflow)?;

    Ok(PreRounded {
        q,
        lo_num,
        hi_num,
        den: d_p,
    })
}

impl<'ctx, const N: usize> FormN<'ctx, N> {
    fn finalize_pre_rounded(&self, pre: PreRounded<N>) -> Result<FormN<'ctx, N>, Error> {
        let parity = lin_parity_wide(&pre.q);
        let (mid2_new, err2_new) =
            enclose_rational_doubled(pre.lo_num, pre.hi_num, pre.den, parity)?;
        FormN::from_wide_with_error(self.ctx_ref(), mid2_new, pre.q, err2_new)
    }

    /// Multiplies `self` by an exact rational `num / den`, enclosing any
    /// rounding residual into at most one fresh noise slot.
    ///
    /// When `den == 1`, no slot is consumed and the result matches
    /// [`FormN::scale`].
    ///
    /// Precedence on error: [`Error::DivisionByZero`] when `den == 0`, then
    /// [`Error::ScaleRange`] when `num` or `den` falls outside
    /// `[-1_000_000_000, 1_000_000_000]`, then [`Error::Overflow`], then
    /// [`Error::Exhausted`]. On any error, no slot is consumed.
    pub fn scale_rational(&self, num: i64, den: i64) -> Result<FormN<'ctx, N>, Error> {
        if den == 0 {
            return Err(Error::DivisionByZero);
        }
        if !in_tick_range(num) || !in_tick_range(den) {
            return Err(Error::ScaleRange);
        }
        let pre = pre_scale_rational(self.mid2_raw(), self.coeff2_raw(), 0, num, den)?;
        self.finalize_pre_rounded(pre)
    }

    /// Multiplies two affine forms within the same [`ContextN`], absorbing any
    /// quadratic and rounding residual into at most one fresh noise slot.
    ///
    /// When either operand is an exact constant point, zero slots are consumed
    /// and the result matches [`FormN::scale`].
    ///
    /// Precedence on error: [`Error::ContextMismatch`], then
    /// [`Error::Overflow`], then [`Error::Exhausted`]. On any error, no slot
    /// is consumed.
    pub fn mul(&self, other: &FormN<'ctx, N>) -> Result<FormN<'ctx, N>, Error> {
        if !core::ptr::eq(self.ctx_ref(), other.ctx_ref()) {
            return Err(Error::ContextMismatch);
        }
        let pre = pre_mul(
            self.mid2_raw(),
            self.coeff2_raw(),
            0,
            other.mid2_raw(),
            other.coeff2_raw(),
            0,
        )?;
        self.finalize_pre_rounded(pre)
    }

    /// Computes a sound Chebyshev enclosure of `self * self` exploiting
    /// non-negativity of the quadratic term, absorbing any residual into at
    /// most one fresh noise slot.
    ///
    /// Precedence on error: [`Error::Overflow`], then [`Error::Exhausted`]. On
    /// any error, no slot is consumed.
    pub fn square(&self) -> Result<FormN<'ctx, N>, Error> {
        let pre = pre_square(self.mid2_raw(), self.coeff2_raw(), 0)?;
        self.finalize_pre_rounded(pre)
    }

    /// Divides `self` by `denom` (`scale = 1`) via exact-integer Chebyshev
    /// reciprocal linearization, preserving shared-slot correlations.
    ///
    /// Precedence on error: [`Error::ContextMismatch`], then
    /// [`Error::DivisionByZero`] (when `denom`'s enclosure contains `0`), then
    /// [`Error::Overflow`], then [`Error::Exhausted`].
    pub fn affine_div(&self, denom: &FormN<'ctx, N>) -> Result<FormN<'ctx, N>, Error> {
        self.scaled_affine_div(denom, 1)
    }

    /// Computes a sound enclosure of `scale * self / denom` via exact-integer
    /// Chebyshev reciprocal linearization, preserving shared-slot correlations.
    ///
    /// Precedence on error: [`Error::ContextMismatch`], then
    /// [`Error::ScaleRange`], then [`Error::DivisionByZero`] (checked even when
    /// `scale == 0` or `self` is zero), then [`Error::Overflow`], then
    /// [`Error::Exhausted`]. On any error, no slot is consumed.
    pub fn scaled_affine_div(
        &self,
        denom: &FormN<'ctx, N>,
        scale: i64,
    ) -> Result<FormN<'ctx, N>, Error> {
        if !core::ptr::eq(self.ctx_ref(), denom.ctx_ref()) {
            return Err(Error::ContextMismatch);
        }
        if !in_tick_range(scale) {
            return Err(Error::ScaleRange);
        }
        let d_rep = denom.report();
        if d_rep.lo <= 0 && d_rep.hi >= 0 {
            return Err(Error::DivisionByZero);
        }
        if d_rep.lo == d_rep.hi {
            return self.scale_rational(scale, d_rep.lo);
        }
        if scale == 0 {
            return FormN::from_wide(self.ctx_ref(), 0, [0i128; N]);
        }

        let pre = pre_scaled_affine_div(
            self.mid2_raw(),
            self.coeff2_raw(),
            0,
            denom.mid2_raw(),
            denom.coeff2_raw(),
            0,
            d_rep.lo,
            d_rep.hi,
            scale,
        )?;
        self.finalize_pre_rounded(pre)
    }

    /// Converts this [`FormN`] into a [`CondensedForm`] with zero anonymous
    /// error (`err2 == 0`).
    pub fn into_condensed(self) -> CondensedForm<'ctx, N> {
        CondensedForm::from(self)
    }
}

/// Detached inspection snapshot of a [`CondensedForm`].
///
/// Carries tight integer endpoints `lo` and `hi`, doubled center `mid2`,
/// shared slot weights `coeff2`, and non-negative anonymous error radius
/// `err2`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CondensedReport<const N: usize> {
    /// Tight lower enclosure endpoint in ticks.
    pub lo: i64,
    /// Tight upper enclosure endpoint in ticks.
    pub hi: i64,
    /// Doubled center coordinate (`lo + hi`).
    pub mid2: i64,
    /// Signed doubled weights for shared context slots.
    pub coeff2: [i64; N],
    /// Non-negative doubled radius of unshared anonymous approximation noise.
    pub err2: i64,
}

impl<const N: usize> CondensedReport<N> {
    /// Returns the enclosure width `hi - lo` in ticks.
    pub fn width(&self) -> i64 {
        self.hi.saturating_sub(self.lo)
    }

    /// Returns the total doubled noise radius `sum_j |coeff2[j]| + err2`.
    pub fn radius2(&self) -> i64 {
        let mut total: u128 = u128::from(self.err2.unsigned_abs());
        for &weight in &self.coeff2 {
            total = total.saturating_add(u128::from(weight.unsigned_abs()));
        }
        i64::try_from(total).unwrap_or(i64::MAX)
    }
}

/// Affine form with a dedicated unshared anonymous error budget (`err2 >= 0`).
///
/// Unlike [`FormN`], nonlinear and rational operations on [`CondensedForm`]
/// accumulate approximation and rounding residuals into `err2` without
/// consuming slots from the owning [`ContextN`], enabling arbitrarily long
/// nonlinear chains inside a fixed-capacity context.
///
/// A `CondensedForm` cannot outlive its [`ContextN`]:
///
/// ```compile_fail,E0597
/// use interval_affine_rs::Context;
///
/// let escaped = {
///     let ctx = Context::new();
///     ctx.observe(1, 4).unwrap().into_condensed()
/// };
/// let _ = escaped.report();
/// ```
///
/// A `CondensedForm` cannot be sent to another thread:
///
/// ```compile_fail,E0277
/// use interval_affine_rs::Context;
///
/// let ctx = Context::new();
/// let form = ctx.observe(1, 4).unwrap().into_condensed();
/// std::thread::scope(|scope| {
///     scope.spawn(move || {
///         let _ = form.report();
///     });
/// });
/// ```
///
/// Value equality on `CondensedForm` is forbidden:
///
/// ```compile_fail,E0369
/// use interval_affine_rs::Context;
///
/// let ctx = Context::new();
/// let first = ctx.observe(1, 4).unwrap().into_condensed();
/// let second = ctx.observe(1, 4).unwrap().into_condensed();
/// let _ = first == second;
/// ```
///
/// Forging a `CondensedForm` directly is forbidden (private fields):
///
/// ```compile_fail,E0451
/// use interval_affine_rs::{CondensedForm, Context};
///
/// let ctx = Context::new();
/// let _forged = CondensedForm {
///     ctx: &ctx,
///     mid2: 0,
///     coeff2: [0; 8],
///     err2: 0,
/// };
/// ```
#[derive(Clone, Copy)]
pub struct CondensedForm<'ctx, const N: usize> {
    ctx: &'ctx ContextN<N>,
    mid2: i64,
    coeff2: [i64; N],
    err2: i64,
}

impl<'ctx, const N: usize> From<FormN<'ctx, N>> for CondensedForm<'ctx, N> {
    fn from(form: FormN<'ctx, N>) -> Self {
        Self {
            ctx: form.ctx_ref(),
            mid2: form.mid2_raw(),
            coeff2: *form.coeff2_raw(),
            err2: 0,
        }
    }
}

impl<'ctx, const N: usize> CondensedForm<'ctx, N> {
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

    #[inline]
    pub(crate) fn err2_raw(&self) -> i64 {
        self.err2
    }

    pub(crate) fn from_wide_condensed(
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
        Ok(Self {
            ctx,
            mid2,
            coeff2,
            err2,
        })
    }

    fn finalize_pre_rounded(&self, pre: PreRounded<N>) -> Result<Self, Error> {
        let parity = lin_parity_wide(&pre.q);
        let (mid2_new, err2_new) =
            enclose_rational_doubled(pre.lo_num, pre.hi_num, pre.den, parity)?;
        Self::from_wide_condensed(self.ctx, mid2_new, pre.q, err2_new)
    }

    /// Promotes this [`CondensedForm`] back into a [`FormN`].
    ///
    /// Consumes zero slots if `err2 == 0`, or reserves one fresh slot for
    /// `err2 > 0`. On [`Error::Exhausted`], the owning [`ContextN`] is left
    /// unmodified.
    pub fn try_into_form(&self) -> Result<FormN<'ctx, N>, Error> {
        let mut coeff2_wide = [0i128; N];
        for (dst, &weight) in coeff2_wide.iter_mut().zip(self.coeff2_raw().iter()) {
            *dst = i128::from(weight);
        }
        FormN::from_wide_with_error(
            self.ctx_ref(),
            i128::from(self.mid2_raw()),
            coeff2_wide,
            i128::from(self.err2_raw()),
        )
    }

    /// Adds two condensed forms within the same [`ContextN`].
    ///
    /// Shared slot weights add with correlation; anonymous error radii always
    /// add (`self.err2 + other.err2`).
    pub fn add(&self, other: &CondensedForm<'ctx, N>) -> Result<Self, Error> {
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
        let err2 = i128::from(self.err2)
            .checked_add(i128::from(other.err2))
            .ok_or(Error::Overflow)?;
        Self::from_wide_condensed(self.ctx, mid2, coeff2, err2)
    }

    /// Subtracts `other` from `self` within the same [`ContextN`].
    ///
    /// Shared slot weights cancel where correlated, while unshared anonymous
    /// error radii always add (`self.err2 + other.err2`) to preserve soundness.
    pub fn sub(&self, other: &CondensedForm<'ctx, N>) -> Result<Self, Error> {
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
        let err2 = i128::from(self.err2)
            .checked_add(i128::from(other.err2))
            .ok_or(Error::Overflow)?;
        Self::from_wide_condensed(self.ctx, mid2, coeff2, err2)
    }

    /// Negates `self` exactly while preserving its non-negative anonymous error
    /// radius.
    pub fn neg(&self) -> Self {
        let mut coeff2 = [0i64; N];
        for (dst, &weight) in coeff2.iter_mut().zip(self.coeff2.iter()) {
            *dst = -weight;
        }
        Self {
            ctx: self.ctx,
            mid2: -self.mid2,
            coeff2,
            err2: self.err2,
        }
    }

    /// Adds a constant integer offset `delta` ticks to `self`.
    pub fn shift(&self, delta: i64) -> Result<Self, Error> {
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
        Self::from_wide_condensed(self.ctx, mid2, coeff2, i128::from(self.err2))
    }

    /// Multiplies `self` by an exact integer `gain` in
    /// `[-1_000_000_000, 1_000_000_000]`.
    pub fn scale(&self, gain: i64) -> Result<Self, Error> {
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
        let err2 = i128::from(self.err2)
            .checked_mul(gain_wide.abs())
            .ok_or(Error::Overflow)?;
        Self::from_wide_condensed(self.ctx, mid2, coeff2, err2)
    }

    /// Multiplies `self` by `num / den` without consuming any context slot.
    pub fn scale_rational(&self, num: i64, den: i64) -> Result<Self, Error> {
        if den == 0 {
            return Err(Error::DivisionByZero);
        }
        if !in_tick_range(num) || !in_tick_range(den) {
            return Err(Error::ScaleRange);
        }
        let pre = pre_scale_rational(self.mid2, &self.coeff2, self.err2, num, den)?;
        self.finalize_pre_rounded(pre)
    }

    /// Multiplies two condensed forms within the same [`ContextN`] without
    /// consuming any context slot.
    pub fn mul(&self, other: &CondensedForm<'ctx, N>) -> Result<Self, Error> {
        if !core::ptr::eq(self.ctx, other.ctx) {
            return Err(Error::ContextMismatch);
        }
        let pre = pre_mul(
            self.mid2,
            &self.coeff2,
            self.err2,
            other.mid2,
            &other.coeff2,
            other.err2,
        )?;
        self.finalize_pre_rounded(pre)
    }

    /// Computes a sound Chebyshev enclosure of `self * self` without consuming
    /// any context slot.
    pub fn square(&self) -> Result<Self, Error> {
        let pre = pre_square(self.mid2, &self.coeff2, self.err2)?;
        self.finalize_pre_rounded(pre)
    }

    /// Divides `self` by `denom` (`scale = 1`) without consuming any context
    /// slot.
    pub fn affine_div(&self, denom: &CondensedForm<'ctx, N>) -> Result<Self, Error> {
        self.scaled_affine_div(denom, 1)
    }

    /// Computes a sound enclosure of `scale * self / denom` without consuming
    /// any context slot.
    pub fn scaled_affine_div(
        &self,
        denom: &CondensedForm<'ctx, N>,
        scale: i64,
    ) -> Result<Self, Error> {
        if !core::ptr::eq(self.ctx, denom.ctx) {
            return Err(Error::ContextMismatch);
        }
        if !in_tick_range(scale) {
            return Err(Error::ScaleRange);
        }
        let d_rep = denom.report();
        if d_rep.lo <= 0 && d_rep.hi >= 0 {
            return Err(Error::DivisionByZero);
        }
        if d_rep.lo == d_rep.hi {
            return self.scale_rational(scale, d_rep.lo);
        }
        if scale == 0 {
            return Self::from_wide_condensed(self.ctx, 0, [0i128; N], 0);
        }

        let pre = pre_scaled_affine_div(
            self.mid2,
            &self.coeff2,
            self.err2,
            denom.mid2,
            &denom.coeff2,
            denom.err2,
            d_rep.lo,
            d_rep.hi,
            scale,
        )?;
        self.finalize_pre_rounded(pre)
    }

    /// Returns a detached [`CondensedReport`] with tight integer endpoints.
    pub fn report(&self) -> CondensedReport<N> {
        let mut radius: i64 = self.err2;
        for &weight in &self.coeff2 {
            radius += weight.abs();
        }
        let lo = (self.mid2 - radius) / 2;
        let hi = (self.mid2 + radius) / 2;
        CondensedReport {
            lo,
            hi,
            mid2: self.mid2,
            coeff2: self.coeff2,
            err2: self.err2,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::{
        chebyshev_reciprocal_params, enclose_rational_doubled, pre_mul, pre_scale_rational,
        pre_scaled_affine_div, pre_square, RECIP_PRECISION,
    };

    #[test]
    fn chebyshev_reciprocal_params_exact_isqrt_and_bounds() {
        let pairs: &[(i64, i64)] = &[
            (1, 2),
            (1, 3),
            (2, 5),
            (3, 7),
            (10, 13),
            (10, 21),
            (100, 104),
            (999, 1007),
            (1, 1000),
            (999_999_999, 1_000_000_000),
        ];

        for &(a, b) in pairs {
            let params = chebyshev_reciprocal_params(a, b).expect("valid positive interval");
            let radicand = 4u128 * (a as u128) * (b as u128) * 1024u128 * 1024u128;
            let u = u128::try_from(params.u_p).expect("u_p >= 0");
            assert!(
                u * u <= radicand && radicand < (u + 1) * (u + 1),
                "u_p must be exact floor isqrt for [{a}, {b}]: u={u}, radicand={radicand}"
            );

            // Check exact cross-multiplied reciprocal containment at dense rational points
            // y = y_num / y_den in [a, b], including the exact tangent neighborhood sqrt(a*b).
            let target_const = 2i128 * i128::from(a) * i128::from(b) * RECIP_PRECISION;
            let steps: i128 = 64;
            for step in 0..=steps {
                let y_num = i128::from(a) * steps + (i128::from(b) - i128::from(a)) * step;
                let y_den = steps;
                let lhs_lo =
                    ((params.z_p - params.delta_p) * y_den - 2 * RECIP_PRECISION * y_num) * y_num;
                let lhs_hi =
                    ((params.z_p + params.delta_p) * y_den - 2 * RECIP_PRECISION * y_num) * y_num;
                let mid_rhs = target_const * y_den * y_den;
                assert!(
                    lhs_lo <= mid_rhs && mid_rhs <= lhs_hi,
                    "reciprocal bound violated on [{a}, {b}] at step {step}"
                );
            }

            // Probe exact integer tangent neighborhood around floor/ceil of sqrt(a * b * 16^2) / 16.
            let y_den = 16i128;
            let ab_scaled = (a as u128) * (b as u128) * 256u128;
            let root_floor = ab_scaled.isqrt() as i128;
            for delta in -2i128..=2i128 {
                let y_num =
                    (root_floor + delta).clamp(i128::from(a) * y_den, i128::from(b) * y_den);
                let lhs_lo =
                    ((params.z_p - params.delta_p) * y_den - 2 * RECIP_PRECISION * y_num) * y_num;
                let lhs_hi =
                    ((params.z_p + params.delta_p) * y_den - 2 * RECIP_PRECISION * y_num) * y_num;
                let mid_rhs = target_const * y_den * y_den;
                assert!(
                    lhs_lo <= mid_rhs && mid_rhs <= lhs_hi,
                    "tangent neighborhood reciprocal bound violated on [{a}, {b}] at y={y_num}/{y_den}"
                );
            }
        }
    }

    #[test]
    fn pre_rounding_residual_bounds_mul_square_scale_div() {
        // Sample grid e_j, xi in {-1, -1/2, 0, 1/2, 1} scaled by 2 => {-2, -1, 0, 1, 2}.
        let grid: [i128; 5] = [-2, -1, 0, 1, 2];

        struct MulCase {
            mx: i64,
            cx: [i64; 2],
            ex: i64,
            my: i64,
            cy: [i64; 2],
            ey: i64,
        }
        // 1. pre_mul: cover odd w_j (|rho_j| == 1), off-diagonal cross terms, and err2_x * err2_y.
        let mul_cases = [
            MulCase {
                mx: 1,
                cx: [1, 0],
                ex: 0,
                my: 1,
                cy: [1, 0],
                ey: 0,
            },
            MulCase {
                mx: 3,
                cx: [1, 2],
                ex: 0,
                my: 5,
                cy: [3, -1],
                ey: 0,
            },
            MulCase {
                mx: 1,
                cx: [3, 0],
                ex: 0,
                my: 2,
                cy: [0, 1],
                ey: 0,
            },
            MulCase {
                mx: 0,
                cx: [0, 0],
                ex: 2,
                my: 0,
                cy: [0, 0],
                ey: 4,
            },
            MulCase {
                mx: 3,
                cx: [1, -2],
                ex: 2,
                my: -5,
                cy: [2, 1],
                ey: 2,
            },
        ];
        for case in &mul_cases {
            let (mx, cx, ex, my, cy, ey) = (case.mx, case.cx, case.ex, case.my, case.cy, case.ey);
            let pre = pre_mul(mx, &cx, ex, my, &cy, ey).expect("pre_mul");
            for &e0 in &grid {
                for &e1 in &grid {
                    for &xi_x in &[-2i128, 0, 2] {
                        for &xi_y in &[-2i128, 0, 2] {
                            // 4 * x = 2 * mx + cx0 * e0 + cx1 * e1 + ex * xi_x
                            let x4 = 2 * i128::from(mx)
                                + i128::from(cx[0]) * e0
                                + i128::from(cx[1]) * e1
                                + i128::from(ex) * xi_x;
                            let y4 = 2 * i128::from(my)
                                + i128::from(cy[0]) * e0
                                + i128::from(cy[1]) * e1
                                + i128::from(ey) * xi_y;
                            // 2 * exact(x*y) = (x4 * y4) / 8
                            // linear = (q0 * e0 + q1 * e1) / 2 = 4 * (q0 * e0 + q1 * e1) / 8
                            // (2 * exact - linear) * den = (x4 * y4 - 4 * (q0*e0 + q1*e1)) * den / 8
                            let lin2 = pre.q[0] * e0 + pre.q[1] * e1;
                            let num8 = (x4 * y4 - 4 * lin2) * pre.den;
                            assert!(
                                pre.lo_num * 8 <= num8 && num8 <= pre.hi_num * 8,
                                "pre_mul residual bound violated"
                            );
                        }
                    }
                }
            }
        }

        // 2. pre_square: cover FormN and CondensedForm with m_x == 0, r_x == 0, err2_x > 0.
        let sq_cases: &[(i64, [i64; 2], i64)] = &[
            (5, [3, 0], 0),
            (1, [2, -3], 0),
            (0, [0, 0], 4),
            (3, [1, -2], 4),
        ];
        for &(mx, cx, ex) in sq_cases {
            let pre = pre_square(mx, &cx, ex).expect("pre_square");
            for &e0 in &grid {
                for &e1 in &grid {
                    for &xi_x in &[-2i128, 0, 2] {
                        let x4 = 2 * i128::from(mx)
                            + i128::from(cx[0]) * e0
                            + i128::from(cx[1]) * e1
                            + i128::from(ex) * xi_x;
                        let lin2 = pre.q[0] * e0 + pre.q[1] * e1;
                        let num8 = (x4 * x4 - 4 * lin2) * pre.den;
                        assert!(
                            pre.lo_num * 8 <= num8 && num8 <= pre.hi_num * 8,
                            "pre_square residual bound violated"
                        );
                    }
                }
            }
        }

        // 3. pre_scale_rational: cover fractional residuals and nonzero err2_x.
        let sr_cases: &[(i64, [i64; 2], i64, i64, i64)] = &[
            (1, [1, 0], 0, 3, 4),
            (3, [1, -2], 0, -5, 7),
            (0, [0, 0], 4, 3, 5),
            (2, [2, 0], 4, -7, -3),
        ];
        for &(mx, cx, ex, num, den) in sr_cases {
            let pre = pre_scale_rational(mx, &cx, ex, num, den).expect("pre_scale_rational");
            let n_norm = if den < 0 {
                -i128::from(num)
            } else {
                i128::from(num)
            };
            for &e0 in &grid {
                for &e1 in &grid {
                    for &xi_x in &[-2i128, 0, 2] {
                        let x4 = 2 * i128::from(mx)
                            + i128::from(cx[0]) * e0
                            + i128::from(cx[1]) * e1
                            + i128::from(ex) * xi_x;
                        // 2 * exact = (n_norm * x4) / (2 * pre.den)
                        // linear = (q0 * e0 + q1 * e1) / 2
                        // (2 * exact - linear) * pre.den * 2 = n_norm * x4 - pre.den * lin2
                        let lin2 = pre.q[0] * e0 + pre.q[1] * e1;
                        let val2 = n_norm * x4 - pre.den * lin2;
                        assert!(
                            pre.lo_num * 2 <= val2 && val2 <= pre.hi_num * 2,
                            "pre_scale_rational residual bound violated"
                        );
                    }
                }
            }
        }

        struct DivCase {
            mx: i64,
            cx: [i64; 2],
            ex: i64,
            my: i64,
            cy: [i64; 2],
            ey: i64,
            y_lo: i64,
            y_hi: i64,
            scale: i64,
        }
        // 4. pre_scaled_affine_div: cover nonzero rho_sum, delta_p, and err2_x > 0 (including mx=0, rx=0).
        let div_cases = [
            DivCase {
                mx: 204,
                cx: [4, 0],
                ex: 0,
                my: 204,
                cy: [4, 0],
                ey: 0,
                y_lo: 100,
                y_hi: 104,
                scale: 1000,
            },
            DivCase {
                mx: 11,
                cx: [3, -2],
                ex: 0,
                my: 15,
                cy: [1, 2],
                ey: 0,
                y_lo: 6,
                y_hi: 9,
                scale: 17,
            },
            DivCase {
                mx: 11,
                cx: [3, -2],
                ex: 0,
                my: -15,
                cy: [-1, -2],
                ey: 0,
                y_lo: -9,
                y_hi: -6,
                scale: 17,
            },
            DivCase {
                mx: 0,
                cx: [0, 0],
                ex: 2,
                my: 6,
                cy: [2, 0],
                ey: 0,
                y_lo: 2,
                y_hi: 4,
                scale: 10,
            },
            DivCase {
                mx: 4,
                cx: [2, 0],
                ex: 2,
                my: 10,
                cy: [2, 0],
                ey: 2,
                y_lo: 3,
                y_hi: 7,
                scale: -13,
            },
        ];
        for case in &div_cases {
            let (mx, cx, ex, my, cy, ey, y_lo, y_hi, scale) = (
                case.mx, case.cx, case.ex, case.my, case.cy, case.ey, case.y_lo, case.y_hi,
                case.scale,
            );
            let pre = pre_scaled_affine_div(mx, &cx, ex, my, &cy, ey, y_lo, y_hi, scale)
                .expect("pre_scaled_affine_div");
            for &e0 in &grid {
                for &e1 in &grid {
                    for &xi_x in &[-2i128, 0, 2] {
                        for &xi_y in &[-2i128, 0, 2] {
                            let x4 = 2 * i128::from(mx)
                                + i128::from(cx[0]) * e0
                                + i128::from(cx[1]) * e1
                                + i128::from(ex) * xi_x;
                            let y4 = 2 * i128::from(my)
                                + i128::from(cy[0]) * e0
                                + i128::from(cy[1]) * e1
                                + i128::from(ey) * xi_y;
                            // 2 * scale * (x4 / y4) - lin2 / 2 lies in [lo_num / den, hi_num / den]
                            // Multiply through by 2 * |y4| * den (> 0):
                            let lin2 = pre.q[0] * e0 + pre.q[1] * e1;
                            let diff_num = 4 * i128::from(scale) * x4 - lin2 * y4;
                            let (scaled_val, denom_pos) = if y4 > 0 {
                                (diff_num * pre.den, 2 * y4)
                            } else {
                                (-diff_num * pre.den, -2 * y4)
                            };
                            assert!(
                                pre.lo_num * denom_pos <= scaled_val
                                    && scaled_val <= pre.hi_num * denom_pos,
                                "pre_scaled_affine_div residual bound violated"
                            );
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn enclose_rational_doubled_minimal_outward_parity() {
        for den in 1i128..=7 {
            for lo_num in -15i128..=15 {
                for hi_num in lo_num..=15 {
                    for lin_parity in [0i128, 1] {
                        let (mid2, err2) =
                            enclose_rational_doubled(lo_num, hi_num, den, lin_parity)
                                .expect("enclose_rational_doubled");
                        assert!(err2 >= 0);
                        let l = mid2 - err2;
                        let u = mid2 + err2;
                        // Parity alignment.
                        assert_eq!(l & 1, lin_parity);
                        assert_eq!(u & 1, lin_parity);
                        // Sound containment: l * den <= lo_num and hi_num <= u * den.
                        assert!(l * den <= lo_num);
                        assert!(hi_num <= u * den);
                        // Minimality: tightening by 2 (next matching parity) must violate containment.
                        assert!((l + 2) * den > lo_num);
                        assert!((u - 2) * den < hi_num);
                    }
                }
            }
        }
    }
}
