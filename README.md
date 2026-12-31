# interval_affine_rs

Zero-dependency `#![no_std]` exact integer-tick affine, nonlinear, hybrid, and
sensor-calibration arithmetic in Rust.

## Overview

`interval_affine_rs` is a `#![no_std]` and `#![forbid(unsafe_code)]` Rust library
with zero external dependencies. It performs no heap allocation, no recursion,
no floating-point arithmetic, and no I/O. Arithmetic operations construct
fixed-size `[i128; N]` value temporaries on the stack (`16 * N` bytes each, or
`4 KiB` per temporary at `N = 256`), so small embedded stacks should choose `N`
accordingly.

Each `ContextN<const N>` (aliased as `Context = ContextN<8>`) owns a namespace
of up to `N` independent nonpoint observations. Each nonpoint observation
(`lo < hi`) reserves the next slot `j` in `0..N` and introduces one fixed
unknown noise coordinate `e_j` in `[-1, 1]` for the lifetime of that context.
Point observations (`lo == hi` or `ContextN::constant`) produce exact constant
forms without consuming a slot, even when all `N` slots are full (including
`N == 0`).

Copies of a `FormN<'ctx, N>` (aliased as `Form<'ctx> = FormN<'ctx, 8>`) and all
linear descendants (`add`, `sub`, `scale`, `neg`, `shift`, `linear_comb`) share
the same noise coordinates, allowing shared calibration offsets to cancel
cleanly. Re-observing equal bounds allocates a distinct slot and stays
independent.

Internally, every `FormN<'ctx, N>` stores doubled integer coordinates
`(mid2, coeff2)` representing `(mid2 + sum_j coeff2[j] * e_j) / 2` ticks,
upholding:

- `|mid2| + sum_j |coeff2[j]| <= 2_000_000_000`
- matching parity between `mid2` and `sum_j coeff2[j]`
- endpoints, integer gains, and offsets bounded in `[-1_000_000_000, 1_000_000_000]`

## Core API (`v0.2.0`)

### Const-generic linear core (`src/lib.rs`)

- `MAX_TICK = 1_000_000_000`, `DEFAULT_SLOTS = 8`.
- `ContextN<const N>` (`Context = ContextN<8>`): non-`Clone`, `!Sync`,
  non-zero-sized (`size_of::<usize>()` even for `N == 0`), pointer-identity
  ownership (`core::ptr::eq`). Supports `new`, `Default`, `capacity`,
  `used_slots`, `remaining_slots`, `observe`, `observe_interval`, `constant`,
  and exact `i128` `linear_comb` (intermediate sums beyond `MAX_TICK` cancel
  before the final tick-cap check).
- `FormN<'ctx, const N>` (`Form<'ctx> = FormN<'ctx, 8>`): opaque, immutable,
  `Copy` affine form (`!Send`, `!Sync`, no `PartialEq`/`Eq`). Supports `add`,
  `sub`, `scale`, `neg`, `shift`, and infallible `report`.
- `ReportN<const N>` (`Report = ReportN<8>`): detached snapshot exposing `lo`,
  `hi`, `mid2`, `coeff2`, `radius2`, `width`, `active_slot_count`,
  `dominant_slot`, and iterative zero-allocation `sensitivity_breakdown`
  returning `([SensitivityEntry; N], usize)`.
- `Error`: `#[non_exhaustive]` fieldless error enum implementing `Display` and
  `core::error::Error` with variants `InputRange`, `Reversed`, `Exhausted`,
  `ContextMismatch`, `ScaleRange`, `Overflow`, and `DivisionByZero`.

### Sound nonlinear and rational affine arithmetic (`src/nonlinear.rs`)

- `FormN::mul`, `square`, `scale_rational`, `affine_div`, and
  `scaled_affine_div`: exact `i128` Chebyshev linearization with truncation
  toward zero on slot-weight splits and minimal parity-aligned outward
  doubled-tick rounding, absorbing residuals into at most one fresh noise slot
  (zero slots when the result is exact).
- `CondensedForm<'ctx, const N>` and `CondensedReport<const N>`: affine forms
  with a dedicated unshared anonymous error budget (`err2 >= 0`). Nonlinear and
  rational chains run without consuming context slots; `CondensedForm::sub`
  always adds `self.err2 + other.err2` to preserve soundness. Promote back to
  `FormN` with `try_into_form`.

### Hybrid tightening, interval arithmetic, and margin solver (`src/hybrid.rs`)

- `Interval`: bounded exact integer-tick interval with `new`, `point`, `width`,
  `contains`, `contains_interval`, `intersect`, `hull`, `add`, `sub`, `scale`,
  `mul`, `square`, and outward-rounded `scale_rational`, `scaled_div`, and
  `div` (mathematical floor on the lower bound and mathematical ceiling on the
  upper bound, including for negative quotients).
- `TightenedBounds` (via `FormN::tighten_with` and
  `CondensedForm::tighten_with`): intersects an affine enclosure with an
  independently sound reference enclosure, reporting `is_consistent`,
  `width_saved_vs_reference`, `width_saved_vs_affine`, and
  `tightening_ratio_ppm`.
- `SlotRestriction` (via `FormN::slot_domain_restriction`): exact reduced
  rational domain contraction on single-slot affine forms (`None` for
  multi-slot or constant forms so multi-slot correlations are never forged).
- `MarginReport<N>`, `CondensedMarginReport`, `Feasibility`,
  `JointFeasibility`, `check_upper_bound`, `check_lower_bound`, `check_within`,
  `check_difference_within`, and `check_joint_bounds`: zero-allocation margin
  certification and pairwise correlated infeasibility proving.

### Sensor-calibration pipelines (`src/calibration.rs`)

- `CalibrationStage` (`OffsetTicks`, `IntegerGain`, `GainRational`,
  `AffineTransfer`) and `CalibrationChain<const K>`: fixed-capacity validated
  calibration pipelines with canonical active-slice equality, `compose_exact`
  algebraic folding (`Ok(Some(_))`, `Ok(None)` for non-integer offsets, or
  `Err(Overflow)`), `apply_form`, single-rounding `apply_fused`, slot-free
  `apply_condensed`, `apply_interval`, and `audit_with_spec` returning
  `PipelineReport<N>`.
- `DifferentialReading` (`compute`, `compute_with_chain`) and `RatioReading`
  (`compute`): correlated multi-channel helpers that cancel shared offsets and
  carry `comparison: Option<TightenedBounds>` (`None` when naive interval
  evaluation overflows or straddles zero even though the correlated affine
  result succeeds).

## Soundness preconditions and provenance limits

1. **Physical provenance**: reusing a calibration form asserts that both
   readings share the exact same physical offset. Reusing a form after the
   sensor has drifted can make bounds unsound; keep provenance outside this
   library and model drift as a fresh observation.
2. **`tighten_with` reference precondition**: `reference` passed to
   `tighten_with` MUST be an independently sound, outward-rounded enclosure of
   the exact same physical quantity (for example, an `Interval` evaluation of
   the same expression). Never pass a specification target window to
   `tighten_with`; use `check_within` or `check_joint_bounds` for specification
   checks. When `TightenedBounds::is_consistent()` returns `false`, it signals
   a violated soundness precondition (an unsound `reference` or drifted sensor
   offset), never "specification infeasible".
3. **Synthetic nonlinear and rounding slots**: `MarginReport::worst_case_corner`
   is an exact vertex of the **affine enclosure** in `{-1, 0, +1}^N`, and
   `dominant_slot` / `sensitivity_breakdown` / `audit_with_spec` attribute
   radius across all active slots. Those vertices and weights correspond to
   physically realizable source inputs only when every nonzero slot came from a
   source observation (not from a synthetic nonlinear or rounding residual
   slot).

## Compatibility and `0.2.0` breaking surface

The frozen `v0.1.0` contract test harness and all `v0.1.0` `compile_fail`
doctests remain source-compatible without modification (`Context`, `Form`, and
`Report` remain 8-slot aliases). Upgrading from `0.1.0` to `0.2.0` includes
four intentional breaking changes:

1. `Error` is now `#[non_exhaustive]` and adds `Error::DivisionByZero`,
   requiring a wildcard arm in downstream `match` expressions.
2. `Report` is now a type alias for `ReportN<8>`, so `Debug` output renders
   `ReportN { ... }` rather than `Report { ... }`.
3. `Error::Exhausted` `Display` text changed to `"fixed slot or stage capacity
   is exhausted"` to cover both const-generic contexts and fixed-capacity
   calibration chains.
4. `size_of::<Context>()` increased from `1` byte (`Cell<u8>`) to
   `size_of::<usize>()` (`8` bytes on 64-bit targets, `Cell<usize>`) to support
   const-generic slot counts `N`.

## Visual summary plates

- [Correlation Tightening Plate](docs/correlation-tightening.svg)
- [Nonlinear Hybrid Tightening and Margin Certification Plate](docs/nonlinear-hybrid-tightening.svg)

## Examples

### Shared vs. fresh calibration offset

```rust
use interval_affine_rs::Context;

let shared_ctx = Context::new();
let offset = shared_ctx.observe(1, 4).unwrap();
let reused_offset = offset;
let raw_left = shared_ctx.observe(105, 105).unwrap();
let raw_right = shared_ctx.observe(101, 101).unwrap();
let cal_left = raw_left.sub(&offset).unwrap();
let cal_right = raw_right.sub(&reused_offset).unwrap();
let shared_gap = cal_left.sub(&cal_right).unwrap().report();
assert_eq!((shared_gap.lo, shared_gap.hi), (4, 4));
assert_eq!(shared_gap.coeff2, [0; 8]);

let fresh_ctx = Context::new();
let offset_left = fresh_ctx.observe(1, 4).unwrap();
let offset_right = fresh_ctx.observe(1, 4).unwrap();
let raw_left = fresh_ctx.observe(105, 105).unwrap();
let raw_right = fresh_ctx.observe(101, 101).unwrap();
let cal_left = raw_left.sub(&offset_left).unwrap();
let cal_right = raw_right.sub(&offset_right).unwrap();
let fresh_gap = cal_left.sub(&cal_right).unwrap().report();
assert_eq!((fresh_gap.lo, fresh_gap.hi), (1, 7));
assert_eq!(fresh_gap.coeff2, [-3, 3, 0, 0, 0, 0, 0, 0]);
```

### Hybrid tightening, fused calibration, and ratiometric drift cancellation

```rust
use interval_affine_rs::{
    CalibrationChain, CalibrationStage, ContextN, Feasibility, Interval, RatioReading,
};

// 1. Hybrid intersection of affine square with independently sound Interval::square:
let ctx = ContextN::<8>::new();
let x = ctx.observe(1, 4).unwrap();
let affine_sq = x.square().unwrap();
let sound_ref = Interval::new(1, 4).unwrap().square().unwrap();
let tightened = affine_sq.tighten_with(sound_ref);
assert!(tightened.is_consistent());
assert_eq!(tightened.tightened, Some(Interval::new(1, 16).unwrap()));

// 2. Single-rounding fused calibration pipeline + specification audit:
let chain = CalibrationChain::<4>::try_from_slice(&[
    CalibrationStage::GainRational { num: -35, den: 1000 },
    CalibrationStage::GainRational { num: 4, den: 1000 },
    CalibrationStage::AffineTransfer {
        gain_num: 10,
        gain_den: 5,
        offset_ticks: -12,
    },
])
.unwrap();
let raw = ctx.observe(417, 2475).unwrap();
let audit = chain
    .audit_with_spec(raw, Interval::new(-15, -10).unwrap())
    .unwrap();
assert_eq!((audit.report.lo, audit.report.hi), (-13, -12));
assert_eq!(audit.margin.feasibility, Feasibility::DefinitelySatisfied);

// 3. Large shared drift where naive interval division fails but correlated RatioReading succeeds:
let rctx = ContextN::<8>::new();
let drift = rctx.observe(-50, 50).unwrap();
let ref_raw = rctx.observe(10, 12).unwrap().add(&drift).unwrap();
let sig_raw = rctx.observe(5, 6).unwrap().add(&drift).unwrap();
let reading = RatioReading::compute(&sig_raw, &ref_raw, &drift, 1000).unwrap();
assert_eq!((reading.ratio.report().lo, reading.ratio.report().hi), (404, 600));
assert_eq!(reading.comparison, None);
```

## Toolchain and offline verification

- Edition: `2021`
- Minimum supported Rust version (`rust-version`): `1.89.0`
- Crate publication: `publish = false` in `Cargo.toml` (not published to crates.io)

Run the offline verification and security hygiene scripts:

```sh
./scripts/verify.sh
./scripts/security.sh
```

To fail closed unless offline MSRV `1.89.0`, `thumbv7em-none-eabihf`,
`wasm32-unknown-unknown`, and the strict top-level tree allowlist are all
verified:

```sh
REQUIRE_MSRV=1 REQUIRE_NO_STD_TARGETS=1 INTERVAL_AFFINE_STRICT_TREE=1 ./scripts/verify.sh
INTERVAL_AFFINE_STRICT_TREE=1 ./scripts/security.sh
```

Run the zero-dependency throughput microbenchmark:

```sh
cargo bench --offline --locked --bench throughput -- --quick
```

## License

Licensed under the MIT License; see `LICENSE` for details.
