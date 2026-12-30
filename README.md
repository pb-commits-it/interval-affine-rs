# interval_affine_rs

Bounded exact integer-tick linear calibration with eight source slots.

## Overview

`interval_affine_rs` is a `#![no_std]` and `#![forbid(unsafe_code)]` Rust library
with zero external dependencies. It performs no heap allocation, recursion, or
I/O.

Each `Context` owns a namespace of up to eight independent nonpoint
observations. Each nonpoint observation (`lo < hi`) reserves the next slot `j`
in `0..8` and introduces one fixed unknown noise coordinate `e_j` in `[-1, 1]`
for the lifetime of that context. Point observations (`lo == hi`) produce exact
constant forms without consuming a slot, even after all eight slots are used.

Copies of a `Form` and all linear descendants (`add`, `sub`, `scale`) share the
same noise coordinates, allowing shared calibration offsets to cancel cleanly.
Re-observing equal bounds allocates a distinct slot and remains independent.

Internally, a `Form` stores doubled integer coordinates `(mid2, coeff2)`
representing `(mid2 + sum_j coeff2[j] * e_j) / 2` ticks, maintaining:

- `|mid2| + sum_j |coeff2[j]| <= 2_000_000_000`
- matching parity between `mid2` and `sum_j coeff2[j]`
- observation endpoints and integer scale gains in `[-1_000_000_000, 1_000_000_000]`

## Core API

- `Context`: owns one eight-slot namespace (`Context::new`, `Default`,
  `Context::observe`). Intentionally non-`Clone`, `!Sync`, and without
  `PartialEq`, `Eq`, or `Hash`; binary operations compare live owners strictly
  by pointer identity (`core::ptr::eq`).
- `Form<'ctx>`: opaque, immutable, `Copy` affine form borrowing `&'ctx Context`
  (`!Send`, `!Sync`, no `PartialEq`/`Eq`). Supports `add`, `sub`, `scale`, and
  infallible `report`.
- `Report`: detached snapshot (`Debug`, `Clone`, `Copy`, `PartialEq`, `Eq`)
  exposing exact tight integer endpoints `lo: i64` and `hi: i64`, doubled center
  `mid2: i64`, and signed doubled slot weights `coeff2: [i64; 8]`. Cannot be
  converted back into a `Form`.
- `Error`: fieldless error enum implementing `Display` and `core::error::Error`
  with variants `InputRange`, `Reversed`, `Exhausted`, `ContextMismatch`,
  `ScaleRange`, and `Overflow`.
  - `Context::observe` error precedence: `InputRange`, then `Reversed`, then
    `Exhausted` (no slot is consumed on error).
  - `Form::add` and `Form::sub` error precedence: `ContextMismatch` before any
    arithmetic or shortcut, then `Overflow`.
  - `Form::scale` error precedence: `ScaleRange` (even on a zero form), then
    `Overflow`.

## Provenance and limits

Reusing a calibration form asserts that both readings share the exact same
physical offset. Reusing a form after the underlying sensor has drifted can make
bounds unsound; keep provenance outside this library and model drift as a fresh
observation. The library imposes no global cap on contexts, forms, or calls.

## Example

```rust
use interval_affine_rs::Context;

// One reused offset cancels in the gap between two corrected readings:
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

// Two separately observed offsets with identical bounds stay independent:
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

## Toolchain and offline verification

- Edition: `2021`
- Minimum supported Rust version (`rust-version`): `1.100.1`
- Crate publication: `publish = false` in `Cargo.toml` (not published to crates.io)

Run the offline verification suite with:

```sh
cargo test --offline --locked
cargo test --offline --locked --release
cargo clippy --offline --locked --all-targets -- -D warnings
cargo fmt --check
RUSTDOCFLAGS="-D warnings" cargo doc --offline --locked --no-deps
```

## License

Licensed under the MIT License; see `LICENSE` for details.
