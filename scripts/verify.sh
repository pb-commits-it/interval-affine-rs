#!/usr/bin/env bash
set -euo pipefail

export RUSTUP_AUTO_INSTALL=0
export CARGO_NET_OFFLINE=true

if [ "${STRICT_TREE:-0}" = "1" ]; then
  export INTERVAL_AFFINE_STRICT_TREE=1
fi

REPO_ROOT="$(CDPATH='' cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
CDPATH='' cd -- "$REPO_ROOT"

# 1. Verify Cargo.lock is lockfile v4 with strictly one local package and zero external crates.
python3 -I -B -O - <<'PY'
import pathlib, sys, tomllib

if sys.flags.optimize < 1:
    raise SystemExit("expected python3 -O optimization mode active")

lock_data = tomllib.loads(pathlib.Path("Cargo.lock").read_text(encoding="ascii"))
if lock_data.get("version") != 4:
    raise SystemExit(f"Cargo.lock version must be 4, got {lock_data.get('version')!r}")
pkgs = [(p.get("name"), p.get("version")) for p in lock_data.get("package", [])]
if len(pkgs) != 1 or pkgs[0][0] != "interval_affine_rs":
    raise SystemExit(f"Cargo.lock must contain only interval_affine_rs, got {pkgs!r}")
PY

# 2. Primary toolchain verification (offline, locked).
cargo fmt --check </dev/null
cargo test --offline --locked </dev/null
cargo test --offline --locked --release </dev/null
cargo clippy --offline --locked --all-targets -- -D warnings </dev/null
RUSTDOCFLAGS="-D warnings" cargo doc --offline --locked --no-deps </dev/null
cargo bench --offline --locked --bench throughput -- --quick </dev/null

# 3. Non-installing offline detection of MSRV 1.89.0 and no_std targets via rustup.
HAS_RUSTUP=0
if command -v rustup >/dev/null 2>&1; then
  HAS_RUSTUP=1
fi

if [ "$HAS_RUSTUP" -eq 0 ]; then
  if [ "${REQUIRE_MSRV:-0}" = "1" ] || [ "${REQUIRE_NO_STD_TARGETS:-0}" = "1" ]; then
    echo "FAIL: rustup is required when REQUIRE_MSRV=1 or REQUIRE_NO_STD_TARGETS=1" >&2
    exit 1
  fi
  echo "VERIFY_OK: primary toolchain verified (rustup not present; MSRV/no_std targets skipped)"
  exit 0
fi

TOOLCHAINS="$(rustup toolchain list)"
STABLE_TARGETS=""
HAS_MSRV=0
HAS_STABLE=0
HAS_NO_STD_TARGETS=0

DETECT_RESULT="$(
  TOOLCHAINS="$TOOLCHAINS" python3 -I -B -O - <<'PY'
import os

tcs = [line.split()[0] for line in os.environ["TOOLCHAINS"].splitlines() if line.strip()]
has_msrv = 1 if any(tc == "1.89.0" or tc.startswith("1.89.0-") for tc in tcs) else 0
has_stable = 1 if any(tc == "stable" or tc.startswith("stable-") for tc in tcs) else 0
print(f"{has_msrv} {has_stable}")
PY
)"
read -r HAS_MSRV HAS_STABLE <<< "$DETECT_RESULT"

if [ "$HAS_STABLE" -eq 1 ]; then
  STABLE_TARGETS="$(rustup +stable target list --installed)"
  HAS_NO_STD_TARGETS="$(
    STABLE_TARGETS="$STABLE_TARGETS" python3 -I -B -O - <<'PY'
import os

targets = {line.strip() for line in os.environ["STABLE_TARGETS"].splitlines() if line.strip()}
ok = "thumbv7em-none-eabihf" in targets and "wasm32-unknown-unknown" in targets
print("1" if ok else "0")
PY
  )"
fi

if [ "${REQUIRE_MSRV:-0}" = "1" ] && [ "$HAS_MSRV" -ne 1 ]; then
  echo "FAIL: offline MSRV toolchain 1.89.0 not installed (REQUIRE_MSRV=1)" >&2
  exit 1
fi

if [ "${REQUIRE_NO_STD_TARGETS:-0}" = "1" ] && [ "$HAS_NO_STD_TARGETS" -ne 1 ]; then
  echo "FAIL: required no_std targets thumbv7em-none-eabihf and wasm32-unknown-unknown not installed (REQUIRE_NO_STD_TARGETS=1)" >&2
  exit 1
fi

if [ "$HAS_MSRV" -eq 1 ]; then
  cargo +1.89.0 test --offline --locked </dev/null
  cargo +1.89.0 clippy --offline --locked --all-targets -- -D warnings </dev/null
  RUSTDOCFLAGS="-D warnings" cargo +1.89.0 doc --offline --locked --no-deps </dev/null
fi

if [ "$HAS_NO_STD_TARGETS" -eq 1 ]; then
  cargo +stable check --offline --locked --lib --target thumbv7em-none-eabihf </dev/null
  cargo +stable check --offline --locked --lib --target wasm32-unknown-unknown </dev/null
fi

echo "VERIFY_OK"
