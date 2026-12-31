#!/usr/bin/env bash
set -euo pipefail

if [ "${STRICT_TREE:-0}" = "1" ]; then
  export INTERVAL_AFFINE_STRICT_TREE=1
fi

REPO_ROOT="$(CDPATH='' cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
CDPATH='' cd -- "$REPO_ROOT"

bash -n scripts/verify.sh </dev/null
bash -n scripts/security.sh </dev/null

python3 -I -B -O - <<'PY'
import os, pathlib, re, sys, tempfile, tomllib

if sys.flags.optimize < 1:
    raise SystemExit("expected python3 -O optimization mode active")

root = pathlib.Path(".")

# 1. Cargo.lock: version 4, single local package, zero external crates.
lock_raw = (root / "Cargo.lock").read_bytes()
lock_data = tomllib.loads(lock_raw.decode("ascii"))
if lock_data.get("version") != 4:
    raise SystemExit(f"Cargo.lock version must be 4, got {lock_data.get('version')!r}")
pkgs = [(p.get("name"), p.get("version")) for p in lock_data.get("package", [])]
if len(pkgs) != 1 or pkgs[0][0] != "interval_affine_rs":
    raise SystemExit(f"Cargo.lock must contain only interval_affine_rs, got {pkgs!r}")

# 2. Cargo.toml: publish = false, MIT, zero dependencies/patch/replace/target deps.
manifest = tomllib.loads((root / "Cargo.toml").read_text(encoding="ascii"))
pkg = manifest.get("package", {})
if pkg.get("publish") is not False:
    raise SystemExit("Cargo.toml must keep publish = false")
if pkg.get("license") != "MIT":
    raise SystemExit(f"Cargo.toml must declare license = MIT, got {pkg.get('license')!r}")
for section in ("dependencies", "dev-dependencies", "build-dependencies", "patch", "replace"):
    if manifest.get(section):
        raise SystemExit(f"Cargo.toml must not declare [{section}]")
for cfg_name, cfg_tbl in manifest.get("target", {}).items():
    if isinstance(cfg_tbl, dict):
        for dep_sec in ("dependencies", "dev-dependencies", "build-dependencies"):
            if cfg_tbl.get(dep_sec):
                raise SystemExit(f"Cargo.toml must not declare [target.{cfg_name}.{dep_sec}]")

# 3. src/lib.rs must declare #![forbid(unsafe_code)] and #![no_std]; no unsafe or extern crate std/alloc in src/.
lib_text = (root / "src" / "lib.rs").read_text(encoding="ascii")
if "#![forbid(unsafe_code)]" not in lib_text or "#![no_std]" not in lib_text:
    raise SystemExit("src/lib.rs must declare #![forbid(unsafe_code)] and #![no_std]")

unsafe_kw = re.compile(r"\bunsafe\b")
extern_std_alloc = re.compile(r"\bextern\s+crate\s+(?:std|alloc)\b")
for src_file in sorted((root / "src").rglob("*.rs")):
    text = src_file.read_text(encoding="ascii")
    for lineno, line in enumerate(text.splitlines(), 1):
        stripped = line.replace("#![forbid(unsafe_code)]", "")
        if unsafe_kw.search(stripped):
            raise SystemExit(f"forbidden unsafe token at {src_file}:{lineno}")
        if extern_std_alloc.search(line):
            raise SystemExit(f"forbidden extern crate std/alloc at {src_file}:{lineno}")

# 4. .github must not exist.
if (root / ".github").exists():
    raise SystemExit(".github directory must not exist")

# 5. Split-literal secret signatures (constructed dynamically so this script never self-matches).
SECRET_SIGNATURES = [
    ("openssh_key", "BEGIN " + "OPENSSH PRIVATE KEY"),
    ("rsa_key", "BEGIN " + "RSA PRIVATE KEY"),
    ("generic_key", "BEGIN " + "PRIVATE KEY"),
    ("gh_classic", "ghp" + "_"),
    ("gh_pat", "github_pat" + "_"),
    ("aws_key", "AK" + "IA"),
]


def scan_text_for_secrets(label: str, text: str) -> list[tuple[str, int, str]]:
    found = []
    for lineno, line in enumerate(text.splitlines(), 1):
        for sig_name, sig_literal in SECRET_SIGNATURES:
            if sig_literal in line:
                found.append((label, lineno, sig_name))
    return found


# 6. Embedded self-test of the secret scanner using a temporary file.
with tempfile.TemporaryDirectory(prefix="sec-selftest-") as tmp_dir:
    probe_path = pathlib.Path(tmp_dir) / "probe.txt"
    synthetic_token = ("ghp" + "_") + "0123456789abcdefghijklmnopqrstuvwxyz"
    probe_path.write_text(f"synthetic={synthetic_token}\n", encoding="ascii")
    probe_hits = scan_text_for_secrets("probe.txt", probe_path.read_text(encoding="ascii"))
    if not probe_hits:
        raise SystemExit("secret scanner self-test failed to detect planted signature")

# 7. Walk public workspace roots for ASCII/LF/BOM/NUL/trailing-LF and secret hygiene.
public_files: list[pathlib.Path] = []
for rel in ("Cargo.toml", "Cargo.lock", "LICENSE", "README.md"):
    p = root / rel
    if not p.is_file():
        raise SystemExit(f"required root file missing: {rel}")
    public_files.append(p)

for dir_name in ("src", "tests", "benches", "scripts"):
    d = root / dir_name
    if d.is_dir():
        for p in sorted(d.rglob("*")):
            if any(part in (".git", "target") for part in p.parts):
                continue
            if p.is_file():
                public_files.append(p)

docs_dir = root / "docs"
svg_files: list[pathlib.Path] = []
if docs_dir.is_dir():
    for p in sorted(docs_dir.iterdir()):
        if p.is_file() and p.suffix == ".svg":
            public_files.append(p)
            svg_files.append(p)

secret_hits = []
for p in public_files:
    rel = p.as_posix()
    raw = p.read_bytes()
    if raw.startswith(b"\xef\xbb\xbf"):
        raise SystemExit(f"{rel} must not start with a UTF-8 BOM")
    if b"\x00" in raw:
        raise SystemExit(f"{rel} must not contain NUL bytes")
    if b"\r" in raw:
        raise SystemExit(f"{rel} must use LF line endings only")
    if not raw.isascii():
        raise SystemExit(f"{rel} must contain ASCII bytes only")
    if not raw.endswith(b"\n"):
        raise SystemExit(f"{rel} must end with a trailing newline")
    text = raw.decode("ascii")
    secret_hits.extend(scan_text_for_secrets(rel, text))

if secret_hits:
    raise SystemExit(f"secret signature(s) found: {secret_hits}")

# 8. Validate docs/*.svg files are static, self-contained, and free of scripts or external links.
svg_event_attr = re.compile(r"\bon[a-z]+\s*=", re.IGNORECASE)
svg_ext_ref = re.compile(r"(?:href|src)\s*=\s*[\"']\s*(?:https?:|//|data:)", re.IGNORECASE)
for svg_path in svg_files:
    text = svg_path.read_text(encoding="ascii")
    lower = text.lower()
    if "<svg" not in lower or "</svg>" not in lower:
        raise SystemExit(f"{svg_path} missing <svg>...</svg> envelope")
    for forbidden in ("<script", "javascript:", "@import"):
        if forbidden in lower:
            raise SystemExit(f"{svg_path} contains forbidden token {forbidden!r}")
    if svg_event_attr.search(text):
        raise SystemExit(f"{svg_path} contains inline event handler attribute")
    if svg_ext_ref.search(text):
        raise SystemExit(f"{svg_path} contains external href/src reference")
    cleaned = text.replace('xmlns="http://www.w3.org/2000/svg"', "")
    if "http://" in cleaned.lower() or "https://" in cleaned.lower():
        raise SystemExit(f"{svg_path} contains unexpected URL outside SVG xmlns")

# 9. Optional strict top-level tree allowlist.
if os.environ.get("INTERVAL_AFFINE_STRICT_TREE"):
    allowed = {
        "Cargo.toml",
        "Cargo.lock",
        "LICENSE",
        "README.md",
        "src",
        "tests",
        "benches",
        "docs",
        "scripts",
    }
    unexpected = []
    for entry in sorted(root.iterdir()):
        if entry.name in (".git", "target"):
            continue
        if entry.name not in allowed:
            unexpected.append(entry.name)
    if unexpected:
        raise SystemExit(f"unexpected top-level entries under INTERVAL_AFFINE_STRICT_TREE: {unexpected}")

print(f"SECURITY_OK: scanned {len(public_files)} public files and {len(svg_files)} SVG plates")
PY
