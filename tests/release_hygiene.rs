#![forbid(unsafe_code)]

use std::fs;
use std::path::{Path, PathBuf};

const EXPECTED_FIXTURES_BYTES: usize = 5_525;
const EXPECTED_MSRV: &str = "1.89.0";
const EXPECTED_SVG_PLATES: &[&str] = &[
    "docs/correlation-tightening.svg",
    "docs/nonlinear-hybrid-tightening.svg",
];

const REQUIRED_ROOT_FILES: &[&str] = &["Cargo.toml", "Cargo.lock", "LICENSE", "README.md"];
const PUBLIC_ROOT_DIRS: &[&str] = &["src", "tests", "benches", "scripts"];
const STRICT_TOP_LEVEL_ALLOWLIST: &[&str] = &[
    "Cargo.toml",
    "Cargo.lock",
    "LICENSE",
    "README.md",
    "src",
    "tests",
    "benches",
    "docs",
    "scripts",
];

fn manifest_dir() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
}

fn read_ascii_lf_text(path: &Path, label: &str) -> String {
    let raw = fs::read(path).unwrap_or_else(|err| panic!("failed to read {label}: {err}"));
    assert!(
        !raw.starts_with(b"\xEF\xBB\xBF"),
        "{label} must not start with a UTF-8 BOM"
    );
    assert!(!raw.contains(&0), "{label} must not contain NUL bytes");
    assert!(
        !raw.contains(&b'\r'),
        "{label} must use LF line endings only"
    );
    assert!(raw.is_ascii(), "{label} must contain ASCII bytes only");
    assert!(
        raw.ends_with(b"\n"),
        "{label} must end with a trailing newline"
    );
    String::from_utf8(raw).unwrap_or_else(|err| panic!("{label} must be valid UTF-8: {err}"))
}

fn parse_manifest_rust_version(manifest: &str) -> Option<String> {
    for line in manifest.lines() {
        let trimmed = line.trim();
        if let Some(rest) = trimmed.strip_prefix("rust-version") {
            let rest = rest.trim_start();
            if let Some(rest) = rest.strip_prefix('=') {
                let value = rest.trim();
                if let Some(inner) = value.strip_prefix('"').and_then(|s| s.strip_suffix('"')) {
                    return Some(inner.to_string());
                }
            }
        }
    }
    None
}

fn collect_files_recursive(dir: &Path, root: &Path, out: &mut Vec<PathBuf>) {
    let mut entries: Vec<PathBuf> = fs::read_dir(dir)
        .unwrap_or_else(|err| panic!("failed to list {}: {err}", dir.display()))
        .map(|entry| entry.expect("read_dir entry").path())
        .collect();
    entries.sort();

    for path in entries {
        let Some(name) = path.file_name().and_then(|n| n.to_str()) else {
            continue;
        };
        if name == ".git" || name == "target" {
            continue;
        }
        if path.is_dir() {
            collect_files_recursive(&path, root, out);
        } else if path.is_file() {
            let rel = path
                .strip_prefix(root)
                .expect("path must be inside workspace root")
                .to_path_buf();
            out.push(rel);
        }
    }
}

fn collect_public_text_files(root: &Path) -> Vec<PathBuf> {
    let mut files = Vec::new();
    for &rel in REQUIRED_ROOT_FILES {
        files.push(PathBuf::from(rel));
    }
    for &dir_name in PUBLIC_ROOT_DIRS {
        let dir = root.join(dir_name);
        if dir.is_dir() {
            collect_files_recursive(&dir, root, &mut files);
        }
    }
    let docs_dir = root.join("docs");
    if docs_dir.is_dir() {
        let mut docs_entries: Vec<PathBuf> = fs::read_dir(&docs_dir)
            .expect("list docs directory")
            .map(|entry| entry.expect("docs entry").path())
            .collect();
        docs_entries.sort();
        for path in docs_entries {
            if path.is_file() && path.extension().and_then(|e| e.to_str()) == Some("svg") {
                let rel = path
                    .strip_prefix(root)
                    .expect("svg must be inside root")
                    .to_path_buf();
                files.push(rel);
            }
        }
    }
    files
}

fn is_word_byte(byte: u8) -> bool {
    byte.is_ascii_alphanumeric() || byte == b'_'
}

fn find_opaque_review_round_tags(text: &str) -> Vec<(usize, String)> {
    let mut hits = Vec::new();
    for (idx, line) in text.lines().enumerate() {
        let bytes = line.as_bytes();
        let len = bytes.len();
        let mut i = 0;
        while i < len {
            let at_word_start = i == 0 || !is_word_byte(bytes[i - 1]);
            if at_word_start && bytes[i] == b'R' {
                let mut p = i + 1;
                let digits_start = p;
                while p < len && bytes[p].is_ascii_digit() {
                    p += 1;
                }
                if p > digits_start && p < len && matches!(bytes[p], b' ' | b'\t') {
                    while p < len && matches!(bytes[p], b' ' | b'\t') {
                        p += 1;
                    }
                    let upper_start = p;
                    while p < len && bytes[p].is_ascii_uppercase() {
                        p += 1;
                    }
                    if p.saturating_sub(upper_start) >= 2 {
                        let tail_digits_start = p;
                        while p < len && bytes[p].is_ascii_digit() {
                            p += 1;
                        }
                        let at_word_end = p == len || !is_word_byte(bytes[p]);
                        if p > tail_digits_start && at_word_end {
                            hits.push((idx + 1, line[i..p].to_string()));
                            i = p;
                            continue;
                        }
                    }
                }
            }
            i += 1;
        }
    }
    hits
}

fn has_inline_event_handler(text: &str) -> bool {
    let bytes = text.as_bytes();
    let len = bytes.len();
    let mut i = 0;
    while i + 3 < len {
        let at_word_start = i == 0 || !is_word_byte(bytes[i - 1]);
        if at_word_start
            && bytes[i].eq_ignore_ascii_case(&b'o')
            && bytes[i + 1].eq_ignore_ascii_case(&b'n')
            && bytes[i + 2].is_ascii_alphabetic()
        {
            let mut p = i + 3;
            while p < len && bytes[p].is_ascii_alphabetic() {
                p += 1;
            }
            while p < len && matches!(bytes[p], b' ' | b'\t') {
                p += 1;
            }
            if p < len && bytes[p] == b'=' {
                return true;
            }
        }
        i += 1;
    }
    false
}

#[test]
fn license_file_and_manifest_match() {
    let root = manifest_dir();
    let license_path = root.join("LICENSE");
    assert!(license_path.is_file(), "root LICENSE file must exist");
    let license = read_ascii_lf_text(&license_path, "LICENSE");

    assert!(
        license.contains("MIT License"),
        "LICENSE must declare MIT License"
    );
    assert!(
        license.contains("Copyright (c) 2026 pb-commits-it"),
        "LICENSE must carry Copyright (c) 2026 pb-commits-it"
    );
    assert!(
        license.contains("Permission is hereby granted, free of charge"),
        "LICENSE must include the standard MIT permission clause"
    );
    assert!(
        license.contains("THE SOFTWARE IS PROVIDED \"AS IS\""),
        "LICENSE must include the standard MIT warranty disclaimer"
    );
    for placeholder in ["[year]", "[fullname]", "<year>", "<copyright holders>"] {
        assert!(
            !license.contains(placeholder),
            "LICENSE must not contain template placeholder {placeholder}"
        );
    }

    let manifest = read_ascii_lf_text(&root.join("Cargo.toml"), "Cargo.toml");
    assert!(
        manifest
            .lines()
            .any(|line| line.trim() == r#"license = "MIT""#),
        "Cargo.toml must declare license = \"MIT\""
    );
    assert!(
        manifest
            .lines()
            .any(|line| line.trim() == "publish = false"),
        "Cargo.toml must keep publish = false"
    );
    assert_eq!(
        parse_manifest_rust_version(&manifest).as_deref(),
        Some(EXPECTED_MSRV),
        "Cargo.toml rust-version must equal {EXPECTED_MSRV}"
    );
}

#[test]
fn readme_present_and_consistent() {
    let root = manifest_dir();
    let readme_path = root.join("README.md");
    assert!(readme_path.is_file(), "root README.md must exist");
    let readme = read_ascii_lf_text(&readme_path, "README.md");

    for required in [
        "interval_affine_rs",
        "#![no_std]",
        "#![forbid(unsafe_code)]",
        "ContextN",
        "FormN",
        "ReportN",
        "CondensedForm",
        "Interval",
        "TightenedBounds",
        "is_consistent",
        "MarginReport",
        "CalibrationChain",
        "DifferentialReading",
        "RatioReading",
        "Error",
        "DivisionByZero",
        "#[non_exhaustive]",
        "MIT",
        EXPECTED_MSRV,
        "publish = false",
        "docs/correlation-tightening.svg",
        "docs/nonlinear-hybrid-tightening.svg",
        "./scripts/verify.sh",
        "./scripts/security.sh",
    ] {
        assert!(
            readme.contains(required),
            "README.md must document {required}"
        );
    }

    assert!(
        !readme.contains("http://") && !readme.contains("https://"),
        "README.md must not include external URLs or badges"
    );
}

#[test]
fn no_github_workflows_and_license_coexists_with_fixtures() {
    let root = manifest_dir();
    assert!(
        !root.join(".github").exists(),
        ".github directory must not exist"
    );
    assert!(
        root.join("LICENSE").is_file(),
        "LICENSE must coexist with the fixture contract"
    );

    let fixtures_path = root.join("tests").join("data").join("fixtures.json");
    let fixtures_bytes =
        fs::read(&fixtures_path).expect("tests/data/fixtures.json must remain readable");
    assert_eq!(
        fixtures_bytes.len(),
        EXPECTED_FIXTURES_BYTES,
        "tests/data/fixtures.json byte length must remain unchanged"
    );

    let lock = read_ascii_lf_text(&root.join("Cargo.lock"), "Cargo.lock");
    let package_count = lock
        .lines()
        .filter(|line| line.trim() == "[[package]]")
        .count();
    assert_eq!(
        package_count, 1,
        "Cargo.lock must contain only the root crate package"
    );

    if std::env::var_os("INTERVAL_AFFINE_STRICT_TREE").is_some() {
        let mut unexpected = Vec::new();
        for entry in fs::read_dir(&root).expect("list workspace root") {
            let entry = entry.expect("workspace root entry");
            let name = entry.file_name();
            let name_str = name.to_string_lossy();
            if name_str == ".git" || name_str == "target" {
                continue;
            }
            if !STRICT_TOP_LEVEL_ALLOWLIST.contains(&name_str.as_ref()) {
                unexpected.push(name_str.into_owned());
            }
        }
        assert!(
            unexpected.is_empty(),
            "unexpected top-level entries under INTERVAL_AFFINE_STRICT_TREE: {unexpected:?}"
        );
    }
}

#[test]
fn no_opaque_review_round_tags_in_public_files() {
    let root = manifest_dir();
    let files = collect_public_text_files(&root);
    let mut hits = Vec::new();
    let mut missing = Vec::new();

    for rel_path in files {
        let full_path = root.join(&rel_path);
        let label = rel_path.to_string_lossy().into_owned();
        if !full_path.is_file() {
            missing.push(label);
            continue;
        }
        let text = read_ascii_lf_text(&full_path, &label);
        for (line_no, tag) in find_opaque_review_round_tags(&text) {
            hits.push((label.clone(), line_no, tag));
        }
    }

    if let Some((path, line_no, tag)) = hits.first() {
        panic!(
            "found opaque review-round tag `{tag}` at {path}:{line_no} ({} total hit(s))",
            hits.len()
        );
    }
    assert!(
        missing.is_empty(),
        "expected public text file(s) missing: {missing:?}"
    );
}

#[test]
fn opaque_tag_scanner_boundaries() {
    let sample: String = ['R', '9', ' ', 'A', 'B', '4'].into_iter().collect();
    let wrapped = format!("prefix ({sample}) suffix");
    assert_eq!(
        find_opaque_review_round_tags(&wrapped),
        vec![(1, sample.clone())]
    );

    let mid_word_left = format!("X{sample}");
    assert!(find_opaque_review_round_tags(&mid_word_left).is_empty());

    let mid_word_right = format!("{sample}Z");
    assert!(find_opaque_review_round_tags(&mid_word_right).is_empty());

    let single_upper: String = ['R', '9', ' ', 'A', '4'].into_iter().collect();
    assert!(find_opaque_review_round_tags(&single_upper).is_empty());

    let lowercase: String = ['R', '9', ' ', 'a', 'b', '4'].into_iter().collect();
    assert!(find_opaque_review_round_tags(&lowercase).is_empty());
}

#[test]
fn svg_plates_pure_ascii_and_self_contained() {
    let root = manifest_dir();
    for &rel in EXPECTED_SVG_PLATES {
        let full = root.join(rel);
        assert!(full.is_file(), "expected SVG plate missing: {rel}");
        let text = read_ascii_lf_text(&full, rel);
        let lower = text.to_ascii_lowercase();
        assert!(lower.contains("<svg"), "{rel} must open an <svg> element");
        assert!(lower.contains("</svg>"), "{rel} must close </svg>");
        for forbidden in ["<script", "javascript:", "@import", "xlink:href", "href="] {
            assert!(
                !lower.contains(forbidden),
                "{rel} must not contain forbidden SVG token {forbidden}"
            );
        }
        assert!(
            !has_inline_event_handler(&text),
            "{rel} must not contain inline event handler attributes"
        );
        let without_xmlns = text.replace("xmlns=\"http://www.w3.org/2000/svg\"", "");
        let lower_clean = without_xmlns.to_ascii_lowercase();
        assert!(
            !lower_clean.contains("http://") && !lower_clean.contains("https://"),
            "{rel} must not contain external URLs outside the standard SVG xmlns"
        );
    }
}
