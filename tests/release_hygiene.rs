#![forbid(unsafe_code)]

use std::fs;
use std::path::{Path, PathBuf};

const EXPECTED_FIXTURES_BYTES: usize = 5_525;

const PUBLIC_TEXT_FILES: &[&str] = &[
    "Cargo.toml",
    "Cargo.lock",
    "src/lib.rs",
    "tests/contract.rs",
    "tests/release_hygiene.rs",
    "tests/support/mod.rs",
    "tests/data/fixtures.json",
    "LICENSE",
    "README.md",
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
        "Context",
        "Form",
        "Report",
        "Error",
        "MIT",
        "1.100.1",
        "publish = false",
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
}

#[test]
fn no_opaque_review_round_tags_in_public_files() {
    let root = manifest_dir();
    let mut hits = Vec::new();
    let mut missing = Vec::new();

    for &rel_path in PUBLIC_TEXT_FILES {
        let full_path = root.join(rel_path);
        if !full_path.is_file() {
            missing.push(rel_path);
            continue;
        }
        let text = read_ascii_lf_text(&full_path, rel_path);
        for (line_no, tag) in find_opaque_review_round_tags(&text) {
            hits.push((rel_path, line_no, tag));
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
