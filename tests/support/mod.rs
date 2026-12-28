use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;

use interval_affine_rs::{Error, Report};

pub const TICK_CAP: i64 = 1_000_000_000;
pub const SLOT_COUNT: usize = 8;
pub const EXPECTED_FIXTURES_SHA256: &str =
    "9753208d4e6652fd4a3bb5b73fc36c34677a8a69b4873e0cb74db8f78431c192";
pub const EXPECTED_FIXTURES_LEN: usize = 5525;

const EXPECTED_CASE_IDS: [&str; 8] = [
    "shared",
    "fresh",
    "partial",
    "signed",
    "equivalent",
    "owners",
    "slots",
    "limits",
];

// ---------------------------------------------------------------------------
// Pure-Rust FIPS 180-4 SHA-256 for self-contained byte-pinning of fixtures.
// ---------------------------------------------------------------------------

const SHA256_K: [u32; 64] = [
    0x428a_2f98,
    0x7137_4491,
    0xb5c0_fbcf,
    0xe9b5_dba5,
    0x3956_c25b,
    0x59f1_11f1,
    0x923f_82a4,
    0xab1c_5ed5,
    0xd807_aa98,
    0x1283_5b01,
    0x2431_85be,
    0x550c_7dc3,
    0x72be_5d74,
    0x80de_b1fe,
    0x9bdc_06a7,
    0xc19b_f174,
    0xe49b_69c1,
    0xefbe_4786,
    0x0fc1_9dc6,
    0x240c_a1cc,
    0x2de9_2c6f,
    0x4a74_84aa,
    0x5cb0_a9dc,
    0x76f9_88da,
    0x983e_5152,
    0xa831_c66d,
    0xb003_27c8,
    0xbf59_7fc7,
    0xc6e0_0bf3,
    0xd5a7_9147,
    0x06ca_6351,
    0x1429_2967,
    0x27b7_0a85,
    0x2e1b_2138,
    0x4d2c_6dfc,
    0x5338_0d13,
    0x650a_7354,
    0x766a_0abb,
    0x81c2_c92e,
    0x9272_2c85,
    0xa2bf_e8a1,
    0xa81a_664b,
    0xc24b_8b70,
    0xc76c_51a3,
    0xd192_e819,
    0xd699_0624,
    0xf40e_3585,
    0x106a_a070,
    0x19a4_c116,
    0x1e37_6c08,
    0x2748_774c,
    0x34b0_bcb5,
    0x391c_0cb3,
    0x4ed8_aa4a,
    0x5b9c_ca4f,
    0x682e_6ff3,
    0x748f_82ee,
    0x78a5_636f,
    0x84c8_7814,
    0x8cc7_0208,
    0x90be_fffa,
    0xa450_6ceb,
    0xbef9_a3f7,
    0xc671_78f2,
];

const SHA256_H0: [u32; 8] = [
    0x6a09_e667,
    0xbb67_ae85,
    0x3c6e_f372,
    0xa54f_f53a,
    0x510e_527f,
    0x9b05_688c,
    0x1f83_d9ab,
    0x5be0_cd19,
];

pub fn sha256_hex(data: &[u8]) -> String {
    let mut padded = Vec::with_capacity(data.len() + 72);
    padded.extend_from_slice(data);
    padded.push(0x80);
    while (padded.len() % 64) != 56 {
        padded.push(0);
    }
    let bit_len = (data.len() as u64).wrapping_mul(8);
    padded.extend_from_slice(&bit_len.to_be_bytes());

    let mut state = SHA256_H0;
    for chunk in padded.as_chunks::<64>().0 {
        let mut w = [0u32; 64];
        for (idx, word_bytes) in chunk.as_chunks::<4>().0.iter().enumerate() {
            w[idx] = u32::from_be_bytes(*word_bytes);
        }
        for i in 16..64 {
            let s0 = w[i - 15].rotate_right(7) ^ w[i - 15].rotate_right(18) ^ (w[i - 15] >> 3);
            let s1 = w[i - 2].rotate_right(17) ^ w[i - 2].rotate_right(19) ^ (w[i - 2] >> 10);
            w[i] = w[i - 16]
                .wrapping_add(s0)
                .wrapping_add(w[i - 7])
                .wrapping_add(s1);
        }

        let [mut a, mut b, mut c, mut d, mut e, mut f, mut g, mut h] = state;
        for i in 0..64 {
            let s1 = e.rotate_right(6) ^ e.rotate_right(11) ^ e.rotate_right(25);
            let ch = (e & f) ^ ((!e) & g);
            let temp1 = h
                .wrapping_add(s1)
                .wrapping_add(ch)
                .wrapping_add(SHA256_K[i])
                .wrapping_add(w[i]);
            let s0 = a.rotate_right(2) ^ a.rotate_right(13) ^ a.rotate_right(22);
            let maj = (a & b) ^ (a & c) ^ (b & c);
            let temp2 = s0.wrapping_add(maj);

            h = g;
            g = f;
            f = e;
            e = d.wrapping_add(temp1);
            d = c;
            c = b;
            b = a;
            a = temp1.wrapping_add(temp2);
        }

        let delta = [a, b, c, d, e, f, g, h];
        for (slot, addend) in state.iter_mut().zip(delta) {
            *slot = slot.wrapping_add(addend);
        }
    }

    let mut hex = String::with_capacity(64);
    for word in state {
        let _ = write!(&mut hex, "{word:08x}");
    }
    hex
}

// ---------------------------------------------------------------------------
// Strict zero-dependency JSON parser: integer tokens only, no duplicate keys.
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum JsonValue {
    Null,
    Bool(bool),
    Int(i64),
    Str(String),
    Array(Vec<JsonValue>),
    Object(Vec<(String, JsonValue)>),
}

struct JsonParser<'a> {
    src: &'a [u8],
    pos: usize,
    depth: usize,
}

impl<'a> JsonParser<'a> {
    const MAX_DEPTH: usize = 64;

    fn new(input: &'a str) -> Self {
        Self {
            src: input.as_bytes(),
            pos: 0,
            depth: 0,
        }
    }

    fn skip_ws(&mut self) {
        while let Some(&b) = self.src.get(self.pos) {
            if matches!(b, b' ' | b'\t' | b'\n' | b'\r') {
                self.pos += 1;
            } else {
                break;
            }
        }
    }

    fn peek(&self) -> Option<u8> {
        self.src.get(self.pos).copied()
    }

    fn parse_root(&mut self) -> Result<JsonValue, String> {
        self.skip_ws();
        let val = self.parse_value()?;
        self.skip_ws();
        if self.pos != self.src.len() {
            return Err(format!("trailing JSON bytes at offset {}", self.pos));
        }
        Ok(val)
    }

    fn parse_value(&mut self) -> Result<JsonValue, String> {
        self.skip_ws();
        let Some(b) = self.peek() else {
            return Err(format!("unexpected EOF at offset {}", self.pos));
        };
        match b {
            b'{' => self.parse_object(),
            b'[' => self.parse_array(),
            b'"' => self.parse_string().map(JsonValue::Str),
            b'-' | b'0'..=b'9' => self.parse_int().map(JsonValue::Int),
            b'n' => self.parse_literal(b"null", JsonValue::Null),
            b't' => self.parse_literal(b"true", JsonValue::Bool(true)),
            b'f' => self.parse_literal(b"false", JsonValue::Bool(false)),
            _ => Err(format!(
                "unexpected JSON byte 0x{b:02x} at offset {}",
                self.pos
            )),
        }
    }

    fn parse_literal(&mut self, expected: &[u8], val: JsonValue) -> Result<JsonValue, String> {
        if self.src.get(self.pos..self.pos + expected.len()) == Some(expected) {
            self.pos += expected.len();
            Ok(val)
        } else {
            Err(format!("invalid JSON literal at offset {}", self.pos))
        }
    }

    fn parse_object(&mut self) -> Result<JsonValue, String> {
        self.depth += 1;
        if self.depth > Self::MAX_DEPTH {
            return Err("JSON nesting depth exceeded".to_string());
        }
        self.pos += 1; // '{'
        self.skip_ws();
        let mut entries = Vec::new();
        let mut seen = BTreeSet::new();
        if self.peek() == Some(b'}') {
            self.pos += 1;
            self.depth -= 1;
            return Ok(JsonValue::Object(entries));
        }
        loop {
            self.skip_ws();
            if self.peek() != Some(b'"') {
                return Err(format!("expected JSON object key at offset {}", self.pos));
            }
            let key = self.parse_string()?;
            if !seen.insert(key.clone()) {
                return Err(format!("duplicate JSON key \"{key}\""));
            }
            self.skip_ws();
            if self.peek() != Some(b':') {
                return Err(format!(
                    "expected ':' after key \"{key}\" at offset {}",
                    self.pos
                ));
            }
            self.pos += 1;
            let val = self.parse_value()?;
            entries.push((key, val));
            self.skip_ws();
            match self.peek() {
                Some(b',') => {
                    self.pos += 1;
                }
                Some(b'}') => {
                    self.pos += 1;
                    self.depth -= 1;
                    return Ok(JsonValue::Object(entries));
                }
                _ => {
                    return Err(format!(
                        "expected ',' or '}}' in JSON object at offset {}",
                        self.pos
                    ));
                }
            }
        }
    }

    fn parse_array(&mut self) -> Result<JsonValue, String> {
        self.depth += 1;
        if self.depth > Self::MAX_DEPTH {
            return Err("JSON nesting depth exceeded".to_string());
        }
        self.pos += 1; // '['
        self.skip_ws();
        let mut items = Vec::new();
        if self.peek() == Some(b']') {
            self.pos += 1;
            self.depth -= 1;
            return Ok(JsonValue::Array(items));
        }
        loop {
            let val = self.parse_value()?;
            items.push(val);
            self.skip_ws();
            match self.peek() {
                Some(b',') => {
                    self.pos += 1;
                }
                Some(b']') => {
                    self.pos += 1;
                    self.depth -= 1;
                    return Ok(JsonValue::Array(items));
                }
                _ => {
                    return Err(format!(
                        "expected ',' or ']' in JSON array at offset {}",
                        self.pos
                    ));
                }
            }
        }
    }

    fn parse_string(&mut self) -> Result<String, String> {
        self.pos += 1; // '"'
        let mut out = String::new();
        while let Some(&b) = self.src.get(self.pos) {
            match b {
                b'"' => {
                    self.pos += 1;
                    return Ok(out);
                }
                b'\\' => {
                    self.pos += 1;
                    let Some(&esc) = self.src.get(self.pos) else {
                        return Err("unterminated JSON escape".to_string());
                    };
                    self.pos += 1;
                    match esc {
                        b'"' => out.push('"'),
                        b'\\' => out.push('\\'),
                        b'/' => out.push('/'),
                        b'b' => out.push('\u{0008}'),
                        b'f' => out.push('\u{000C}'),
                        b'n' => out.push('\n'),
                        b'r' => out.push('\r'),
                        b't' => out.push('\t'),
                        b'u' => {
                            let code = self.parse_hex4()?;
                            if (0xD800..=0xDBFF).contains(&code) {
                                if self.src.get(self.pos..self.pos + 2) != Some(b"\\u") {
                                    return Err("unpaired high UTF-16 surrogate".to_string());
                                }
                                self.pos += 2;
                                let low = self.parse_hex4()?;
                                if !(0xDC00..=0xDFFF).contains(&low) {
                                    return Err("invalid low UTF-16 surrogate".to_string());
                                }
                                let cp = 0x10000
                                    + ((u32::from(code) - 0xD800) << 10)
                                    + (u32::from(low) - 0xDC00);
                                let ch = char::from_u32(cp)
                                    .ok_or_else(|| "invalid Unicode scalar".to_string())?;
                                out.push(ch);
                            } else if (0xDC00..=0xDFFF).contains(&code) {
                                return Err("unexpected low UTF-16 surrogate".to_string());
                            } else {
                                let ch = char::from_u32(u32::from(code))
                                    .ok_or_else(|| "invalid Unicode scalar".to_string())?;
                                out.push(ch);
                            }
                        }
                        _ => return Err(format!("invalid JSON escape '\\{}'", esc as char)),
                    }
                }
                0x00..=0x1F => {
                    return Err(format!(
                        "unescaped control character 0x{b:02x} at offset {}",
                        self.pos
                    ));
                }
                _ => {
                    let rest = std::str::from_utf8(&self.src[self.pos..])
                        .map_err(|_| "invalid UTF-8 in JSON string".to_string())?;
                    let ch = rest
                        .chars()
                        .next()
                        .ok_or_else(|| "unexpected EOF in string".to_string())?;
                    out.push(ch);
                    self.pos += ch.len_utf8();
                }
            }
        }
        Err("unterminated JSON string".to_string())
    }

    fn parse_hex4(&mut self) -> Result<u16, String> {
        let Some(slice) = self.src.get(self.pos..self.pos + 4) else {
            return Err("truncated \\u escape".to_string());
        };
        let s = std::str::from_utf8(slice).map_err(|_| "invalid \\u hex".to_string())?;
        let val = u16::from_str_radix(s, 16).map_err(|_| format!("invalid \\u hex \"{s}\""))?;
        self.pos += 4;
        Ok(val)
    }

    fn parse_int(&mut self) -> Result<i64, String> {
        let start = self.pos;
        if self.peek() == Some(b'-') {
            self.pos += 1;
        }
        match self.peek() {
            Some(b'0') => {
                self.pos += 1;
                if matches!(self.peek(), Some(b'0'..=b'9')) {
                    return Err(format!("leading zero in integer token at offset {start}"));
                }
            }
            Some(b'1'..=b'9') => {
                self.pos += 1;
                while matches!(self.peek(), Some(b'0'..=b'9')) {
                    self.pos += 1;
                }
            }
            _ => return Err(format!("invalid JSON number at offset {start}")),
        }
        if matches!(self.peek(), Some(b'.' | b'e' | b'E')) {
            return Err(format!("non-integer JSON number token at offset {start}"));
        }
        let token = std::str::from_utf8(&self.src[start..self.pos])
            .map_err(|_| "invalid UTF-8 in integer token".to_string())?;
        if token == "-0" {
            return Err(format!("negative zero integer token at offset {start}"));
        }
        token
            .parse::<i64>()
            .map_err(|_| format!("integer token \"{token}\" out of i64 range"))
    }
}

pub fn parse_json_strict(input: &str) -> Result<JsonValue, String> {
    JsonParser::new(input).parse_root()
}

// ---------------------------------------------------------------------------
// Strict fixture schema reader (`interval-affine-plan/1`).
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FixtureOwner {
    P,
    Q,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum FixtureOp {
    Observe {
        owner: FixtureOwner,
        lo: i64,
        hi: i64,
    },
    Copy {
        src: String,
    },
    Add {
        lhs: String,
        rhs: String,
    },
    Sub {
        lhs: String,
        rhs: String,
    },
    Scale {
        src: String,
        gain: i64,
    },
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum FixtureExpected {
    Report(Report),
    Error(Error),
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FixtureStep {
    pub name: Option<String>,
    pub op: FixtureOp,
    pub expected: FixtureExpected,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FixtureCase {
    pub id: String,
    pub steps: Vec<FixtureStep>,
    pub plain: Vec<(String, (i64, i64))>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FixtureFile {
    pub cases: Vec<FixtureCase>,
    pub total_steps: usize,
    pub report_steps: usize,
    pub error_steps: usize,
}

fn take_exact_object_fields(
    val: JsonValue,
    required: &[&str],
    ctx_label: &str,
) -> Result<BTreeMap<String, JsonValue>, String> {
    let JsonValue::Object(entries) = val else {
        return Err(format!("{ctx_label}: expected JSON object"));
    };
    let req_set: BTreeSet<&str> = required.iter().copied().collect();
    let mut map = BTreeMap::new();
    for (k, v) in entries {
        if !req_set.contains(k.as_str()) {
            return Err(format!("{ctx_label}: unexpected extra field \"{k}\""));
        }
        if map.insert(k.clone(), v).is_some() {
            return Err(format!("{ctx_label}: duplicate field \"{k}\""));
        }
    }
    for &key in required {
        if !map.contains_key(key) {
            return Err(format!("{ctx_label}: missing required field \"{key}\""));
        }
    }
    Ok(map)
}

fn expect_str(val: JsonValue, ctx_label: &str) -> Result<String, String> {
    match val {
        JsonValue::Str(s) => Ok(s),
        _ => Err(format!("{ctx_label}: expected string")),
    }
}

fn expect_int(val: JsonValue, ctx_label: &str) -> Result<i64, String> {
    match val {
        JsonValue::Int(n) => Ok(n),
        _ => Err(format!("{ctx_label}: expected integer")),
    }
}

fn expect_array(val: JsonValue, ctx_label: &str) -> Result<Vec<JsonValue>, String> {
    match val {
        JsonValue::Array(items) => Ok(items),
        _ => Err(format!("{ctx_label}: expected array")),
    }
}

fn parse_error_variant(name: &str) -> Result<Error, String> {
    match name {
        "InputRange" => Ok(Error::InputRange),
        "Reversed" => Ok(Error::Reversed),
        "Exhausted" => Ok(Error::Exhausted),
        "ContextMismatch" => Ok(Error::ContextMismatch),
        "ScaleRange" => Ok(Error::ScaleRange),
        "Overflow" => Ok(Error::Overflow),
        other => Err(format!("unknown error variant \"{other}\"")),
    }
}

fn parse_expected_report(val: JsonValue, ctx_label: &str) -> Result<Report, String> {
    let items = expect_array(val, ctx_label)?;
    if items.len() != 4 {
        return Err(format!("{ctx_label}: expected 4-element report array"));
    }
    let mut it = items.into_iter();
    let lo = expect_int(it.next().unwrap(), ctx_label)?;
    let hi = expect_int(it.next().unwrap(), ctx_label)?;
    let mid2 = expect_int(it.next().unwrap(), ctx_label)?;
    let prefix = expect_array(it.next().unwrap(), ctx_label)?;
    if prefix.len() > SLOT_COUNT {
        return Err(format!(
            "{ctx_label}: coeff2 prefix length {} exceeds {SLOT_COUNT}",
            prefix.len()
        ));
    }
    let mut coeff2 = [0i64; SLOT_COUNT];
    for (slot, raw) in coeff2.iter_mut().zip(prefix) {
        *slot = expect_int(raw, ctx_label)?;
    }
    Ok(Report {
        lo,
        hi,
        mid2,
        coeff2,
    })
}

pub fn parse_fixtures_json(input: &str) -> Result<FixtureFile, String> {
    let root = parse_json_strict(input)?;
    let mut top = take_exact_object_fields(root, &["format", "status", "tick", "cases"], "root")?;

    let format = expect_str(top.remove("format").unwrap(), "root.format")?;
    if format != "interval-affine-plan/1" {
        return Err(format!("unexpected fixture format \"{format}\""));
    }
    let _status = expect_str(top.remove("status").unwrap(), "root.status")?;
    let _tick = expect_str(top.remove("tick").unwrap(), "root.tick")?;
    let raw_cases = expect_array(top.remove("cases").unwrap(), "root.cases")?;

    let mut cases = Vec::with_capacity(raw_cases.len());
    let mut seen_case_ids = BTreeSet::new();
    let mut total_steps = 0usize;
    let mut report_steps = 0usize;
    let mut error_steps = 0usize;

    for (case_idx, raw_case) in raw_cases.into_iter().enumerate() {
        let label = format!("cases[{case_idx}]");
        let mut obj = take_exact_object_fields(raw_case, &["id", "steps", "plain"], &label)?;
        let id = expect_str(obj.remove("id").unwrap(), &format!("{label}.id"))?;
        if !seen_case_ids.insert(id.clone()) {
            return Err(format!("duplicate case id \"{id}\""));
        }
        if !EXPECTED_CASE_IDS.contains(&id.as_str()) {
            return Err(format!("unknown case id \"{id}\""));
        }

        let raw_steps = expect_array(obj.remove("steps").unwrap(), &format!("{id}.steps"))?;
        let mut bound_names = BTreeSet::new();
        let mut steps = Vec::with_capacity(raw_steps.len());

        for (step_idx, raw_step) in raw_steps.into_iter().enumerate() {
            let step_label = format!("{id}.steps[{step_idx}]");
            let mut elems = expect_array(raw_step, &step_label)?;
            if elems.len() < 4 {
                return Err(format!("{step_label}: step arity too small"));
            }
            let expected_raw = elems.pop().unwrap();
            let mut it = elems.into_iter();
            let op_str = expect_str(it.next().unwrap(), &step_label)?;
            let name = match it.next().unwrap() {
                JsonValue::Null => None,
                JsonValue::Str(s) => {
                    if s.is_empty() {
                        return Err(format!("{step_label}: empty bound name"));
                    }
                    Some(s)
                }
                _ => return Err(format!("{step_label}: bound name must be string or null")),
            };

            let args: Vec<JsonValue> = it.collect();
            let op = match op_str.as_str() {
                "observe" => {
                    if args.len() != 3 {
                        return Err(format!("{step_label}: observe expects 3 arguments"));
                    }
                    let mut a = args.into_iter();
                    let owner_str = expect_str(a.next().unwrap(), &step_label)?;
                    let owner = match owner_str.as_str() {
                        "p" => FixtureOwner::P,
                        "q" => FixtureOwner::Q,
                        _ => return Err(format!("{step_label}: unknown owner \"{owner_str}\"")),
                    };
                    let lo = expect_int(a.next().unwrap(), &step_label)?;
                    let hi = expect_int(a.next().unwrap(), &step_label)?;
                    FixtureOp::Observe { owner, lo, hi }
                }
                "copy" => {
                    if args.len() != 1 {
                        return Err(format!("{step_label}: copy expects 1 argument"));
                    }
                    let src = expect_str(args.into_iter().next().unwrap(), &step_label)?;
                    if !bound_names.contains(&src) {
                        return Err(format!("{step_label}: unknown reference \"{src}\""));
                    }
                    FixtureOp::Copy { src }
                }
                "add" | "sub" => {
                    if args.len() != 2 {
                        return Err(format!("{step_label}: {op_str} expects 2 arguments"));
                    }
                    let mut a = args.into_iter();
                    let lhs = expect_str(a.next().unwrap(), &step_label)?;
                    let rhs = expect_str(a.next().unwrap(), &step_label)?;
                    if !bound_names.contains(&lhs) {
                        return Err(format!("{step_label}: unknown lhs reference \"{lhs}\""));
                    }
                    if !bound_names.contains(&rhs) {
                        return Err(format!("{step_label}: unknown rhs reference \"{rhs}\""));
                    }
                    if op_str == "add" {
                        FixtureOp::Add { lhs, rhs }
                    } else {
                        FixtureOp::Sub { lhs, rhs }
                    }
                }
                "scale" => {
                    if args.len() != 2 {
                        return Err(format!("{step_label}: scale expects 2 arguments"));
                    }
                    let mut a = args.into_iter();
                    let src = expect_str(a.next().unwrap(), &step_label)?;
                    if !bound_names.contains(&src) {
                        return Err(format!("{step_label}: unknown reference \"{src}\""));
                    }
                    let gain = expect_int(a.next().unwrap(), &step_label)?;
                    FixtureOp::Scale { src, gain }
                }
                _ => return Err(format!("{step_label}: unknown operation \"{op_str}\"")),
            };

            let expected = match expected_raw {
                JsonValue::Array(_) => {
                    let Some(ref bound) = name else {
                        return Err(format!("{step_label}: success step must bind a name"));
                    };
                    if !bound_names.insert(bound.clone()) {
                        return Err(format!("{step_label}: duplicate bound name \"{bound}\""));
                    }
                    report_steps += 1;
                    FixtureExpected::Report(parse_expected_report(expected_raw, &step_label)?)
                }
                JsonValue::Str(err_str) => {
                    if name.is_some() {
                        return Err(format!("{step_label}: error step must have null name"));
                    }
                    error_steps += 1;
                    FixtureExpected::Error(parse_error_variant(&err_str)?)
                }
                _ => {
                    return Err(format!(
                        "{step_label}: expected report array or error string"
                    ));
                }
            };

            total_steps += 1;
            steps.push(FixtureStep { name, op, expected });
        }

        let JsonValue::Object(raw_plain) = obj.remove("plain").unwrap() else {
            return Err(format!("{id}.plain: expected JSON object"));
        };
        let mut plain = Vec::with_capacity(raw_plain.len());
        for (k, v) in raw_plain {
            if !bound_names.contains(&k) {
                return Err(format!("{id}.plain: unknown bound name \"{k}\""));
            }
            let pair = expect_array(v, &format!("{id}.plain.{k}"))?;
            if pair.len() != 2 {
                return Err(format!("{id}.plain.{k}: expected [lo, hi]"));
            }
            let mut it = pair.into_iter();
            let lo = expect_int(it.next().unwrap(), &format!("{id}.plain.{k}[0]"))?;
            let hi = expect_int(it.next().unwrap(), &format!("{id}.plain.{k}[1]"))?;
            plain.push((k, (lo, hi)));
        }

        cases.push(FixtureCase { id, steps, plain });
    }

    let actual_ids: Vec<&str> = cases.iter().map(|c| c.id.as_str()).collect();
    if actual_ids.as_slice() != EXPECTED_CASE_IDS {
        return Err(format!(
            "case id list mismatch: expected {EXPECTED_CASE_IDS:?}, got {actual_ids:?}"
        ));
    }
    if total_steps != 79 || report_steps != 63 || error_steps != 16 {
        return Err(format!(
            "fixture step count mismatch: total={total_steps}, reports={report_steps}, errors={error_steps}"
        ));
    }

    Ok(FixtureFile {
        cases,
        total_steps,
        report_steps,
        error_steps,
    })
}

// ---------------------------------------------------------------------------
// Independent scalar corner oracle (no affine weights or crate helpers).
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct OwnerId(usize);

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ExprId(usize);

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct OverflowWitness {
    pub corner: Vec<i64>,
    pub value: Option<i128>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum OracleError {
    InputRange,
    Reversed,
    Exhausted,
    ContextMismatch,
    ScaleRange,
    Overflow { witnesses: Vec<OverflowWitness> },
}

impl OracleError {
    pub fn as_lib_error(&self) -> Error {
        match self {
            Self::InputRange => Error::InputRange,
            Self::Reversed => Error::Reversed,
            Self::Exhausted => Error::Exhausted,
            Self::ContextMismatch => Error::ContextMismatch,
            Self::ScaleRange => Error::ScaleRange,
            Self::Overflow { .. } => Error::Overflow,
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct OracleEval {
    pub id: ExprId,
    pub report: Report,
    pub corners: Vec<i128>,
}

#[derive(Debug, Clone, Copy)]
enum OracleExpr {
    Point(i64),
    Nonpoint(usize),
    Add(usize, usize),
    Sub(usize, usize),
    Scale(usize, i64),
}

#[derive(Debug, Clone, Copy)]
struct OracleNode {
    owner: OwnerId,
    expr: OracleExpr,
}

#[derive(Debug, Default)]
struct OracleOwner {
    nonpoints: Vec<(i64, i64)>,
}

#[derive(Debug, Default)]
pub struct Oracle {
    owners: Vec<OracleOwner>,
    nodes: Vec<OracleNode>,
}

impl Oracle {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn new_owner(&mut self) -> OwnerId {
        let id = OwnerId(self.owners.len());
        self.owners.push(OracleOwner::default());
        id
    }

    pub fn observe(&mut self, owner: OwnerId, lo: i64, hi: i64) -> Result<OracleEval, OracleError> {
        if !(-TICK_CAP..=TICK_CAP).contains(&lo) || !(-TICK_CAP..=TICK_CAP).contains(&hi) {
            return Err(OracleError::InputRange);
        }
        if lo > hi {
            return Err(OracleError::Reversed);
        }
        if lo == hi {
            return self.commit_expr(owner, OracleExpr::Point(lo));
        }
        let next_idx = self.owners[owner.0].nonpoints.len();
        if next_idx >= SLOT_COUNT {
            return Err(OracleError::Exhausted);
        }
        self.owners[owner.0].nonpoints.push((lo, hi));
        match self.commit_expr(owner, OracleExpr::Nonpoint(next_idx)) {
            Ok(ev) => Ok(ev),
            Err(err) => {
                self.owners[owner.0].nonpoints.pop();
                Err(err)
            }
        }
    }

    pub fn copy(&self, id: ExprId) -> OracleEval {
        let node = self.nodes[id.0];
        let (report, corners) = self
            .eval_candidate(node.owner, node.expr)
            .expect("committed oracle node must stay within cap");
        OracleEval {
            id,
            report,
            corners,
        }
    }

    pub fn add(&mut self, lhs: ExprId, rhs: ExprId) -> Result<OracleEval, OracleError> {
        let owner = self.nodes[lhs.0].owner;
        if owner != self.nodes[rhs.0].owner {
            return Err(OracleError::ContextMismatch);
        }
        self.commit_expr(owner, OracleExpr::Add(lhs.0, rhs.0))
    }

    pub fn sub(&mut self, lhs: ExprId, rhs: ExprId) -> Result<OracleEval, OracleError> {
        let owner = self.nodes[lhs.0].owner;
        if owner != self.nodes[rhs.0].owner {
            return Err(OracleError::ContextMismatch);
        }
        self.commit_expr(owner, OracleExpr::Sub(lhs.0, rhs.0))
    }

    pub fn scale(&mut self, src: ExprId, gain: i64) -> Result<OracleEval, OracleError> {
        if !(-TICK_CAP..=TICK_CAP).contains(&gain) {
            return Err(OracleError::ScaleRange);
        }
        let owner = self.nodes[src.0].owner;
        self.commit_expr(owner, OracleExpr::Scale(src.0, gain))
    }

    pub fn report(&self, id: ExprId) -> Report {
        self.copy(id).report
    }

    fn commit_expr(&mut self, owner: OwnerId, expr: OracleExpr) -> Result<OracleEval, OracleError> {
        let (report, corners) = self.eval_candidate(owner, expr)?;
        let id = ExprId(self.nodes.len());
        self.nodes.push(OracleNode { owner, expr });
        Ok(OracleEval {
            id,
            report,
            corners,
        })
    }

    fn eval_candidate(
        &self,
        owner: OwnerId,
        candidate: OracleExpr,
    ) -> Result<(Report, Vec<i128>), OracleError> {
        let nonpoints = &self.owners[owner.0].nonpoints;
        let k = nonpoints.len();
        let corner_count = 1usize << k;
        let cap = i128::from(TICK_CAP);

        let mut corners = Vec::with_capacity(corner_count);
        let mut witnesses = Vec::new();
        let mut vals = vec![0i128; self.nodes.len()];
        let mut min_val = i128::MAX;
        let mut max_val = i128::MIN;

        for tuple_idx in 0..corner_count {
            let corner_choice = |event_idx: usize| -> i64 {
                let bit = (tuple_idx >> (k - 1 - event_idx)) & 1;
                let (lo, hi) = nonpoints[event_idx];
                if bit == 0 {
                    lo
                } else {
                    hi
                }
            };

            for (idx, node) in self.nodes.iter().enumerate() {
                if node.owner != owner {
                    continue;
                }
                vals[idx] = match node.expr {
                    OracleExpr::Point(v) => i128::from(v),
                    OracleExpr::Nonpoint(j) => i128::from(corner_choice(j)),
                    OracleExpr::Add(l, r) => vals[l]
                        .checked_add(vals[r])
                        .expect("committed node sum cannot overflow i128"),
                    OracleExpr::Sub(l, r) => vals[l]
                        .checked_sub(vals[r])
                        .expect("committed node diff cannot overflow i128"),
                    OracleExpr::Scale(x, g) => vals[x]
                        .checked_mul(i128::from(g))
                        .expect("committed node scale cannot overflow i128"),
                };
            }

            let out = match candidate {
                OracleExpr::Point(v) => Some(i128::from(v)),
                OracleExpr::Nonpoint(j) => Some(i128::from(corner_choice(j))),
                OracleExpr::Add(l, r) => vals[l].checked_add(vals[r]),
                OracleExpr::Sub(l, r) => vals[l].checked_sub(vals[r]),
                OracleExpr::Scale(x, g) => vals[x].checked_mul(i128::from(g)),
            };

            match out {
                Some(v) if (-cap..=cap).contains(&v) => {
                    if v < min_val {
                        min_val = v;
                    }
                    if v > max_val {
                        max_val = v;
                    }
                    corners.push(v);
                }
                other => {
                    let tuple: Vec<i64> = (0..k).map(corner_choice).collect();
                    witnesses.push(OverflowWitness {
                        corner: tuple,
                        value: other,
                    });
                }
            }
        }

        if !witnesses.is_empty() {
            return Err(OracleError::Overflow { witnesses });
        }

        let lo = i64::try_from(min_val).expect("validated lo fits i64");
        let hi = i64::try_from(max_val).expect("validated hi fits i64");
        let mid2 = i64::try_from(min_val + max_val).expect("validated mid2 fits i64");
        let all_low = corners[0];
        let mut coeff2 = [0i64; SLOT_COUNT];
        for (j, slot) in coeff2.iter_mut().enumerate().take(k) {
            let only_j_high = corners[1usize << (k - 1 - j)];
            *slot = i64::try_from(only_j_high - all_low).expect("validated coeff2 fits i64");
        }

        Ok((
            Report {
                lo,
                hi,
                mid2,
                coeff2,
            },
            corners,
        ))
    }
}

// ---------------------------------------------------------------------------
// Plain interval comparator (for fixtures.json `plain` rows only; NOT oracle).
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct PlainInterval {
    pub lo: i128,
    pub hi: i128,
}

impl PlainInterval {
    pub fn observe(lo: i64, hi: i64) -> Self {
        Self {
            lo: i128::from(lo),
            hi: i128::from(hi),
        }
    }

    pub fn add(self, other: Self) -> Self {
        Self {
            lo: self.lo + other.lo,
            hi: self.hi + other.hi,
        }
    }

    pub fn sub(self, other: Self) -> Self {
        Self {
            lo: self.lo - other.hi,
            hi: self.hi - other.lo,
        }
    }

    pub fn scale(self, gain: i64) -> Self {
        let g = i128::from(gain);
        let p = self.lo * g;
        let q = self.hi * g;
        Self {
            lo: p.min(q),
            hi: p.max(q),
        }
    }
}
