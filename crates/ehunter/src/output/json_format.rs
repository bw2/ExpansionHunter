//! JSON text as nlohmann::json 3.9 (`thirdparty/json/json.hpp`) writes it with `dump(2)`, which is how the C++ tool
//! writes its JSON output: objects with their keys in byte order (nlohmann's `std::map`), two-space indentation, `{}` and
//! `[]` for empty containers, control characters escaped as `\u00xx`, and floating-point numbers in nlohmann's own
//! format (the Grisu2 digits of `dtoa_impl`, laid out like `%g` with `.0` added to integral values, e.g. `1.0`, `0.001`,
//! `1e-05`, `1e+16`; NaN and infinities as `null`).

use std::fmt::Write as _;

use serde_json::Value;

/// Appends the text of `value` to `out` as nlohmann's `dump(2)` writes it, with every line after the first indented by
/// `indent` more spaces. With `indent` 2 this is `formatAsTopLevelValue` (`io/JsonWriter.cpp:94-108`), the value of a
/// top-level field of the output document. Port of `serializer::dump` (`json.hpp:15534-15816`).
pub fn write_json_value(out: &mut String, value: &Value, indent: usize) {
    write_value(out, value, indent, false);
}

/// [`write_json_value`], but with each object of exactly a "count" and a "reads" whole number, which only the motif
/// counts have, on one line: `{ "count": 143, "reads": 26 }`. This is the text of the optimized-streaming JSON
/// writer, which C++ gets by rewriting the `dump(2)` text (`inlineMotifCountObjects`,
/// `io/IterativeJsonWriter.cpp:62-107`); the seeking-mode writer spreads these objects over four lines.
pub fn write_json_value_inlining_motif_counts(out: &mut String, value: &Value, indent: usize) {
    write_value(out, value, indent, true);
}

fn write_value(out: &mut String, value: &Value, indent: usize, inline_motif_counts: bool) {
    match value {
        Value::Null => out.push_str("null"),
        Value::Bool(flag) => out.push_str(if *flag { "true" } else { "false" }),
        Value::Number(number) => match (number.as_u64(), number.as_i64(), number.as_f64()) {
            (Some(unsigned), _, _) => write!(out, "{unsigned}").expect("writing to a String"),
            (None, Some(signed), _) => write!(out, "{signed}").expect("writing to a String"),
            (None, None, Some(float)) => out.push_str(&format_float(float)),
            (None, None, None) => out.push_str("null"),
        },
        Value::String(text) => write_json_string(out, text),
        Value::Array(elements) => {
            if elements.is_empty() {
                out.push_str("[]");
                return;
            }
            out.push_str("[\n");
            for (index, element) in elements.iter().enumerate() {
                push_spaces(out, indent + 2);
                write_value(out, element, indent + 2, inline_motif_counts);
                out.push_str(if index + 1 < elements.len() {
                    ",\n"
                } else {
                    "\n"
                });
            }
            push_spaces(out, indent);
            out.push(']');
        }
        Value::Object(fields) => {
            if fields.is_empty() {
                out.push_str("{}");
                return;
            }
            if inline_motif_counts && fields.len() == 2 {
                let count = fields.get("count").and_then(Value::as_u64);
                let reads = fields.get("reads").and_then(Value::as_u64);
                if let (Some(count), Some(reads)) = (count, reads) {
                    write!(out, "{{ \"count\": {count}, \"reads\": {reads} }}")
                        .expect("writing to a String");
                    return;
                }
            }
            out.push_str("{\n");
            for (index, (key, field_value)) in fields.iter().enumerate() {
                push_spaces(out, indent + 2);
                write_json_string(out, key);
                out.push_str(": ");
                write_value(out, field_value, indent + 2, inline_motif_counts);
                out.push_str(if index + 1 < fields.len() {
                    ",\n"
                } else {
                    "\n"
                });
            }
            push_spaces(out, indent);
            out.push('}');
        }
    }
}

/// The text of `value` as nlohmann's `dump(2)` writes it.
pub fn dump_json(value: &Value) -> String {
    let mut out = String::new();
    write_json_value(&mut out, value, 0);
    out
}

fn push_spaces(out: &mut String, count: usize) {
    const SPACES: &str = "                                ";
    let mut remaining = count;
    while remaining > 0 {
        let chunk = remaining.min(SPACES.len());
        out.push_str(&SPACES[..chunk]);
        remaining -= chunk;
    }
}

/// Appends a quoted JSON string: `"` and `\` escaped, the control characters with a short escape (`\b`, `\t`, `\n`,
/// `\f`, `\r`) written that way, the other control characters as `\u00xx`, and everything else as is (nlohmann's
/// `dump_escaped` without `ensure_ascii`, `json.hpp:15818-15990`).
pub fn write_json_string(out: &mut String, text: &str) {
    out.push('"');
    // The bytes to escape are ASCII, so the runs between them end on character boundaries
    let mut run_start = 0;
    for (index, byte) in text.bytes().enumerate() {
        let escape = match byte {
            b'"' => "\\\"",
            b'\\' => "\\\\",
            0x08 => "\\b",
            b'\t' => "\\t",
            b'\n' => "\\n",
            0x0c => "\\f",
            b'\r' => "\\r",
            0x00..=0x1f => "",
            _ => continue,
        };
        out.push_str(&text[run_start..index]);
        if escape.is_empty() {
            write!(out, "\\u{byte:04x}").expect("writing to a String");
        } else {
            out.push_str(escape);
        }
        run_start = index + 1;
    }
    out.push_str(&text[run_start..]);
    out.push('"');
}

/// A floating-point number as nlohmann writes it (`serializer::dump_float` and `to_chars`, `json.hpp:16200-16227,
/// 15399-15440`): `null` for NaN and infinities; otherwise the Grisu2 digits in fixed notation for decimal exponents in
/// [-4, 15) (with `.0` added to integral values) and in exponential notation, with a sign and at least two exponent
/// digits, elsewhere.
pub fn format_float(value: f64) -> String {
    if !value.is_finite() {
        return "null".to_string();
    }
    let mut text = String::new();
    let mut value = value;
    if value.is_sign_negative() {
        value = -value;
        text.push('-');
    }
    if value == 0.0 {
        text.push_str("0.0");
        return text;
    }
    let (digits, decimal_exponent) = grisu2(value);
    format_buffer(&mut text, &digits, decimal_exponent);
    text
}

/// `f * 2^e` (`dtoa_impl::diyfp`, `json.hpp:14390-14505`)
#[derive(Debug, Clone, Copy)]
struct DiyFp {
    f: u64,
    e: i32,
}

impl DiyFp {
    /// x - y for x.e == y.e and x.f >= y.f
    fn sub(x: DiyFp, y: DiyFp) -> DiyFp {
        DiyFp {
            f: x.f - y.f,
            e: x.e,
        }
    }

    /// The upper 64 bits of x * y, rounded with ties up
    fn mul(x: DiyFp, y: DiyFp) -> DiyFp {
        // The product is at most (2^64 - 1)^2, so adding the rounding half (2^63) does not overflow
        DiyFp {
            f: ((u128::from(x.f) * u128::from(y.f) + (1u128 << 63)) >> 64) as u64,
            e: x.e + y.e + 64,
        }
    }

    /// Shifts the significand left until its top bit is set (x.f != 0)
    fn normalize(mut x: DiyFp) -> DiyFp {
        while x.f >> 63 == 0 {
            x.f <<= 1;
            x.e -= 1;
        }
        x
    }

    /// The same value with the exponent `target_exponent` (<= x.e, without losing bits)
    fn normalize_to(x: DiyFp, target_exponent: i32) -> DiyFp {
        let delta = x.e - target_exponent;
        DiyFp {
            f: x.f << delta,
            e: target_exponent,
        }
    }
}

/// The normalized value and the normalized boundaries of its rounding interval, which share the exponent of the upper
/// boundary, for a finite positive double (`compute_boundaries`, `json.hpp:14522-14585`).
fn compute_boundaries(value: f64) -> (DiyFp, DiyFp, DiyFp) {
    const PRECISION: u32 = 53;
    const BIAS: i32 = 1024 - 1 + (PRECISION as i32 - 1);
    const MIN_EXP: i32 = 1 - BIAS;
    const HIDDEN_BIT: u64 = 1 << (PRECISION - 1);

    let bits = value.to_bits();
    let biased_exponent = bits >> (PRECISION - 1);
    let fraction = bits & (HIDDEN_BIT - 1);

    let is_denormal = biased_exponent == 0;
    let v = if is_denormal {
        DiyFp {
            f: fraction,
            e: MIN_EXP,
        }
    } else {
        DiyFp {
            f: fraction + HIDDEN_BIT,
            e: biased_exponent as i32 - BIAS,
        }
    };

    let lower_boundary_is_closer = fraction == 0 && biased_exponent > 1;
    let m_plus = DiyFp {
        f: 2 * v.f + 1,
        e: v.e - 1,
    };
    let m_minus = if lower_boundary_is_closer {
        DiyFp {
            f: 4 * v.f - 1,
            e: v.e - 2,
        }
    } else {
        DiyFp {
            f: 2 * v.f - 1,
            e: v.e - 1,
        }
    };

    let w_plus = DiyFp::normalize(m_plus);
    let w_minus = DiyFp::normalize_to(m_minus, w_plus.e);
    (DiyFp::normalize(v), w_minus, w_plus)
}

const ALPHA: i32 = -60;

/// A cached power of ten, c = f * 2^e ~= 10^k (`cached_power`, `json.hpp:14647-14652`)
struct CachedPower {
    f: u64,
    e: i32,
    k: i32,
}

const CACHED_POWERS_MIN_DEC_EXP: i32 = -300;
const CACHED_POWERS_DEC_STEP: i32 = 8;

const fn cached_power(f: u64, e: i32, k: i32) -> CachedPower {
    CachedPower { f, e, k }
}

/// `kCachedPowers` (`json.hpp:14716-14799`)
const CACHED_POWERS: [CachedPower; 79] = [
    cached_power(0xAB70FE17C79AC6CA, -1060, -300),
    cached_power(0xFF77B1FCBEBCDC4F, -1034, -292),
    cached_power(0xBE5691EF416BD60C, -1007, -284),
    cached_power(0x8DD01FAD907FFC3C, -980, -276),
    cached_power(0xD3515C2831559A83, -954, -268),
    cached_power(0x9D71AC8FADA6C9B5, -927, -260),
    cached_power(0xEA9C227723EE8BCB, -901, -252),
    cached_power(0xAECC49914078536D, -874, -244),
    cached_power(0x823C12795DB6CE57, -847, -236),
    cached_power(0xC21094364DFB5637, -821, -228),
    cached_power(0x9096EA6F3848984F, -794, -220),
    cached_power(0xD77485CB25823AC7, -768, -212),
    cached_power(0xA086CFCD97BF97F4, -741, -204),
    cached_power(0xEF340A98172AACE5, -715, -196),
    cached_power(0xB23867FB2A35B28E, -688, -188),
    cached_power(0x84C8D4DFD2C63F3B, -661, -180),
    cached_power(0xC5DD44271AD3CDBA, -635, -172),
    cached_power(0x936B9FCEBB25C996, -608, -164),
    cached_power(0xDBAC6C247D62A584, -582, -156),
    cached_power(0xA3AB66580D5FDAF6, -555, -148),
    cached_power(0xF3E2F893DEC3F126, -529, -140),
    cached_power(0xB5B5ADA8AAFF80B8, -502, -132),
    cached_power(0x87625F056C7C4A8B, -475, -124),
    cached_power(0xC9BCFF6034C13053, -449, -116),
    cached_power(0x964E858C91BA2655, -422, -108),
    cached_power(0xDFF9772470297EBD, -396, -100),
    cached_power(0xA6DFBD9FB8E5B88F, -369, -92),
    cached_power(0xF8A95FCF88747D94, -343, -84),
    cached_power(0xB94470938FA89BCF, -316, -76),
    cached_power(0x8A08F0F8BF0F156B, -289, -68),
    cached_power(0xCDB02555653131B6, -263, -60),
    cached_power(0x993FE2C6D07B7FAC, -236, -52),
    cached_power(0xE45C10C42A2B3B06, -210, -44),
    cached_power(0xAA242499697392D3, -183, -36),
    cached_power(0xFD87B5F28300CA0E, -157, -28),
    cached_power(0xBCE5086492111AEB, -130, -20),
    cached_power(0x8CBCCC096F5088CC, -103, -12),
    cached_power(0xD1B71758E219652C, -77, -4),
    cached_power(0x9C40000000000000, -50, 4),
    cached_power(0xE8D4A51000000000, -24, 12),
    cached_power(0xAD78EBC5AC620000, 3, 20),
    cached_power(0x813F3978F8940984, 30, 28),
    cached_power(0xC097CE7BC90715B3, 56, 36),
    cached_power(0x8F7E32CE7BEA5C70, 83, 44),
    cached_power(0xD5D238A4ABE98068, 109, 52),
    cached_power(0x9F4F2726179A2245, 136, 60),
    cached_power(0xED63A231D4C4FB27, 162, 68),
    cached_power(0xB0DE65388CC8ADA8, 189, 76),
    cached_power(0x83C7088E1AAB65DB, 216, 84),
    cached_power(0xC45D1DF942711D9A, 242, 92),
    cached_power(0x924D692CA61BE758, 269, 100),
    cached_power(0xDA01EE641A708DEA, 295, 108),
    cached_power(0xA26DA3999AEF774A, 322, 116),
    cached_power(0xF209787BB47D6B85, 348, 124),
    cached_power(0xB454E4A179DD1877, 375, 132),
    cached_power(0x865B86925B9BC5C2, 402, 140),
    cached_power(0xC83553C5C8965D3D, 428, 148),
    cached_power(0x952AB45CFA97A0B3, 455, 156),
    cached_power(0xDE469FBD99A05FE3, 481, 164),
    cached_power(0xA59BC234DB398C25, 508, 172),
    cached_power(0xF6C69A72A3989F5C, 534, 180),
    cached_power(0xB7DCBF5354E9BECE, 561, 188),
    cached_power(0x88FCF317F22241E2, 588, 196),
    cached_power(0xCC20CE9BD35C78A5, 614, 204),
    cached_power(0x98165AF37B2153DF, 641, 212),
    cached_power(0xE2A0B5DC971F303A, 667, 220),
    cached_power(0xA8D9D1535CE3B396, 694, 228),
    cached_power(0xFB9B7CD9A4A7443C, 720, 236),
    cached_power(0xBB764C4CA7A44410, 747, 244),
    cached_power(0x8BAB8EEFB6409C1A, 774, 252),
    cached_power(0xD01FEF10A657842C, 800, 260),
    cached_power(0x9B10A4E5E9913129, 827, 268),
    cached_power(0xE7109BFBA19C0C9D, 853, 276),
    cached_power(0xAC2820D9623BF429, 880, 284),
    cached_power(0x80444B5E7AA7CF85, 907, 292),
    cached_power(0xBF21E44003ACDD2D, 933, 300),
    cached_power(0x8E679C2F5E44FF8F, 960, 308),
    cached_power(0xD433179D9C8CB841, 986, 316),
    cached_power(0x9E19DB92B4E31BA9, 1013, 324),
];

/// The cached power c such that the binary exponent of w * c lies in [-60, -32] for a normalized w with exponent `e`
/// (`get_cached_power_for_binary_exponent`, `json.hpp:14661-14819`).
fn get_cached_power_for_binary_exponent(e: i32) -> &'static CachedPower {
    let f = ALPHA - e - 1;
    let k = (f * 78913) / (1 << 18) + i32::from(f > 0);
    let index =
        (-CACHED_POWERS_MIN_DEC_EXP + k + (CACHED_POWERS_DEC_STEP - 1)) / CACHED_POWERS_DEC_STEP;
    &CACHED_POWERS[index as usize]
}

/// (k, 10^(k-1)) with 10^(k-1) <= n < 10^k; (1, 1) for n = 0 (`find_largest_pow10`, `json.hpp:14825-14879`)
fn find_largest_pow10(n: u32) -> (i32, u32) {
    let mut pow10 = 1_000_000_000;
    let mut k = 10;
    while k > 1 && n < pow10 {
        pow10 /= 10;
        k -= 1;
    }
    (k, pow10)
}

/// Moves the last digit down while that brings the number closer to w and keeps it in the rounding interval
/// (`grisu2_round`, `json.hpp:14881-14918`)
fn grisu2_round(buffer: &mut [u8], dist: u64, delta: u64, mut rest: u64, ten_k: u64) {
    let last = buffer.len() - 1;
    while rest < dist
        && delta - rest >= ten_k
        && (rest + ten_k < dist || dist - rest > rest + ten_k - dist)
    {
        buffer[last] -= 1;
        rest += ten_k;
    }
}

/// Generates the digits of V = buffer * 10^decimal_exponent with M- <= V <= M+, which share an exponent in [-60, -32]
/// (`grisu2_digit_gen`, `json.hpp:14922-15156`)
fn grisu2_digit_gen(
    buffer: &mut Vec<u8>,
    decimal_exponent: &mut i32,
    m_minus: DiyFp,
    w: DiyFp,
    m_plus: DiyFp,
) {
    let mut delta = DiyFp::sub(m_plus, m_minus).f;
    let mut dist = DiyFp::sub(m_plus, w).f;

    let shift = -m_plus.e;
    let one_f = 1u64 << shift;
    let mut p1 = (m_plus.f >> shift) as u32;
    let mut p2 = m_plus.f & (one_f - 1);

    let (k, mut pow10) = find_largest_pow10(p1);
    let mut n = k;
    while n > 0 {
        let d = p1 / pow10;
        let r = p1 % pow10;
        buffer.push(b'0' + d as u8);
        p1 = r;
        n -= 1;
        let rest = (u64::from(p1) << shift) + p2;
        if rest <= delta {
            *decimal_exponent += n;
            let ten_n = u64::from(pow10) << shift;
            grisu2_round(buffer, dist, delta, rest, ten_n);
            return;
        }
        pow10 /= 10;
    }

    let mut m = 0;
    loop {
        // Unsigned arithmetic as in C++ (the algorithm keeps these products in range)
        p2 = p2.wrapping_mul(10);
        let d = p2 >> shift;
        let r = p2 & (one_f - 1);
        buffer.push(b'0' + d as u8);
        p2 = r;
        m += 1;
        delta = delta.wrapping_mul(10);
        dist = dist.wrapping_mul(10);
        if p2 <= delta {
            break;
        }
    }
    *decimal_exponent -= m;
    grisu2_round(buffer, dist, delta, p2, one_f);
}

/// The decimal digits and exponent of a finite positive double, value = digits * 10^exponent (`grisu2`,
/// `json.hpp:15163-15248`)
fn grisu2(value: f64) -> (Vec<u8>, i32) {
    let (v, m_minus, m_plus) = compute_boundaries(value);
    let cached = get_cached_power_for_binary_exponent(m_plus.e);
    let c_minus_k = DiyFp {
        f: cached.f,
        e: cached.e,
    };
    let w = DiyFp::mul(v, c_minus_k);
    let w_minus = DiyFp::mul(m_minus, c_minus_k);
    let w_plus = DiyFp::mul(m_plus, c_minus_k);
    let big_m_minus = DiyFp {
        f: w_minus.f + 1,
        e: w_minus.e,
    };
    let big_m_plus = DiyFp {
        f: w_plus.f - 1,
        e: w_plus.e,
    };
    let mut decimal_exponent = -cached.k;
    let mut digits = Vec::with_capacity(17);
    grisu2_digit_gen(
        &mut digits,
        &mut decimal_exponent,
        big_m_minus,
        w,
        big_m_plus,
    );
    (digits, decimal_exponent)
}

/// Lays out digits * 10^decimal_exponent like `%g` with nlohmann's limits (fixed notation for 10^-4 <= value < 10^15,
/// with `.0` added to integral values) (`format_buffer` and `append_exponent`, `json.hpp:15263-15384`; `kMinExp` -4 and
/// `kMaxExp` `digits10` = 15).
fn format_buffer(out: &mut String, digits: &[u8], decimal_exponent: i32) {
    const MIN_EXP: i32 = -4;
    const MAX_EXP: i32 = 15;
    let digits = std::str::from_utf8(digits).expect("ASCII digits");
    let k = digits.len() as i32;
    let n = k + decimal_exponent;

    if k <= n && n <= MAX_EXP {
        // digits[000].0
        out.push_str(digits);
        out.extend(std::iter::repeat_n('0', (n - k) as usize));
        out.push_str(".0");
    } else if 0 < n && n <= MAX_EXP {
        // dig.its
        out.push_str(&digits[..n as usize]);
        out.push('.');
        out.push_str(&digits[n as usize..]);
    } else if MIN_EXP < n && n <= 0 {
        // 0.[000]digits
        out.push_str("0.");
        out.extend(std::iter::repeat_n('0', (-n) as usize));
        out.push_str(digits);
    } else {
        // d.igitse+123
        out.push_str(&digits[..1]);
        if k > 1 {
            out.push('.');
            out.push_str(&digits[1..]);
        }
        let exponent = n - 1;
        out.push('e');
        out.push(if exponent < 0 { '-' } else { '+' });
        out.push_str(&format!("{:02}", exponent.unsigned_abs()));
    }
}

#[cfg(test)]
mod tests {
    use serde_json::json;

    use super::*;

    #[test]
    fn floats_are_written_like_nlohmann() {
        // Expected values as nlohmann::json 3.9 writes them
        let cases = [
            (0.0, "0.0"),
            (-0.0, "-0.0"),
            (1.0, "1.0"),
            (-1.0, "-1.0"),
            (99.65, "99.65"),
            (0.5, "0.5"),
            (0.001, "0.001"),
            (0.0001, "0.0001"),
            (1e-05, "1e-05"),
            (1.5e-05, "1.5e-05"),
            (123456789012345.0, "123456789012345.0"),
            (1e15, "1e+15"),
            (1.25e16, "1.25e+16"),
            (1e100, "1e+100"),
            (0.1 + 0.2, "0.30000000000000004"),
            (60.0, "60.0"),
            (1.7976931348623157e308, "1.7976931348623157e+308"),
            (5e-324, "5e-324"),
            (2.2250738585072014e-308, "2.2250738585072014e-308"),
        ];
        for (value, expected) in cases {
            assert_eq!(format_float(value), expected, "{value:e}");
        }
        assert_eq!(format_float(f64::NAN), "null");
        assert_eq!(format_float(f64::INFINITY), "null");
    }

    #[test]
    fn values_are_laid_out_like_nlohmann_dump_with_indent_2() {
        let value = json!({
            "b": [1, -2, 3.5, "x"],
            "a": {"empty object": {}, "empty array": [], "null": null, "flag": true},
        });
        assert_eq!(
            dump_json(&value),
            "{\n  \"a\": {\n    \"empty array\": [],\n    \"empty object\": {},\n    \"flag\": true,\n    \
             \"null\": null\n  },\n  \"b\": [\n    1,\n    -2,\n    3.5,\n    \"x\"\n  ]\n}"
        );
        let mut indented = String::new();
        write_json_value(&mut indented, &json!({"k": [1]}), 2);
        assert_eq!(indented, "{\n    \"k\": [\n      1\n    ]\n  }");
        assert_eq!(dump_json(&json!({})), "{}");
    }

    #[test]
    fn motif_count_objects_are_put_on_one_line() {
        let value = json!({
            "Motifs": {"1:CAG": {"count": 143, "reads": 26}},
            "other": {"count": 1},
            "float": {"count": 1.5, "reads": 2},
            "negative": {"count": -1, "reads": 2},
            "extra": {"count": 1, "reads": 2, "z": 3},
        });
        let mut text = String::new();
        write_json_value_inlining_motif_counts(&mut text, &value, 0);
        // A count that is not a whole number, a missing reads field or another field leaves the object as it is
        assert_eq!(
            text,
            "{\n  \"Motifs\": {\n    \"1:CAG\": { \"count\": 143, \"reads\": 26 }\n  },\n  \"extra\": {\n    \
             \"count\": 1,\n    \"reads\": 2,\n    \"z\": 3\n  },\n  \"float\": {\n    \"count\": 1.5,\n    \
             \"reads\": 2\n  },\n  \"negative\": {\n    \"count\": -1,\n    \"reads\": 2\n  },\n  \"other\": {\n    \
             \"count\": 1\n  }\n}"
        );
        // Without inlining, as the seeking-mode writer has them
        assert_eq!(
            dump_json(&json!({"count": 143, "reads": 26})),
            "{\n  \"count\": 143,\n  \"reads\": 26\n}"
        );
    }

    #[test]
    fn strings_are_escaped_like_nlohmann() {
        let mut out = String::new();
        write_json_string(&mut out, "a\"b\\c\u{08}\t\n\u{0c}\r\u{01}\u{1f}/é\u{7f}");
        assert_eq!(out, "\"a\\\"b\\\\c\\b\\t\\n\\f\\r\\u0001\\u001f/é\u{7f}\"");
    }
}
