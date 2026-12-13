//! Format an `f64` exactly like CPython's `repr()`/`str()`.
//!
//! ## Why this exists
//! The whole point of the rewrite is that its text output diffs *byte-for-byte*
//! against the original Python tool. Python and Rust both print the shortest
//! decimal that round-trips to the same 64-bit float, but they format the
//! *result* differently: Python writes `1e+16` and `3.6e-12`, Rust's `{}` would
//! write `10000000000000000` and `0.0000000000036`. To match Python's files we
//! reproduce CPython's `float_repr` formatting rules here.
//!
//! ## The IEEE-754 background (systems context)
//! An `f64` is 64 bits: 1 sign, 11 exponent, 52 fraction. Most decimals (0.1,
//! p-values, …) are not representable exactly, so the "value" is really the
//! nearest binary fraction. Both languages use the Grisu/Ryū shortest-repr
//! algorithm to pick the digits; we only reimplement the *placement of the
//! decimal point and exponent*, reusing Rust's `{:e}` for the digit generation.

/// Return the CPython `repr()` string for `x`.
pub fn repr(x: f64) -> String {
    // Special cases first — these have fixed spellings in CPython. Note `0.0`
    // and `-0.0` are DISTINCT bit patterns (the sign bit differs) that compare
    // equal with `==`, so we test the sign bit explicitly with `is_sign_negative`.
    if x == 0.0 {
        return if x.is_sign_negative() { "-0.0" } else { "0.0" }.to_string();
    }
    if x.is_nan() {
        return "nan".to_string();
    }
    if x.is_infinite() {
        return if x < 0.0 { "-inf" } else { "inf" }.to_string();
    }

    let neg = x < 0.0;
    // Let Rust generate the shortest round-tripping digits for us via `{:e}`
    // (scientific), then re-place the point. Example outputs: "3.637...e-12",
    // "1e2". We work on the absolute value and re-attach the sign at the end.
    let sci = format!("{:e}", x.abs());
    // `split_once('e')` splits into (mantissa, exponent) exactly once. The
    // `.unwrap()` is safe: `{:e}` ALWAYS contains one 'e'. (Outside tests we
    // avoid unwrap, but an invariant guaranteed by the formatter is fine here.)
    let (mant, exp_str) = sci.split_once('e').unwrap();
    let exp: i32 = exp_str.parse().unwrap();
    // Collapse the mantissa's significant digits into one string, dropping the
    // point: "3.6378" -> "36378". `.collect()` builds a `String` from the
    // filtered `char` iterator (turbofish/annotation tells it which container).
    let digits: String = mant.chars().filter(|&c| c != '.').collect();
    let ndig = digits.len() as i32;

    // CPython chooses among three layouts based on the decimal exponent.
    let out = if !(-4..16).contains(&exp) {
        // Scientific notation: one leading digit, signed >=2-digit exponent.
        let mut m = String::new();
        m.push(digits.as_bytes()[0] as char);
        if ndig > 1 {
            m.push('.');
            m.push_str(&digits[1..]);
        }
        let sign = if exp >= 0 { '+' } else { '-' };
        format!("{}e{}{:02}", m, sign, exp.abs())
    } else if exp < 0 {
        // 0.000ddd — (-exp-1) leading zeros after the point.
        let zeros = (-exp - 1) as usize;
        format!("0.{}{}", "0".repeat(zeros), digits)
    } else {
        // Fixed notation with exp+1 integer digits.
        let intlen = (exp + 1) as usize;
        if (ndig as usize) <= intlen {
            let mut d = digits.clone();
            d.push_str(&"0".repeat(intlen - ndig as usize));
            format!("{}.0", d)
        } else {
            let (ip, fp) = digits.split_at(intlen);
            format!("{}.{}", ip, fp)
        }
    };

    if neg { format!("-{}", out) } else { out }
}

#[cfg(test)]
mod tests {
    use super::repr;

    #[test]
    fn matches_python_repr() {
        // (value, CPython repr) pairs.
        assert_eq!(repr(100.0), "100.0");
        assert_eq!(repr(62.7092), "62.7092");
        assert_eq!(repr(0.001), "0.001");
        assert_eq!(repr(0.0001), "0.0001");
        assert_eq!(repr(202.63176504506856), "202.63176504506856");
        assert_eq!(repr(30.29865674711498), "30.29865674711498");
        assert_eq!(repr(3.637978807091713e-12), "3.637978807091713e-12");
        assert_eq!(repr(1e16), "1e+16");
        assert_eq!(repr(1.5e16), "1.5e+16");
        assert_eq!(repr(0.0), "0.0");
    }
}
