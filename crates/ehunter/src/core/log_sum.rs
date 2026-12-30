//! Sums of numbers stored as logarithms (port of `core/LogSum.hh`).

/// log(1 + x), computed with `ln_1p` when |x| < 0.01 and as `ln(1 + x)` otherwise (`core/LogSum.hh:27-41`).
pub fn log1p_switch(x: f64) -> f64 {
    const SMALL_X_THRESHOLD: f64 = 0.01;
    if x.abs() < SMALL_X_THRESHOLD {
        x.ln_1p()
    } else {
        (1.0 + x).ln()
    }
}

/// log(exp(x1) + exp(x2)), computed as max + log1p_switch(exp(min - max)) (`core/LogSum.hh:43-48`).
pub fn get_log_sum(x1: f64, x2: f64) -> f64 {
    let (larger, smaller) = if x1 < x2 { (x2, x1) } else { (x1, x2) };
    larger + log1p_switch((smaller - larger).exp())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn log1p_switch_uses_the_accurate_form_for_small_arguments() {
        assert_eq!(log1p_switch(1e-10), 1e-10f64.ln_1p());
        assert_eq!(log1p_switch(0.5), 1.5f64.ln());
        assert_eq!(log1p_switch(-0.01), 0.99f64.ln());
    }

    #[test]
    fn log_sums_match_direct_computation() {
        let expected = (2f64.exp() + 3f64.exp()).ln();
        assert!((get_log_sum(2.0, 3.0) - expected).abs() < 1e-12);
        assert_eq!(get_log_sum(2.0, 3.0), get_log_sum(3.0, 2.0));
        assert_eq!(get_log_sum(f64::NEG_INFINITY, -1.0), -1.0);
    }
}
