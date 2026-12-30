//! The regularized incomplete beta function of htslib (a literal port of `kf_lgamma`, `kf_betai_aux` and `kf_betai`
//! from htslib's `kfunc.c`, identical in htslib 1.19.1 to 1.25). Every operation is evaluated in the C source's order,
//! without fused multiply-adds.

/// Stopping tolerance of the continued fraction (`KF_GAMMA_EPS`, `kfunc.c:99`)
const KF_GAMMA_EPS: f64 = 1e-14;
/// Floor of the Lentz terms (`KF_TINY`, `kfunc.c:100`)
const KF_TINY: f64 = 1e-290;

/// Log gamma function, AS245 2nd algorithm (`kf_lgamma`, `kfunc.c:39-52`). The constants keep the digits of the C
/// source; they parse to the same doubles.
#[allow(clippy::excessive_precision)]
pub fn kf_lgamma(z: f64) -> f64 {
    let mut x = 0.0;
    x += 0.1659470187408462e-06 / (z + 7.0);
    x += 0.9934937113930748e-05 / (z + 6.0);
    x -= 0.1385710331296526 / (z + 5.0);
    x += 12.50734324009056 / (z + 4.0);
    x -= 176.6150291498386 / (z + 3.0);
    x += 771.3234287757674 / (z + 2.0);
    x -= 1259.139216722289 / (z + 1.0);
    x += 676.5203681218835 / z;
    x += 0.9999999999995183;
    x.ln() - 5.58106146679532777 - z + (z - 0.5) * (z + 6.5).ln()
}

/// The continued fraction of the incomplete beta function, by the modified Lentz algorithm (`kf_betai_aux`,
/// `kfunc.c:152-175`).
fn kf_betai_aux(a: f64, b: f64, x: f64) -> f64 {
    if x == 0.0 {
        return 0.0;
    }
    if x == 1.0 {
        return 1.0;
    }
    let mut f = 1.0;
    let mut c = f;
    let mut d = 0.0;
    for j in 1..200 {
        let m = j >> 1;
        let m_f = f64::from(m);
        let two_m = f64::from(2 * m);
        let aa = if j & 1 != 0 {
            -(a + m_f) * (a + b + m_f) * x / ((a + two_m) * (a + two_m + 1.0))
        } else {
            m_f * (b - m_f) * x / ((a + two_m - 1.0) * (a + two_m))
        };
        d = 1.0 + aa * d;
        if d < KF_TINY {
            d = KF_TINY;
        }
        c = 1.0 + aa / c;
        if c < KF_TINY {
            c = KF_TINY;
        }
        d = 1.0 / d;
        let delta = c * d;
        f *= delta;
        if (delta - 1.0).abs() < KF_GAMMA_EPS {
            break;
        }
    }
    (kf_lgamma(a + b) - kf_lgamma(a) - kf_lgamma(b) + a * x.ln() + b * (1.0 - x).ln()).exp() / a / f
}

/// The regularized incomplete beta function I_x(a, b) (`kf_betai`, `kfunc.c:176-179`).
pub fn kf_betai(a: f64, b: f64, x: f64) -> f64 {
    if x < (a + 1.0) / (a + b + 2.0) {
        kf_betai_aux(a, b, x)
    } else {
        1.0 - kf_betai_aux(b, a, 1.0 - x)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn lgamma_of_small_integers_is_close_to_log_factorial() {
        let mut log_factorial = 0.0f64;
        for n in 1..20 {
            assert!((kf_lgamma(f64::from(n)) - log_factorial).abs() < 1e-10);
            log_factorial += f64::from(n).ln();
        }
    }

    #[test]
    fn betai_is_the_binomial_cumulative_probability() {
        // P(X <= 2) for Binomial(10, 0.5) = (1 + 10 + 45) / 1024
        assert!((kf_betai(8.0, 3.0, 0.5) - 56.0 / 1024.0).abs() < 1e-14);
        // I_0.5(a, a) = 0.5
        assert!((kf_betai(7.0, 7.0, 0.5) - 0.5).abs() < 1e-14);
        assert_eq!(0.0, kf_betai(2.0, 3.0, 0.0));
        assert_eq!(1.0, kf_betai(2.0, 3.0, 1.0));
    }
}
