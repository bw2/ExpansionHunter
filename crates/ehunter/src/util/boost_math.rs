// This file ports code from Boost.Math 1.88. The ported Boost headers carry these copyright notices:
//
// special_functions/gamma.hpp:
//   Copyright John Maddock 2006-7, 2013-20.
//   Copyright Paul A. Bristow 2007, 2013-14.
//   Copyright Nikhar Agrawal 2013-14
//   Copyright Christopher Kormanyos 2013-14, 2020, 2024
//   Copyright Matt Borland 2024.
// special_functions/detail/lgamma_small.hpp, special_functions/erf.hpp:
//   (C) Copyright John Maddock 2006.
//   (C) Copyright Matt Borland 2024.
// special_functions/detail/igamma_large.hpp:
//   Copyright John Maddock 2006.
//   Copyright Matt Borland 2024.
// special_functions/lanczos.hpp:
//   (C) Copyright John Maddock 2006.
// special_functions/detail/unchecked_factorial.hpp:
//   Copyright John Maddock 2006.
// special_functions/log1p.hpp, tools/series.hpp:
//   (C) Copyright John Maddock 2005-2006.
// tools/fraction.hpp:
//   (C) Copyright John Maddock 2005-2006.
//   (C) Copyright Matt Borland 2024.
// tools/precision.hpp:
//   Copyright John Maddock 2005-2006.
// tools/detail/polynomial_horner3_*.hpp, tools/detail/rational_horner3_*.hpp:
//   (C) Copyright John Maddock 2007.
// distributions/poisson.hpp:
//   Copyright John Maddock 2006.
//   Copyright Paul A. Bristow 2007.
//   Copyright Matt Borland 2024.
//
// Use, modification and distribution are subject to the Boost Software License, Version 1.0. (See accompanying file
// BOOST_LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

//! Ports of the Boost.Math functions that the genotyping code calls and that the platform libm does not provide
//! bit for bit: `boost::math::lgamma`, the Poisson probability mass function (`pdf(poisson_distribution, k)`,
//! which Boost computes through `gamma_p_derivative`) and `boost::math::gamma_p` (motif composition's Poisson upper
//! tail).
//!
//! These are literal ports of Boost 1.88 (`special_functions/gamma.hpp`, `detail/lgamma_small.hpp`, `lanczos.hpp`,
//! `log1p.hpp`, `erf.hpp`, `detail/igamma_large.hpp`, `tools/series.hpp`, `tools/fraction.hpp`,
//! `distributions/poisson.hpp`) as the oracle instantiates them on macOS arm64: Boost evaluates `double`
//! arguments as `long double`, which has a 53-bit mantissa there, so the double-precision code paths apply
//! (`lanczos13m53`, the 64-bit-tag `lgamma_small_imp` coefficients rounded to double), and polynomials and rationals
//! are evaluated in Boost's second-order Horner order (`BOOST_MATH_POLY_METHOD` / `BOOST_MATH_RATIONAL_METHOD` 3).
//! An x86-64 Linux build of the C++ evaluates the same functions in 80-bit long double with `lanczos17m64`, so it can
//! differ from this port (and from the macOS oracle) in the last bits.
//!
//! Only the argument ranges ExpansionHunter uses are ported: `lgamma` for z > 0, the Poisson pdf for k >= 0 and
//! `gamma_p` for an integer a >= 1 and x > 0.
//! `boost::math::log1p` is not ported: Boost forwards it to the libm `log1p` (`f64::ln_1p`) on this platform.
#![allow(clippy::excessive_precision)]

use std::f64::consts::E;

/// `tools::epsilon<double>()`
const EPSILON: f64 = f64::EPSILON;
/// `tools::root_epsilon<double>()` (`tools/precision.hpp:276-279`)
const ROOT_EPSILON: f64 = 0.1490116119384765625e-7;
/// `tools::log_max_value<double>()` and `log_min_value<double>()` (`tools/precision.hpp:95-104`)
const LOG_MAX_VALUE: f64 = 709.0;
const LOG_MIN_VALUE: f64 = -708.0;
/// `constants::euler<double>()`
const EULER: f64 = 0.577215664901532860606512090082402431;
/// `lanczos13m53::g()` (`lanczos.hpp:690`)
const LANCZOS_G: f64 = 6.024680040776729583740234375;

/// `lanczos13m53` numerator of `lanczos_sum` (`lanczos.hpp:562-576`)
const LANCZOS_SUM_NUM: [f64; 13] = [
    23531376880.41075968857200767445163675473,
    42919803642.64909876895789904700198885093,
    35711959237.35566804944018545154716670596,
    17921034426.03720969991975575445893111267,
    6039542586.35202800506429164430729792107,
    1439720407.311721673663223072794912393972,
    248874557.8620541565114603864132294232163,
    31426415.58540019438061423162831820536287,
    2876370.628935372441225409051620849613599,
    186056.2653952234950402949897160456992822,
    8071.672002365816210638002902272250613822,
    210.8242777515793458725097339207133627117,
    2.506628274631000270164908177133837338626,
];

/// `lanczos13m53` numerator of `lanczos_sum_expG_scaled` (`lanczos.hpp:600-614`)
const LANCZOS_SUM_EXPG_SCALED_NUM: [f64; 13] = [
    56906521.91347156388090791033559122686859,
    103794043.1163445451906271053616070238554,
    86363131.28813859145546927288977868422342,
    43338889.32467613834773723740590533316085,
    14605578.08768506808414169982791359218571,
    3481712.15498064590882071018964774556468,
    601859.6171681098786670226533699352302507,
    75999.29304014542649875303443598909137092,
    6955.999602515376140356310115515198987526,
    449.9445569063168119446858607650988409623,
    19.51992788247617482847860966235652136208,
    0.5098416655656676188125178644804694509993,
    0.006061842346248906525783753964555936883222,
];

/// `lanczos13m53` denominator shared by both sums (`lanczos.hpp:577-591`)
const LANCZOS_DENOM: [f64; 13] = [
    0.0,
    39916800.0,
    120543840.0,
    150917976.0,
    105258076.0,
    45995730.0,
    13339535.0,
    2637558.0,
    357423.0,
    32670.0,
    1925.0,
    66.0,
    1.0,
];

/// `unchecked_factorial<long double>(i)` for i < 100 (`detail/unchecked_factorial.hpp:645-748`). Boost's table goes up
/// to 170, but `gamma_imp` reads it only up to 98 and the larger entries make no difference in `gamma_p`.
const FACTORIALS: [f64; 100] = [
    1.0,
    1.0,
    2.0,
    6.0,
    24.0,
    120.0,
    720.0,
    5040.0,
    40320.0,
    362880.0,
    3628800.0,
    39916800.0,
    479001600.0,
    6227020800.0,
    87178291200.0,
    1307674368000.0,
    20922789888000.0,
    355687428096000.0,
    6402373705728000.0,
    121645100408832000.0,
    0.243290200817664e19,
    0.5109094217170944e20,
    0.112400072777760768e22,
    0.2585201673888497664e23,
    0.62044840173323943936e24,
    0.15511210043330985984e26,
    0.403291461126605635584e27,
    0.10888869450418352160768e29,
    0.304888344611713860501504e30,
    0.8841761993739701954543616e31,
    0.26525285981219105863630848e33,
    0.822283865417792281772556288e34,
    0.26313083693369353016721801216e36,
    0.868331761881188649551819440128e37,
    0.29523279903960414084761860964352e39,
    0.103331479663861449296666513375232e41,
    0.3719933267899012174679994481508352e42,
    0.137637530912263450463159795815809024e44,
    0.5230226174666011117600072241000742912e45,
    0.203978820811974433586402817399028973568e47,
    0.815915283247897734345611269596115894272e48,
    0.3345252661316380710817006205344075166515e50,
    0.1405006117752879898543142606244511569936e52,
    0.6041526306337383563735513206851399750726e53,
    0.265827157478844876804362581101461589032e55,
    0.1196222208654801945619631614956577150644e57,
    0.5502622159812088949850305428800254892962e58,
    0.2586232415111681806429643551536119799692e60,
    0.1241391559253607267086228904737337503852e62,
    0.6082818640342675608722521633212953768876e63,
    0.3041409320171337804361260816606476884438e65,
    0.1551118753287382280224243016469303211063e67,
    0.8065817517094387857166063685640376697529e68,
    0.427488328406002556429801375338939964969e70,
    0.2308436973392413804720927426830275810833e72,
    0.1269640335365827592596510084756651695958e74,
    0.7109985878048634518540456474637249497365e75,
    0.4052691950487721675568060190543232213498e77,
    0.2350561331282878571829474910515074683829e79,
    0.1386831185456898357379390197203894063459e81,
    0.8320987112741390144276341183223364380754e82,
    0.507580213877224798800856812176625227226e84,
    0.3146997326038793752565312235495076408801e86,
    0.1982608315404440064116146708361898137545e88,
    0.1268869321858841641034333893351614808029e90,
    0.8247650592082470666723170306785496252186e91,
    0.5443449390774430640037292402478427526443e93,
    0.3647111091818868528824985909660546442717e95,
    0.2480035542436830599600990418569171581047e97,
    0.1711224524281413113724683388812728390923e99,
    0.1197857166996989179607278372168909873646e101,
    0.8504785885678623175211676442399260102886e102,
    0.6123445837688608686152407038527467274078e104,
    0.4470115461512684340891257138125051110077e106,
    0.3307885441519386412259530282212537821457e108,
    0.2480914081139539809194647711659403366093e110,
    0.188549470166605025498793226086114655823e112,
    0.1451830920282858696340707840863082849837e114,
    0.1132428117820629783145752115873204622873e116,
    0.8946182130782975286851441715398316520698e117,
    0.7156945704626380229481153372318653216558e119,
    0.5797126020747367985879734231578109105412e121,
    0.4753643337012841748421382069894049466438e123,
    0.3945523969720658651189747118012061057144e125,
    0.3314240134565353266999387579130131288001e127,
    0.2817104114380550276949479442260611594801e129,
    0.2422709538367273238176552320344125971528e131,
    0.210775729837952771721360051869938959523e133,
    0.1854826422573984391147968456455462843802e135,
    0.1650795516090846108121691926245361930984e137,
    0.1485715964481761497309522733620825737886e139,
    0.1352001527678402962551665687594951421476e141,
    0.1243841405464130725547532432587355307758e143,
    0.1156772507081641574759205162306240436215e145,
    0.1087366156656743080273652852567866010042e147,
    0.103299784882390592625997020993947270954e149,
    0.9916779348709496892095714015418938011582e150,
    0.9619275968248211985332842594956369871234e152,
    0.942689044888324774562618574305724247381e154,
    0.9332621544394415268169923885626670049072e156,
];

/// Horner's rule in `x2` over the given coefficients, highest power first (one of the two accumulators of Boost's
/// second-order Horner scheme, `tools/detail/polynomial_horner3_*.hpp` and `rational_horner3_*.hpp`). Each step
/// rounds the product and the sum separately.
fn horner(mut coefficients: impl Iterator<Item = f64>, x2: f64) -> f64 {
    let mut result = coefficients.next().expect("at least one coefficient");
    for coefficient in coefficients {
        result *= x2;
        result += coefficient;
    }
    result
}

/// `a[first], a[first + 2], …` from the highest index down
fn every_other_descending(a: &[f64], first: usize) -> impl Iterator<Item = f64> + '_ {
    a[first..].iter().step_by(2).rev().copied()
}

/// `a[first], a[first + 2], …` from the lowest index up
fn every_other_ascending(a: &[f64], first: usize) -> impl Iterator<Item = f64> + '_ {
    a[first..].iter().step_by(2).copied()
}

/// `tools::evaluate_polynomial` for a fixed-size coefficient array of 1 to 20 entries (`BOOST_MATH_POLY_METHOD` 3,
/// `tools/detail/polynomial_horner3_20.hpp`): from 5 entries, even and odd coefficients are summed separately in powers
/// of x², and the odd sum is multiplied by x at the end.
fn evaluate_polynomial(a: &[f64], x: f64) -> f64 {
    debug_assert!((1..=20).contains(&a.len()));
    // Up to 4 coefficients, plain Horner (`tools/detail/polynomial_horner3_4.hpp` and below)
    if a.len() <= 4 {
        return horner(a.iter().rev().copied(), x);
    }
    let x2 = x * x;
    horner(every_other_descending(a, 0), x2) + horner(every_other_descending(a, 1), x2) * x
}

/// `tools::evaluate_rational` for fixed-size arrays of 5 to 20 entries (`BOOST_MATH_RATIONAL_METHOD` 3,
/// `tools/detail/rational_horner3_20.hpp`). For |x| > 1 the coefficients are taken in reverse, in powers of 1/x.
fn evaluate_rational(num: &[f64], denom: &[f64], x: f64) -> f64 {
    debug_assert!(num.len() == denom.len() && (5..=20).contains(&num.len()));
    if (-1.0..=1.0).contains(&x) {
        evaluate_polynomial(num, x) / evaluate_polynomial(denom, x)
    } else {
        let z = 1.0 / x;
        let z2 = 1.0 / (x * x);
        // In powers of z, the constant term is the last coefficient; the accumulator holding it is not scaled by z
        let constant_parity = (num.len() - 1) % 2;
        let numerator = horner(every_other_ascending(num, constant_parity), z2)
            + horner(every_other_ascending(num, 1 - constant_parity), z2) * z;
        let denominator = horner(every_other_ascending(denom, constant_parity), z2)
            + horner(every_other_ascending(denom, 1 - constant_parity), z2) * z;
        numerator / denominator
    }
}

/// `lanczos13m53::lanczos_sum` (`lanczos.hpp:558-594`)
fn lanczos_sum(z: f64) -> f64 {
    evaluate_rational(&LANCZOS_SUM_NUM, &LANCZOS_DENOM, z)
}

/// `lanczos13m53::lanczos_sum_expG_scaled` (`lanczos.hpp:596-632`)
fn lanczos_sum_expg_scaled(z: f64) -> f64 {
    evaluate_rational(&LANCZOS_SUM_EXPG_SCALED_NUM, &LANCZOS_DENOM, z)
}

/// log(1 + x) - x (`boost::math::log1pmx`, `log1p.hpp:436-468`), for |x| < 1 with the default policy (series
/// epsilon 2^-52, at most 1,000,000 terms).
fn log1pmx(x: f64) -> f64 {
    let a = x.abs();
    // T(0.95f): the float literal, 0.949999988079071044921875
    if a > f64::from(0.95f32) {
        return (1.0 + x).ln() - x;
    }
    if a < EPSILON {
        return -x * x / 2.0;
    }
    // log1p_series: the k-th term is (-1)^(k-1) x^k / k; the first term (x, that is -1 times the multiplier) is
    // skipped
    let multiplier = -x;
    let mut product = -multiplier;
    let mut k: i32 = 1;
    sum_series(|| {
        product *= multiplier;
        k += 1;
        product / f64::from(k)
    })
}

/// `lgamma_small_imp` with the 64-bit tag, which Boost uses for doubles (`detail/lgamma_small.hpp:43-221`)
fn lgamma_small_imp(mut z: f64, mut zm1: f64, mut zm2: f64) -> f64 {
    let mut result = 0.0;
    if z < EPSILON {
        result = -z.ln();
    } else if zm1 == 0.0 || zm2 == 0.0 {
        // lgamma(1) = lgamma(2) = 0
    } else if z > 2.0 {
        // Argument reduction to [2, 3)
        if z >= 3.0 {
            loop {
                z -= 1.0;
                result += z.ln();
                // z stays finite, so this is the C++ do-while condition z >= 3 negated
                if z < 3.0 {
                    break;
                }
            }
            zm2 = z - 2.0;
        }
        const P: [f64; 7] = [
            -0.180355685678449379109e-1,
            0.25126649619989678683e-1,
            0.494103151567532234274e-1,
            0.172491608709613993966e-1,
            -0.259453563205438108893e-3,
            -0.541009869215204396339e-3,
            -0.324588649825948492091e-4,
        ];
        const Q: [f64; 8] = [
            0.1e1,
            0.196202987197795200688e1,
            0.148019669424231326694e1,
            0.541391432071720958364e0,
            0.988504251128010129477e-1,
            0.82130967464889339326e-2,
            0.224936291922115757597e-3,
            -0.223352763208617092964e-6,
        ];
        const Y: f64 = 0.158963680267333984375e0;
        let r = zm2 * (z + 1.0);
        let mut big_r = evaluate_polynomial(&P, zm2);
        big_r /= evaluate_polynomial(&Q, zm2);
        result += r * Y + r * big_r;
    } else {
        // Shift z < 1 to [1, 2]
        if z < 1.0 {
            result += -z.ln();
            zm2 = zm1;
            zm1 = z;
            z += 1.0;
        }
        if z <= 1.5 {
            const Y: f64 = 0.52815341949462890625;
            const P: [f64; 7] = [
                0.490622454069039543534e-1,
                -0.969117530159521214579e-1,
                -0.414983358359495381969e0,
                -0.406567124211938417342e0,
                -0.158413586390692192217e0,
                -0.240149820648571559892e-1,
                -0.100346687696279557415e-2,
            ];
            const Q: [f64; 7] = [
                0.1e1,
                0.302349829846463038743e1,
                0.348739585360723852576e1,
                0.191415588274426679201e1,
                0.507137738614363510846e0,
                0.577039722690451849648e-1,
                0.195768102601107189171e-2,
            ];
            let r = evaluate_polynomial(&P, zm1) / evaluate_polynomial(&Q, zm1);
            let prefix = zm1 * zm2;
            result += prefix * Y + prefix * r;
        } else {
            const Y: f64 = 0.452017307281494140625;
            const P: [f64; 6] = [
                -0.292329721830270012337e-1,
                0.144216267757192309184e0,
                -0.142440390738631274135e0,
                0.542809694055053558157e-1,
                -0.850535976868336437746e-2,
                0.431171342679297331241e-3,
            ];
            const Q: [f64; 7] = [
                0.1e1,
                -0.150169356054485044494e1,
                0.846973248876495016101e0,
                -0.220095151814995745555e0,
                0.25582797155975869989e-1,
                -0.100666795539143372762e-2,
                -0.827193521891290553639e-6,
            ];
            let r = zm2 * zm1;
            let big_r = evaluate_polynomial(&P, -zm2) / evaluate_polynomial(&Q, -zm2);
            result += r * Y + r * big_r;
        }
    }
    result
}

/// tgamma(z) for 15 <= z < 100, where the result cannot overflow (`gamma_imp_final`, `gamma.hpp:113-191`)
fn gamma_imp(z: f64) -> f64 {
    debug_assert!((15.0..100.0).contains(&z));
    let mut result = 1.0;
    if z.floor() == z {
        result *= FACTORIALS[z as usize - 1];
    } else {
        result *= lanczos_sum(z);
        let zgh = z + LANCZOS_G - 0.5;
        result *= zgh.powf(z - 0.5) / zgh.exp();
    }
    result
}

/// `boost::math::lgamma(z)` for z > 0 (`lgamma_imp_final`, `gamma.hpp:235-297`).
///
/// # Panics
/// If z is not positive. Boost's reflection formula for negative z and its pole errors are not ported, since every
/// caller passes z >= 1.
pub fn lgamma(z: f64) -> f64 {
    assert!(
        z > 0.0,
        "lgamma is ported only for positive arguments, got {z}"
    );
    if z < ROOT_EPSILON {
        if 4.0 * z.abs() < EPSILON {
            -z.abs().ln()
        } else {
            (1.0 / z - EULER).abs().ln()
        }
    } else if z < 15.0 {
        lgamma_small_imp(z, z - 1.0, z - 2.0)
    } else if z < 100.0 {
        // Taking the log of tgamma reduces the error; no danger of overflow here
        gamma_imp(z).ln()
    } else {
        let zgh = z + LANCZOS_G - 0.5;
        let mut result = zgh.ln() - 1.0;
        result *= z - 0.5;
        // Only add the Lanczos sum part if it is needed
        if result * EPSILON < 20.0 {
            result += lanczos_sum_expg_scaled(z).ln();
        }
        result
    }
}

/// z^a e^-z / tgamma(a) for a >= 1 (`regularised_gamma_prefix`, `gamma.hpp:961-1045`). Boost's separate branch for
/// a < 1 is not ported: the Poisson pdf always has a >= 2.
fn regularised_gamma_prefix(a: f64, z: f64) -> f64 {
    debug_assert!(a >= 1.0);
    if z >= f64::MAX {
        return 0.0;
    }
    let agh = a + LANCZOS_G - 0.5;
    let d = ((z - a) - LANCZOS_G + 0.5) / agh;
    let mut prefix;
    if (d * d * a).abs() <= 100.0 && a > 150.0 {
        // Special case for large a and a ~ z
        prefix = a * log1pmx(d) + z * (0.5 - LANCZOS_G) / agh;
        prefix = prefix.exp();
    } else {
        // General case: direct computation is most accurate, with fallbacks against overflow and underflow
        let alz = a * (z / agh).ln();
        let amz = a - z;
        // std::min / std::max
        let smaller = if amz < alz { amz } else { alz };
        let larger = if alz < amz { amz } else { alz };
        if smaller <= LOG_MIN_VALUE || larger >= LOG_MAX_VALUE {
            let amza = amz / a;
            if smaller / 2.0 > LOG_MIN_VALUE && larger / 2.0 < LOG_MAX_VALUE {
                // Compute the square root of the result and square it
                let sq = (z / agh).powf(a / 2.0) * (amz / 2.0).exp();
                prefix = sq * sq;
            } else if smaller / 4.0 > LOG_MIN_VALUE && larger / 4.0 < LOG_MAX_VALUE && z > a {
                // Compute the 4th root of the result and square it twice
                let sq = (z / agh).powf(a / 4.0) * (amz / 4.0).exp();
                prefix = sq * sq;
                prefix *= prefix;
            } else if amza > LOG_MIN_VALUE && amza < LOG_MAX_VALUE {
                prefix = ((z * amza.exp()) / agh).powf(a);
            } else {
                prefix = (alz + amz).exp();
            }
        } else {
            prefix = (z / agh).powf(a) * amz.exp();
        }
    }
    prefix *= (agh / E).sqrt() / lanczos_sum_expg_scaled(a);
    prefix
}

/// `boost::math::gamma_p_derivative(a, x)` for a >= 2 and x > 0 (`gamma_p_derivative_imp`, `gamma.hpp:2093-2143`).
/// Its overflow check for x < 1 cannot fire for a >= 2 (the result divided by x is at most 1) and is not ported.
fn gamma_p_derivative(a: f64, x: f64) -> f64 {
    debug_assert!(a >= 2.0 && x > 0.0);
    let mut f1 = regularised_gamma_prefix(a, x);
    if f1 == 0.0 {
        // Underflow in the calculation: use logs instead
        f1 = a * x.ln() - x - lgamma(a) - x.ln();
        f1 = f1.exp();
    } else {
        f1 /= x;
    }
    f1
}

/// The default policy's limit on series terms (`BOOST_MATH_MAX_SERIES_ITERATION_POLICY`)
const MAX_SERIES_ITERATIONS: u64 = 1_000_000;

/// `tools::sum_series(func, epsilon, max_terms, 0)` (`tools/series.hpp:24-49`): adds terms until one is no larger than
/// epsilon times the sum, or [`MAX_SERIES_ITERATIONS`] terms were added. Boost then raises an evaluation error if the
/// limit was reached; the series summed here converge long before it for every argument they are ported for, so that
/// check is not ported.
fn sum_series(mut next_term: impl FnMut() -> f64) -> f64 {
    let mut result = 0.0;
    for _ in 0..MAX_SERIES_ITERATIONS {
        let term = next_term();
        result += term;
        // C++ `while ((abs(factor * result) < abs(next_term)) && --counter)`; false for a NaN term
        let is_term_significant = (EPSILON * result).abs() < term.abs();
        if !is_term_significant {
            break;
        }
    }
    result
}

/// `lower_gamma_series(a, z, pol, 0)` (`gamma.hpp:383-414`): the series that, times z^a e^-z / a, gives the lower
/// incomplete gamma integral.
fn lower_gamma_series(mut a: f64, z: f64) -> f64 {
    let mut result = 1.0;
    sum_series(|| {
        let term = result;
        a += 1.0;
        result *= z / a;
        term
    })
}

/// `upper_gamma_fraction(a, z, epsilon)` (`gamma.hpp:351-381`): the continued fraction of the upper incomplete gamma
/// integral, evaluated by `tools::continued_fraction_a` (modified Lentz, `tools/fraction.hpp:238-287`, with no term
/// limit).
fn upper_gamma_fraction(a: f64, z: f64) -> f64 {
    // upper_incomplete_gamma_fract: the terms (k (a - k), z - a + 1 + 2k) for k = 1, 2, ...
    let mut fraction_z = z - a + 1.0;
    let mut k: i32 = 0;
    let mut next_term = || {
        k += 1;
        fraction_z += 2.0;
        (f64::from(k) * (a - f64::from(k)), fraction_z)
    };
    // continued_fraction_a_impl
    let tiny = 16.0 * f64::MIN_POSITIVE;
    let (a0, b0) = next_term();
    let mut f = b0;
    if f == 0.0 {
        f = tiny;
    }
    let mut c = f;
    let mut d = 0.0;
    loop {
        let (term_a, term_b) = next_term();
        d = term_b + term_a * d;
        if d == 0.0 {
            d = tiny;
        }
        c = term_b + term_a / c;
        if c == 0.0 {
            c = tiny;
        }
        d = 1.0 / d;
        let delta = c * d;
        f *= delta;
        // C++ `while ((abs(delta - one) > terminator) && --counter)`; the counter starts at the largest integer
        let has_converged =
            (delta - 1.0).abs().partial_cmp(&EPSILON) != Some(std::cmp::Ordering::Greater);
        if has_converged {
            break;
        }
    }
    1.0 / (z - a + 1.0 + a0 / f)
}

/// Q(a, x) for an integer a, as a finite sum (`finite_gamma_q`, `gamma.hpp:1157-1183`, without the derivative)
fn finite_gamma_q(a: f64, x: f64) -> f64 {
    let e = (-x).exp();
    let mut sum = e;
    if sum != 0.0 {
        let mut term = sum;
        let mut n: u32 = 1;
        while f64::from(n) < a {
            term /= f64::from(n);
            term *= x;
            sum += term;
            n += 1;
        }
    }
    sum
}

/// The asymptotic series of the upper incomplete gamma function for large x (`incomplete_tgamma_large_x`,
/// `gamma.hpp:1236-1263`)
fn incomplete_tgamma_large_x(a: f64, x: f64) -> f64 {
    let mut a_poch = a - 1.0;
    let mut term = 1.0;
    sum_series(|| {
        let result = term;
        term *= a_poch / x;
        a_poch -= 1.0;
        result
    })
}

/// x * 2^exponent, exact while the result stays normal (`ldexp`)
fn times_power_of_two(x: f64, exponent: i32) -> f64 {
    x * 2f64.powi(exponent)
}

/// e^(-z²) / z for 1.5 <= z < 28, with z² split into an exactly squared high part and the rest (`erf.hpp:358-366`,
/// and the same at `:393-401, 430-438`)
fn exp_minus_z_squared_over_z(z: f64) -> f64 {
    // frexp: z = mantissa * 2^exponent with the mantissa in [0.5, 1); z is normal here
    let exponent = ((z.to_bits() >> 52) & 0x7ff) as i32 - 1022;
    let mantissa = times_power_of_two(z, -exponent);
    let hi = times_power_of_two(times_power_of_two(mantissa, 26).floor(), exponent - 26);
    let lo = z - hi;
    let sq = z * z;
    let err_sqr = ((hi * hi - sq) + 2.0 * hi * lo) + lo * lo;
    (-sq).exp() * (-err_sqr).exp() / z
}

/// `boost::math::erfc(z)` for z >= 0: `erf_imp(z, true, pol, integral_constant<int, 53>)` (`erf.hpp:204-456`), which
/// Boost uses for doubles (and for long doubles with a 53-bit mantissa).
fn erfc(z: f64) -> f64 {
    debug_assert!(z >= 0.0);
    let mut invert = true;
    let result;
    if z < 0.5 {
        // erf(z)
        if z < 1e-10 {
            if z == 0.0 {
                result = 0.0;
            } else {
                const C: f64 = 0.003379167095512573896158903121545171688;
                result = z * 1.125 + z * C;
            }
        } else {
            const Y: f32 = 1.044948577880859375;
            const P: [f64; 5] = [
                0.0834305892146531832907,
                -0.338165134459360935041,
                -0.0509990735146777432841,
                -0.00772758345802133288487,
                -0.000322780120964605683831,
            ];
            const Q: [f64; 5] = [
                1.0,
                0.455004033050794024546,
                0.0875222600142252549554,
                0.00858571925074406212772,
                0.000370900071787748000569,
            ];
            let zz = z * z;
            result = z * (f64::from(Y) + evaluate_polynomial(&P, zz) / evaluate_polynomial(&Q, zz));
        }
    } else if z < 28.0 {
        // erfc(z) directly
        invert = !invert;
        if z < 1.5 {
            const Y: f32 = 0.405935764312744140625;
            const P: [f64; 6] = [
                -0.098090592216281240205,
                0.178114665841120341155,
                0.191003695796775433986,
                0.0888900368967884466578,
                0.0195049001251218801359,
                0.00180424538297014223957,
            ];
            const Q: [f64; 7] = [
                1.0,
                1.84759070983002217845,
                1.42628004845511324508,
                0.578052804889902404909,
                0.12385097467900864233,
                0.0113385233577001411017,
                0.337511472483094676155e-5,
            ];
            let mut erfc_result =
                f64::from(Y) + evaluate_polynomial(&P, z - 0.5) / evaluate_polynomial(&Q, z - 0.5);
            erfc_result *= (-z * z).exp() / z;
            result = erfc_result;
        } else if z < 2.5 {
            const Y: f32 = 0.50672817230224609375;
            const P: [f64; 6] = [
                -0.0243500476207698441272,
                0.0386540375035707201728,
                0.04394818964209516296,
                0.0175679436311802092299,
                0.00323962406290842133584,
                0.000235839115596880717416,
            ];
            const Q: [f64; 6] = [
                1.0,
                1.53991494948552447182,
                0.982403709157920235114,
                0.325732924782444448493,
                0.0563921837420478160373,
                0.00410369723978904575884,
            ];
            let mut erfc_result =
                f64::from(Y) + evaluate_polynomial(&P, z - 1.5) / evaluate_polynomial(&Q, z - 1.5);
            erfc_result *= exp_minus_z_squared_over_z(z);
            result = erfc_result;
        } else if z < 4.5 {
            const Y: f32 = 0.5405750274658203125;
            const P: [f64; 6] = [
                0.00295276716530971662634,
                0.0137384425896355332126,
                0.00840807615555585383007,
                0.00212825620914618649141,
                0.000250269961544794627958,
                0.113212406648847561139e-4,
            ];
            const Q: [f64; 6] = [
                1.0,
                1.04217814166938418171,
                0.442597659481563127003,
                0.0958492726301061423444,
                0.0105982906484876531489,
                0.000479411269521714493907,
            ];
            let mut erfc_result =
                f64::from(Y) + evaluate_polynomial(&P, z - 3.5) / evaluate_polynomial(&Q, z - 3.5);
            erfc_result *= exp_minus_z_squared_over_z(z);
            result = erfc_result;
        } else {
            const Y: f32 = 0.5579090118408203125;
            const P: [f64; 7] = [
                0.00628057170626964891937,
                0.0175389834052493308818,
                -0.212652252872804219852,
                -0.687717681153649930619,
                -2.5518551727311523996,
                -3.22729451764143718517,
                -2.8175401114513378771,
            ];
            const Q: [f64; 7] = [
                1.0,
                2.79257750980575282228,
                11.0567237927800161565,
                15.930646027911794143,
                22.9367376522880577224,
                13.5064170191802889145,
                5.48409182238641741584,
            ];
            let mut erfc_result =
                f64::from(Y) + evaluate_polynomial(&P, 1.0 / z) / evaluate_polynomial(&Q, 1.0 / z);
            erfc_result *= exp_minus_z_squared_over_z(z);
            result = erfc_result;
        }
    } else {
        result = 0.0;
        invert = !invert;
    }
    // prefix_adder + prefix_multiplier * result, where a non-negative z leaves them at 0 and 1 until the inversion
    if invert {
        1.0 - result
    } else {
        result
    }
}

/// Temme's uniform asymptotic expansion of the incomplete gamma function for large a, in its 53-bit version
/// (`igamma_temme_large`, `detail/igamma_large.hpp:293-441`)
fn igamma_temme_large(a: f64, x: f64) -> f64 {
    const C0: [f64; 15] = [
        -0.33333333333333333,
        0.083333333333333333,
        -0.014814814814814815,
        0.0011574074074074074,
        0.0003527336860670194,
        -0.00017875514403292181,
        0.39192631785224378e-4,
        -0.21854485106799922e-5,
        -0.185406221071516e-5,
        0.8296711340953086e-6,
        -0.17665952736826079e-6,
        0.67078535434014986e-8,
        0.10261809784240308e-7,
        -0.43820360184533532e-8,
        0.91476995822367902e-9,
    ];
    const C1: [f64; 13] = [
        -0.0018518518518518519,
        -0.0034722222222222222,
        0.0026455026455026455,
        -0.00099022633744855967,
        0.00020576131687242798,
        -0.40187757201646091e-6,
        -0.18098550334489978e-4,
        0.76491609160811101e-5,
        -0.16120900894563446e-5,
        0.46471278028074343e-8,
        0.1378633446915721e-6,
        -0.5752545603517705e-7,
        0.11951628599778147e-7,
    ];
    const C2: [f64; 11] = [
        0.0041335978835978836,
        -0.0026813271604938272,
        0.00077160493827160494,
        0.20093878600823045e-5,
        -0.00010736653226365161,
        0.52923448829120125e-4,
        -0.12760635188618728e-4,
        0.34235787340961381e-7,
        0.13721957309062933e-5,
        -0.6298992138380055e-6,
        0.14280614206064242e-6,
    ];
    const C3: [f64; 9] = [
        0.00064943415637860082,
        0.00022947209362139918,
        -0.00046918949439525571,
        0.00026772063206283885,
        -0.75618016718839764e-4,
        -0.23965051138672967e-6,
        0.11082654115347302e-4,
        -0.56749528269915966e-5,
        0.14230900732435884e-5,
    ];
    const C4: [f64; 7] = [
        -0.0008618882909167117,
        0.00078403922172006663,
        -0.00029907248030319018,
        -0.14638452578843418e-5,
        0.66414982154651222e-4,
        -0.39683650471794347e-4,
        0.11375726970678419e-4,
    ];
    const C5: [f64; 9] = [
        -0.00033679855336635815,
        -0.69728137583658578e-4,
        0.00027727532449593921,
        -0.00019932570516188848,
        0.67977804779372078e-4,
        0.1419062920643967e-6,
        -0.13594048189768693e-4,
        0.80184702563342015e-5,
        -0.22914811765080952e-5,
    ];
    const C6: [f64; 7] = [
        0.00053130793646399222,
        -0.00059216643735369388,
        0.00027087820967180448,
        0.79023532326603279e-6,
        -0.81539693675619688e-4,
        0.56116827531062497e-4,
        -0.18329116582843376e-4,
    ];
    const C7: [f64; 5] = [
        0.00034436760689237767,
        0.51717909082605922e-4,
        -0.00033493161081142236,
        0.0002812695154763237,
        -0.00010976582244684731,
    ];
    const C8: [f64; 3] = [
        -0.00065262391859530942,
        0.00083949872067208728,
        -0.00043829709854172101,
    ];

    let sigma = (x - a) / a;
    let phi = -log1pmx(sigma);
    let y = a * phi;
    let mut z = (2.0 * phi).sqrt();
    if x < a {
        z = -z;
    }
    let workspace = [
        evaluate_polynomial(&C0, z),
        evaluate_polynomial(&C1, z),
        evaluate_polynomial(&C2, z),
        evaluate_polynomial(&C3, z),
        evaluate_polynomial(&C4, z),
        evaluate_polynomial(&C5, z),
        evaluate_polynomial(&C6, z),
        evaluate_polynomial(&C7, z),
        evaluate_polynomial(&C8, z),
        -0.00059676129019274625,
    ];
    let mut result = evaluate_polynomial(&workspace, 1.0 / a);
    result *= (-y).exp() / (2.0 * std::f64::consts::PI * a).sqrt();
    if x < a {
        result = -result;
    }
    result += erfc(y.sqrt()) / 2.0;
    result
}

/// `boost::math::gamma_p(a, x)`, the regularized lower incomplete gamma function P(a, x), for an integer a >= 1 and a
/// finite x > 0 (`gamma_p`, `gamma.hpp:2446-2472`, through `gamma_incomplete_imp` and `gamma_incomplete_imp_final`,
/// `gamma.hpp:1267-1645, 1648-1740`, with `normalised` true and `invert` false). P(count, mean) is the Poisson tail
/// P(X >= count) for X ~ Poisson(mean). For an integer a >= 1, Boost's half-integer method never applies, and below
/// x = 1.1 it always picks the series over the small-a method (`tgamma_small_upper_part`), so neither is ported.
///
/// # Panics
/// If a is not an integer >= 1 or x is not finite and positive: other arguments are not ported.
pub fn gamma_p(a: f64, x: f64) -> f64 {
    assert!(
        a >= 1.0 && a.floor() == a && x > 0.0 && x.is_finite(),
        "gamma_p is ported only for integer a >= 1 and finite x > 0, got a = {a}, x = {x}"
    );
    let mut invert = false;
    // is_small_a; for an integer a, is_int is exactly this
    let is_int = a < 30.0 && a <= x + 1.0 && x < LOG_MAX_VALUE;
    let mut result = if is_int && x > 0.6 {
        // Q via the finite sum
        invert = !invert;
        finite_gamma_q(a, x)
    } else if x < ROOT_EPSILON && a > 1.0 {
        // x is so small that P is necessarily very small too: x^a / tgamma(a + 1). Past the factorial table, x^a has long
        // underflowed to 0 (it does from a = 42), and so has the result.
        let mut small_x_result = if a < 100.0 {
            x.powf(a) / FACTORIALS[a as usize]
        } else {
            0.0
        };
        small_x_result *= 1.0 - a * x / (a + 1.0);
        small_x_result
    } else if x > 1000.0 && (a < x || (a - 50.0).abs() / x < 1.0) {
        // Q via the asymptotic series for large x
        invert = !invert;
        let mut large_x_result = regularised_gamma_prefix(a, x);
        large_x_result /= x;
        if large_x_result != 0.0 {
            large_x_result *= incomplete_tgamma_large_x(a, x);
        }
        large_x_result
    } else {
        // Temme's expansion where P is near 0.5 and the series and continued fraction converge slowly
        let use_temme = x >= 1.1 && a > 20.0 && {
            let sigma = ((x - a) / a).abs();
            if a > 200.0 {
                20.0 / a > sigma * sigma
            } else {
                sigma < 0.4
            }
        };
        if use_temme {
            let temme_result = igamma_temme_large(a, x);
            if x >= a {
                invert = !invert;
            }
            temme_result
        } else if x < 1.1 || x - (1.0 / (3.0 * x)) < a {
            // P via the series
            let mut series_result = regularised_gamma_prefix(a, x);
            if series_result != 0.0 {
                series_result *= lower_gamma_series(a, x) / a;
            }
            series_result
        } else {
            // Q via the continued fraction
            invert = !invert;
            let mut fraction_result = regularised_gamma_prefix(a, x);
            if fraction_result != 0.0 {
                fraction_result *= upper_gamma_fraction(a, x);
            }
            fraction_result
        }
    };
    if result > 1.0 {
        result = 1.0;
    }
    if invert {
        result = 1.0 - result;
    }
    result
}

/// A Poisson distribution (`boost::math::poisson_distribution<double>`, `distributions/poisson.hpp:145-170`).
#[derive(Debug, Clone, Copy)]
pub struct PoissonDistribution {
    mean: f64,
}

impl PoissonDistribution {
    /// Fails, with Boost's `std::domain_error` message, unless the mean is finite and positive
    /// (`check_mean_NZ`, `distributions/poisson.hpp:77-88`). Boost prints the value with 17 significant digits; here
    /// it is printed in Rust's shortest round-trip form.
    pub fn new(mean: f64) -> Result<Self, String> {
        if !mean.is_finite() || mean <= 0.0 {
            return Err(format!(
                "Error in function boost::math::poisson_distribution<double>::poisson_distribution: Mean argument is \
                 {mean}, but must be > 0 !"
            ));
        }
        Ok(Self { mean })
    }

    /// The probability of exactly k events, computed in linear space, so it underflows to 0 for very unlikely counts
    /// (`pdf`, `distributions/poisson.hpp:246-276`)
    pub fn pdf(&self, k: u32) -> f64 {
        if k == 0 {
            return (-self.mean).exp();
        }
        gamma_p_derivative(f64::from(k) + 1.0, self.mean)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn lgamma_is_exact_at_one_and_two_and_sums_logs_at_small_integers() {
        assert_eq!(lgamma(1.0), 0.0);
        assert_eq!(lgamma(2.0), 0.0);
        // Integers in [3, 15) reduce to log(z - 1) + ... + log(2)
        assert_eq!(lgamma(5.0), 4f64.ln() + 3f64.ln() + 2f64.ln());
    }

    #[test]
    fn lgamma_matches_boost_bit_for_bit_on_every_branch() {
        // Values printed with %.17g from boost::math::lgamma 1.88 built like the oracle (macOS arm64,
        // -ffp-contract=off); the differential check compares many more
        let expected = [
            (1e-10, 23.025850929882736),
            (0.5, 0.57236494292470008),
            (1.25, -0.098271836421813155),
            (1.75, -0.084401121020485553),
            (2.5, 0.28468287047291918),
            (7.3, 7.1478925230222492),
            (14.0, 22.552163853123425),
            (15.0, 25.19122118273868),
            (20.5, 40.831500974530798),
            (99.0, 354.53908551944079),
            (100.0, 359.1342053695754),
            (1e6, 12815504.569147611),
        ];
        for (z, value) in expected {
            assert_eq!(lgamma(z), value, "lgamma({z})");
        }
    }

    #[test]
    fn poisson_pdf_matches_boost_bit_for_bit() {
        // Values printed with %.17g from boost::math::pdf(poisson_distribution<>(mean), k), built like the oracle
        let expected = [
            (30.0, 20, 0.013411150012837792),
            (0.05, 3, 1.9817279677098219e-05),
            (1000.0, 5, 0.0),
            (300.0, 290, 0.019787272223831184),
            (2.5, 400, 0.0),
            (60.0, 2000, 0.0),
        ];
        for (mean, k, value) in expected {
            assert_eq!(
                PoissonDistribution::new(mean).unwrap().pdf(k),
                value,
                "pdf(Poisson({mean}), {k})"
            );
        }
    }

    #[test]
    fn poisson_pdf_matches_direct_formula() {
        let poisson = PoissonDistribution::new(30.0).unwrap();
        assert_eq!(poisson.pdf(0), (-30f64).exp());
        let direct = (20.0 * 30f64.ln() - 30.0 - lgamma(21.0)).exp();
        assert!((poisson.pdf(20) - direct).abs() < 1e-14 * direct);
        // Deep coverage: the pdf underflows to 0 instead of going negative or NaN
        assert_eq!(PoissonDistribution::new(0.05).unwrap().pdf(5000), 0.0);
    }

    #[test]
    fn gamma_p_matches_boost_bit_for_bit_on_every_branch() {
        // Values printed with %.17g from boost::math::gamma_p 1.88 built like the oracle (macOS arm64,
        // -ffp-contract=off); the differential check compares many more
        let expected = [
            (1.0, 0.3, 0.25918177931828207),
            (3.0, 2.5, 0.45618688411667052),
            (3.0, 1e-9, 1.6666666654166672e-28),
            (100.0, 1e-9, 0.0),
            (12.0, 0.8, 6.866885201438532e-11),
            (35.0, 20.0, 0.0014890338613391583),
            (40.0, 70.0, 0.99996136061392749),
            (60.0, 58.0, 0.41373246437924283),
            (1005.0, 1100.0, 0.99823620595713247),
        ];
        for (a, x, value) in expected {
            assert_eq!(gamma_p(a, x), value, "gamma_p({a}, {x})");
        }
    }

    #[test]
    fn poisson_distribution_rejects_non_positive_means() {
        assert_eq!(
            PoissonDistribution::new(0.0).unwrap_err(),
            "Error in function boost::math::poisson_distribution<double>::poisson_distribution: Mean argument is 0, \
             but must be > 0 !"
        );
        assert!(PoissonDistribution::new(f64::NAN).is_err());
        assert!(PoissonDistribution::new(f64::INFINITY).is_err());
    }
}
