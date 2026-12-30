//! Counts by key, and how the tools write numbers.

/// How often each key was seen, sorted by key. Most repeats have a handful of allele sizes, which a sorted vector holds
/// in less memory than a map.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Counts<K>(Vec<(K, u32)>);

impl<K> Default for Counts<K> {
    fn default() -> Self {
        Self(Vec::new())
    }
}

impl<K: Ord + Copy> Counts<K> {
    pub fn add(&mut self, key: K, count: u32) {
        match self.0.binary_search_by_key(&key, |entry| entry.0) {
            Ok(index) => self.0[index].1 += count,
            Err(index) => self.0.insert(index, (key, count)),
        }
    }

    pub fn add_all(&mut self, other: &Self) {
        for &(key, count) in &other.0 {
            self.add(key, count);
        }
    }

    /// The (key, count) pairs in key order.
    pub fn iter(&self) -> impl DoubleEndedIterator<Item = (K, u32)> + '_ {
        self.0.iter().copied()
    }

    /// The most common key (the smallest one if several are tied), or None if there are no counts.
    pub fn most_common(&self) -> Option<K> {
        self.iter()
            .min_by_key(|&(key, count)| (std::cmp::Reverse(count), key))
            .map(|(key, _)| key)
    }
}

impl<K: Ord + Copy + Into<f64>> Counts<K> {
    /// The median of the counted values, or None if there are none. With an even total count, it is the mean of the two
    /// middle values.
    pub fn median(&self) -> Option<f64> {
        let total: u64 = self.iter().map(|(_, count)| u64::from(count)).sum();
        let value_at = |position: u64| {
            let mut seen = 0;
            self.iter()
                .find(|&(_, count)| {
                    seen += u64::from(count);
                    seen > position
                })
                .map(|(value, _)| value.into())
        };
        Some((value_at(total.checked_sub(1)? / 2)? + value_at(total / 2)?) / 2.0)
    }
}

/// An allele size histogram, written as "15x:120,16x:3" (allele size in repeat units: count).
pub type Histogram = Counts<u32>;

impl Histogram {
    pub fn write_to(&self, line: &mut String) {
        push_joined(line, ",", self.iter(), |line, (size, count)| {
            push_number(line, size);
            line.push_str("x:");
            push_number(line, count);
        });
    }

    /// Parses "15x:120,16x:3", or returns None if the text has another format.
    pub fn parse(text: &str) -> Option<Self> {
        let mut histogram = Self::default();
        for entry in text.split(',').filter(|entry| !entry.is_empty()) {
            let (size, count) = entry.split_once("x:")?;
            histogram.add(size.parse().ok()?, count.parse().ok()?);
        }
        Some(histogram)
    }
}

/// Appends the items to the line, with a separator between them.
pub fn push_joined<T>(
    line: &mut String,
    separator: &str,
    items: impl IntoIterator<Item = T>,
    mut push: impl FnMut(&mut String, T),
) {
    for (index, item) in items.into_iter().enumerate() {
        if index > 0 {
            line.push_str(separator);
        }
        push(line, item);
    }
}

pub fn push_number(line: &mut String, number: u32) {
    use std::fmt::Write;
    write!(line, "{number}").expect("writing to a String can't fail");
}

/// Parses a repeat genotype such as "15/17" or "15" (hemizygous) into its allele sizes, or returns None if there is no
/// genotype.
pub fn parse_genotype(genotype: Option<&str>) -> Option<Vec<u32>> {
    genotype?
        .split('/')
        .map(|allele| allele.parse().ok().filter(|_| !allele.starts_with('+')))
        .collect()
}

/// Returns the number with commas between the thousands: "1,024".
pub fn with_commas(number: impl TryInto<u64>) -> String {
    let digits = number.try_into().unwrap_or(u64::MAX).to_string();
    let mut text = String::new();
    for (index, digit) in digits.chars().enumerate() {
        if index > 0 && (digits.len() - index) % 3 == 0 {
            text.push(',');
        }
        text.push(digit);
    }
    text
}

/// Returns the count and the noun, plural unless the count is 1: "1 input", "0 inputs", "1,024 inputs".
pub fn count_with_noun(count: impl TryInto<u64>, noun: &str) -> String {
    let count = count.try_into().unwrap_or(u64::MAX);
    format!(
        "{} {noun}{}",
        with_commas(count),
        if count == 1 { "" } else { "s" }
    )
}

/// Formats a number with 8 significant digits, as C's and Python's `%.8g` do.
pub fn format_g8(value: f64) -> String {
    let scientific = format!("{value:.7e}");
    let Some((digits, exponent)) = scientific.split_once('e') else {
        return scientific; // NaN or infinite
    };
    let without_trailing_zeros = |number: &str| {
        if number.contains('.') {
            number
                .trim_end_matches('0')
                .trim_end_matches('.')
                .to_string()
        } else {
            number.to_string()
        }
    };
    let exponent: i32 = exponent
        .parse()
        .expect("Rust writes the exponent as an integer");
    if (-4..8).contains(&exponent) {
        without_trailing_zeros(&format!("{value:.*}", (7 - exponent) as usize))
    } else {
        let sign = if exponent < 0 { '-' } else { '+' };
        format!(
            "{}e{sign}{:02}",
            without_trailing_zeros(digits),
            exponent.abs()
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn histograms_are_sorted_and_parse_back() {
        let mut histogram = Histogram::default();
        for (size, count) in [(16, 3), (15, 100), (9, 1), (15, 20)] {
            histogram.add(size, count);
        }
        let mut text = String::new();
        histogram.write_to(&mut text);
        assert_eq!(text, "9x:1,15x:120,16x:3");
        assert_eq!(Histogram::parse(&text), Some(histogram));
        assert_eq!(Histogram::parse(""), Some(Histogram::default()));
        assert_eq!(Histogram::parse("15:3"), None);
    }

    #[test]
    fn the_median_of_an_even_count_is_the_mean_of_the_middle_values() {
        let histogram = |text| Histogram::parse(text).unwrap();
        assert_eq!(histogram("").median(), None);
        assert_eq!(histogram("7x:1").median(), Some(7.0));
        assert_eq!(histogram("1x:2,4x:2").median(), Some(2.5));
        assert_eq!(histogram("1x:1,4x:1,9x:1").median(), Some(4.0));
        assert_eq!(histogram("30x:5,31x:4").median(), Some(30.0));
    }

    #[test]
    fn the_smallest_of_the_most_common_keys_is_returned() {
        let histogram = |text| Histogram::parse(text).unwrap();
        assert_eq!(histogram("").most_common(), None);
        assert_eq!(histogram("100x:2,150x:7,151x:7").most_common(), Some(150));
    }

    #[test]
    fn genotypes() {
        assert_eq!(parse_genotype(Some("15/17")), Some(vec![15, 17]));
        assert_eq!(parse_genotype(Some("8")), Some(vec![8]));
        for missing in [None, Some(""), Some("./."), Some("5/"), Some("+5")] {
            assert_eq!(parse_genotype(missing), None, "{missing:?}");
        }
    }

    #[test]
    fn counts_with_nouns() {
        assert_eq!(count_with_noun(0u32, "input"), "0 inputs");
        assert_eq!(count_with_noun(1u32, "input"), "1 input");
        assert_eq!(count_with_noun(1024u32, "input"), "1,024 inputs");
        assert_eq!(with_commas(1234567u32), "1,234,567");
        assert_eq!(with_commas(999u32), "999");
    }

    /// The expected texts are from Python's `f"{value:.8g}"`.
    #[test]
    fn eight_significant_digits() {
        for (value, expected) in [
            (0.0, "0"),
            (30.0, "30"),
            (0.5, "0.5"),
            (1.0 / 3.0, "0.33333333"),
            (2.0 / 3.0, "0.66666667"),
            (-1.25, "-1.25"),
            (123456789.0, "1.2345679e+08"),
            (99999999.6, "1e+08"),
            (12345678.0, "12345678"),
            (0.0001234, "0.0001234"),
            (0.00001234, "1.234e-05"),
            (0.99999999999, "1"),
        ] {
            assert_eq!(format_g8(value), expected);
        }
    }
}
