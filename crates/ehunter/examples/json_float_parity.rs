//! Prints the JSON text of each double read from stdin as a 16-digit hex bit pattern, one per line, as the JSON writer
//! formats it (`tests/compare_with_cpp/parity/json_float/run_json_float_parity.sh` compares it with nlohmann::json's).

use std::io::{BufRead, BufWriter, Write};

use ehunter::output::json_format::format_float;
use graphtools::test_support::from_hex_bits;

fn main() {
    let mut out = BufWriter::new(std::io::stdout().lock());
    for line in std::io::stdin().lock().lines() {
        let value = from_hex_bits(line.unwrap().trim()).unwrap();
        writeln!(out, "{}", format_float(value)).unwrap();
    }
}
