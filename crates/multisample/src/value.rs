//! JSON values that keep the order of an object's members (which serde_json's own don't), written as Python's json module
//! writes them.

use std::fmt::{self, Write};

use serde::de::{Deserialize, Deserializer, MapAccess, SeqAccess, Visitor};

#[derive(Clone, Debug, PartialEq)]
pub enum Value {
    Null,
    Bool(bool),
    Integer(i64),
    Float(f64),
    Text(String),
    List(Vec<Value>),
    Object(Vec<(String, Value)>),
}

/// The value of members that aren't there.
const NULL: Value = Value::Null;

impl Value {
    /// Returns a member of an object, or null if it isn't there or this isn't an object.
    pub fn get(&self, key: &str) -> &Value {
        self.members()
            .iter()
            .find(|(member, _)| member == key)
            .map_or(&NULL, |(_, value)| value)
    }

    /// The members of an object. Other values have none.
    pub fn members(&self) -> &[(String, Value)] {
        match self {
            Self::Object(members) => members,
            _ => &[],
        }
    }

    /// The items of a list. Other values have none.
    pub fn items(&self) -> &[Value] {
        match self {
            Self::List(items) => items,
            _ => &[],
        }
    }

    pub fn as_str(&self) -> Option<&str> {
        match self {
            Self::Text(text) => Some(text),
            _ => None,
        }
    }

    pub fn as_i64(&self) -> Option<i64> {
        match self {
            Self::Integer(number) => Some(*number),
            _ => None,
        }
    }

    pub fn as_f64(&self) -> Option<f64> {
        match self {
            Self::Integer(number) => Some(*number as f64),
            Self::Float(number) => Some(*number),
            _ => None,
        }
    }

    /// Returns the value as Python's `json.dump(value, indent=2)` writes it.
    pub fn to_json(&self) -> String {
        let mut text = String::new();
        self.write_to(&mut text, 0)
            .expect("writing to a String can't fail");
        text
    }

    fn write_to(&self, text: &mut String, indent: usize) -> fmt::Result {
        match self {
            Self::Null => text.write_str("null"),
            Self::Bool(value) => write!(text, "{value}"),
            Self::Integer(number) => write!(text, "{number}"),
            Self::Float(number) => text.write_str(&format_float(*number)),
            Self::Text(string) => write_string(text, string),
            Self::List(items) => write_members(text, indent, ['[', ']'], items, |text, item| {
                item.write_to(text, indent + 2)
            }),
            Self::Object(members) => {
                write_members(text, indent, ['{', '}'], members, |text, (key, value)| {
                    write_string(text, key)?;
                    text.write_str(": ")?;
                    value.write_to(text, indent + 2)
                })
            }
        }
    }
}

fn write_members<T>(
    text: &mut String,
    indent: usize,
    [open, close]: [char; 2],
    members: &[T],
    write_member: impl Fn(&mut String, &T) -> fmt::Result,
) -> fmt::Result {
    text.push(open);
    for (index, member) in members.iter().enumerate() {
        let comma = if index > 0 { "," } else { "" };
        write!(text, "{comma}\n{:1$}", "", indent + 2)?;
        write_member(text, member)?;
    }
    if !members.is_empty() {
        write!(text, "\n{:indent$}", "")?;
    }
    text.push(close);
    Ok(())
}

/// Writes a string with everything but printable ASCII escaped.
fn write_string(text: &mut String, string: &str) -> fmt::Result {
    text.push('"');
    for character in string.chars() {
        match character {
            '"' => text.push_str("\\\""),
            '\\' => text.push_str("\\\\"),
            '\n' => text.push_str("\\n"),
            '\r' => text.push_str("\\r"),
            '\t' => text.push_str("\\t"),
            '\u{8}' => text.push_str("\\b"),
            '\u{c}' => text.push_str("\\f"),
            ' '..='~' => text.push(character),
            _ => {
                for unit in character.encode_utf16(&mut [0; 2]) {
                    write!(text, "\\u{unit:04x}")?;
                }
            }
        }
    }
    text.push('"');
    Ok(())
}

/// Formats a number with the fewest digits that give it back, as Python's `repr` does.
pub fn format_float(number: f64) -> String {
    let scientific = format!("{number:e}");
    match scientific.split_once('e') {
        Some((digits, exponent)) => match exponent.parse::<i32>() {
            Ok(-4..=15) => format!("{number:?}"),
            Ok(exponent) => {
                let sign = if exponent < 0 { '-' } else { '+' };
                format!("{digits}e{sign}{:02}", exponent.abs())
            }
            Err(_) => scientific,
        },
        None => scientific,
    }
}

/// Rounds a number to a number of decimals, as Python's `round` does.
pub fn round(number: f64, decimals: usize) -> f64 {
    format!("{number:.decimals$}")
        .parse()
        .expect("a formatted number is a number")
}

impl From<bool> for Value {
    fn from(value: bool) -> Self {
        Self::Bool(value)
    }
}

impl From<i64> for Value {
    fn from(number: i64) -> Self {
        Self::Integer(number)
    }
}

impl From<usize> for Value {
    fn from(number: usize) -> Self {
        Self::Integer(number as i64)
    }
}

impl From<f64> for Value {
    fn from(number: f64) -> Self {
        Self::Float(number)
    }
}

impl From<&str> for Value {
    fn from(text: &str) -> Self {
        Self::Text(text.to_string())
    }
}

impl From<String> for Value {
    fn from(text: String) -> Self {
        Self::Text(text)
    }
}

impl<T: Into<Value>> From<Option<T>> for Value {
    fn from(value: Option<T>) -> Self {
        value.map_or(Self::Null, Into::into)
    }
}

impl<T: Into<Value>> From<Vec<T>> for Value {
    fn from(items: Vec<T>) -> Self {
        Self::List(items.into_iter().map(Into::into).collect())
    }
}

impl<const N: usize> From<[(&str, Value); N]> for Value {
    fn from(members: [(&str, Value); N]) -> Self {
        Self::Object(members.map(|(key, value)| (key.to_string(), value)).into())
    }
}

impl<'de> Deserialize<'de> for Value {
    fn deserialize<D: Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
        deserializer.deserialize_any(ValueVisitor)
    }
}

struct ValueVisitor;

impl<'de> Visitor<'de> for ValueVisitor {
    type Value = Value;

    fn expecting(&self, formatter: &mut fmt::Formatter) -> fmt::Result {
        formatter.write_str("a JSON value")
    }

    fn visit_unit<E>(self) -> Result<Value, E> {
        Ok(Value::Null)
    }

    fn visit_bool<E>(self, value: bool) -> Result<Value, E> {
        Ok(Value::Bool(value))
    }

    fn visit_i64<E>(self, number: i64) -> Result<Value, E> {
        Ok(Value::Integer(number))
    }

    fn visit_u64<E>(self, number: u64) -> Result<Value, E> {
        Ok(i64::try_from(number).map_or(Value::Float(number as f64), Value::Integer))
    }

    fn visit_f64<E>(self, number: f64) -> Result<Value, E> {
        Ok(Value::Float(number))
    }

    fn visit_str<E>(self, text: &str) -> Result<Value, E> {
        Ok(text.into())
    }

    fn visit_seq<A: SeqAccess<'de>>(self, mut sequence: A) -> Result<Value, A::Error> {
        let mut items = Vec::new();
        while let Some(item) = sequence.next_element()? {
            items.push(item);
        }
        Ok(Value::List(items))
    }

    fn visit_map<A: MapAccess<'de>>(self, mut map: A) -> Result<Value, A::Error> {
        let mut members = Vec::new();
        while let Some(member) = map.next_entry()? {
            members.push(member);
        }
        Ok(Value::Object(members))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The expected texts are what Python's `json.dumps(value, indent=2)` gives.
    #[test]
    fn values_are_read_in_order_and_written_as_python_writes_them() {
        for (text, expected) in [
            (
                r#"{"b":1,"a":[1.50,-2,null,true],"c":{},"d":[]}"#,
                "{\n  \"b\": 1,\n  \"a\": [\n    1.5,\n    -2,\n    null,\n    true\n  ],\n  \"c\": {},\n  \"d\": []\n}",
            ),
            (
                "\"\\u0001 \\\" \\\\ \\n \u{7f} \u{e9} \u{1f9ec}\"",
                "\"\\u0001 \\\" \\\\ \\n \\u007f \\u00e9 \\ud83e\\uddec\"",
            ),
            ("30.0", "30.0"),
        ] {
            let value: Value = serde_json::from_str(text).unwrap();
            assert_eq!(value.to_json(), expected);
        }
    }

    #[test]
    fn floats_are_formatted_as_python_formats_them() {
        for (number, expected) in [
            (0.0, "0.0"),
            (0.25, "0.25"),
            (100.0, "100.0"),
            (0.0001, "0.0001"),
            (0.00001, "1e-05"),
            (1.5e-7, "1.5e-07"),
            (123456789012345680.0, "1.2345678901234568e+17"),
            (1e15, "1000000000000000.0"),
            (1e16, "1e+16"),
            (1e100, "1e+100"),
        ] {
            assert_eq!(format_float(number), expected);
        }
    }

    #[test]
    fn numbers_halfway_between_two_are_rounded_as_python_rounds_them() {
        for (number, decimals, expected) in [
            (0.125, 2, 0.12),
            (0.375, 2, 0.38),
            (2.675, 2, 2.67),
            (0.0625, 3, 0.062),
            (0.1875, 3, 0.188),
            (12.345, 2, 12.35),
        ] {
            assert_eq!(round(number, decimals), expected, "{number}");
        }
    }
}
