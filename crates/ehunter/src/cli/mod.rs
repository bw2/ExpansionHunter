//! The command line (port of `io/ParameterLoading.{hh,cpp}`): option parsing in [`options`], validation and decoding
//! into [`ProgramParameters`](crate::core::params::ProgramParameters) in [`validate`].

pub mod options;
pub mod validate;

pub use validate::load_program_parameters;
