//! The ExpansionHunter command-line tool.

#[global_allocator]
static GLOBAL: mimalloc::MiMalloc = mimalloc::MiMalloc;

fn main() {
    std::process::exit(ehunter::app::run(std::env::args_os().collect()));
}
