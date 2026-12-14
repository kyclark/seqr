use clap::Parser;
use seqr::{run, Cli, InputErrors};
use std::io;

fn main() {
    if let Err(e) = run(Cli::parse()) {
        // Downstream closed the pipe (e.g., `seqr ... | head`): stop quietly
        let broken_pipe = e.chain().any(|cause| {
            cause
                .downcast_ref::<io::Error>()
                .is_some_and(|err| err.kind() == io::ErrorKind::BrokenPipe)
        });
        if broken_pipe {
            std::process::exit(0);
        }

        // Per-file errors were already reported
        if !e.is::<InputErrors>() {
            eprintln!("{e:#}");
        }
        std::process::exit(1);
    }
}
