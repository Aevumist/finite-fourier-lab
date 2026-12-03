#[path = "build_support/rustc_version.rs"]
mod rustc_version;

use std::{env, process::Command};

fn main() {
    println!("cargo:rerun-if-changed=build.rs");
    println!("cargo:rerun-if-changed=build_support/rustc_version.rs");
    println!("cargo:rerun-if-env-changed=RUSTC");

    let identity = env::var_os("RUSTC")
        .and_then(|rustc| Command::new(rustc).arg("--version").output().ok())
        .filter(|output| output.status.success())
        .and_then(|output| rustc_version::canonical_rustc_version(&output.stdout));

    // Always override the key: unavailable or noncanonical metadata becomes null
    // in the report, including when the caller set this environment variable.
    println!(
        "cargo:rustc-env=FINITE_FOURIER_RUSTC_VERSION={}",
        identity.unwrap_or_default()
    );
}
