#[path = "../build_support/rustc_version.rs"]
mod rustc_version;

use rustc_version::canonical_rustc_version;

#[test]
fn accepts_canonical_bounded_compiler_identities() {
    let stable = "rustc 1.100.1 (20ddd0171 2026-11-25)";
    for suffix in ["", "\n", "\r\n"] {
        assert_eq!(
            canonical_rustc_version(format!("{stable}{suffix}").as_bytes()),
            Some(stable.to_owned())
        );
    }
    for version in [
        "1.234.0-nightly",
        "1.234.0-dev",
        "1.234.0-beta",
        "1.234.0-beta.2",
    ] {
        let identity = format!("rustc {version} (abcdef012 2040-02-29)");
        assert_eq!(canonical_rustc_version(identity.as_bytes()), Some(identity));
    }
}

#[test]
fn rejects_extra_output_and_synthetic_path_bearing_text() {
    for output in [
        "rustc 1.234.5 (abcdef012 2040-02-29)\nextra output\n",
        "extra output\nrustc 1.234.5 (abcdef012 2040-02-29)\n",
        "rustc 1.234.5 (abcdef012 2040-02-29)\n\n",
        "rustc 1.234.5 (abcdef012 2040-02-29) /synthetic/private/compiler",
        "rustc 1.234.5 (abcdef012 2040-02-29)\n/synthetic/private/compiler",
        "rustc /synthetic/private/compiler (abcdef012 2040-02-29)",
        "rustc 1.234.5 (/synthetic/private/compiler 2040-02-29)",
        "rustc 1.234.5 (abcdef012 /synthetic/private/compiler)",
        "rustc 1.234.5 (abcdef012 2040-02-29) C:\\synthetic\\private\\compiler",
    ] {
        assert_eq!(canonical_rustc_version(output.as_bytes()), None);
    }
}

#[test]
fn rejects_malformed_or_unbounded_version_hash_and_date_tokens() {
    for version in [
        "1.234",
        "1.234.5.6",
        "01.234.5",
        "1.023.5",
        "1.234.05",
        "1000.2.3",
        "1.2.1000",
        "1.x.3",
        "1.2.3-custom",
        "1.2.3+local",
        "1.2.3-beta.01",
        "1.2.3-beta.1000",
        "1.2.3-nightly-extra",
        "1.2.3 beta",
        "1.2.3\n",
    ] {
        let output = format!("rustc {version} (abcdef012 2040-02-29)");
        assert_eq!(canonical_rustc_version(output.as_bytes()), None);
    }
    for hash in [
        "abcdef01",
        "abcdef0123",
        "ABCDEF012",
        "abcdef01g",
        "abcdef 12",
    ] {
        let output = format!("rustc 1.234.5 ({hash} 2040-02-29)");
        assert_eq!(canonical_rustc_version(output.as_bytes()), None);
    }
    for date in [
        "2040-2-29",
        "0000-01-01",
        "2040-00-01",
        "2040-13-01",
        "2040-01-00",
        "2040-01-32",
        "2040-04-31",
        "2041-02-29",
        "2100-02-29",
        "2040-02-30",
        "2040-02-2x",
        "2040/02/29",
    ] {
        let output = format!("rustc 1.234.5 (abcdef012 {date})");
        assert_eq!(canonical_rustc_version(output.as_bytes()), None);
    }
    for output in [
        "",
        "rustc 1.234.5",
        "rustc 1.234.5 (unknown)",
        " rustc 1.234.5 (abcdef012 2040-02-29)",
        "rustc 1.234.5 (abcdef012 2040-02-29) ",
        "rustc 1.234.5 (abcdef012 2040-02-29)\r",
    ] {
        assert_eq!(canonical_rustc_version(output.as_bytes()), None);
    }
    assert_eq!(canonical_rustc_version(&[b'x'; 65]), None);
    assert_eq!(canonical_rustc_version(&[0xff]), None);
}
