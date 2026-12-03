/// Accept only one bounded, canonical `rustc --version` identity.
pub fn canonical_rustc_version(output: &[u8]) -> Option<String> {
    if output.len() > 64 {
        return None;
    }
    let text = std::str::from_utf8(output).ok()?;
    let line = text
        .strip_suffix("\r\n")
        .or_else(|| text.strip_suffix('\n'))
        .unwrap_or(text);
    let (version, commit) = line.strip_prefix("rustc ")?.split_once(" (")?;
    let (hash, date) = commit.strip_suffix(')')?.split_once(' ')?;
    if !valid_version(version)
        || hash.len() != 9
        || !hash
            .bytes()
            .all(|c| c.is_ascii_digit() || (b'a'..=b'f').contains(&c))
        || !valid_date(date)
    {
        return None;
    }
    Some(format!("rustc {version} ({hash} {date})"))
}

fn bounded_number(token: &str) -> bool {
    !token.is_empty()
        && token.len() <= 3
        && token.bytes().all(|c| c.is_ascii_digit())
        && (token.len() == 1 || !token.starts_with('0'))
}

fn valid_version(version: &str) -> bool {
    let (release, channel) = version
        .split_once('-')
        .map_or((version, None), |(release, channel)| {
            (release, Some(channel))
        });
    let mut parts = release.split('.');
    if !(0..3).all(|_| parts.next().is_some_and(bounded_number)) || parts.next().is_some() {
        return false;
    }
    match channel {
        None | Some("nightly" | "dev" | "beta") => true,
        Some(channel) => channel.strip_prefix("beta.").is_some_and(bounded_number),
    }
}

fn valid_date(date: &str) -> bool {
    let bytes = date.as_bytes();
    if bytes.len() != 10
        || bytes[4] != b'-'
        || bytes[7] != b'-'
        || !bytes
            .iter()
            .enumerate()
            .all(|(i, c)| i == 4 || i == 7 || c.is_ascii_digit())
    {
        return false;
    }
    let year: u32 = date[..4].parse().unwrap();
    let month: u32 = date[5..7].parse().unwrap();
    let day: u32 = date[8..].parse().unwrap();
    let days = match month {
        4 | 6 | 9 | 11 => 30,
        2 if year.is_multiple_of(400) || (year.is_multiple_of(4) && !year.is_multiple_of(100)) => {
            29
        }
        2 => 28,
        1 | 3 | 5 | 7 | 8 | 10 | 12 => 31,
        _ => return false,
    };
    year > 0 && (1..=days).contains(&day)
}
