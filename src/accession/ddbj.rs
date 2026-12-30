//! DRA has no upstream file digest. Only use its public directory for
//! discovery. Construct the file names locally and verify every bz2 member.
use std::{
    fs::{self, File},
    io::{self, Read},
    path::Path,
    time::{Duration, Instant},
};

use anyhow::{ensure, Context, Result};
use serde::{de::IgnoredAny, Deserialize};
use serde_json::Value;
use sha2::{Digest, Sha256};

use super::{
    auto::Conflict, http, regular_size, taxonomy, Archive, CatalogPolicy, Offer, Receipt, Resolved,
};

pub(super) const MARKER: &str = "fastq.verified.json";
pub(super) const PROGRESS: &str = ".mate1.verified.json";
const ROOT: &str = "https://ddbj.nig.ac.jp/public/ddbj_database/dra/fastq/";

// Deserialize the trusted fields directly so duplicate keys fail before
// they can overwrite one another. Flattening the remaining fields also
// requires JSON objects, excluding positional arrays in either role.
#[derive(Deserialize)]
struct Entry {
    identifier: String,
    #[serde(rename = "type")]
    kind: String,
    status: String,
    accessibility: String,
    distribution: Vec<Distribution>,
    #[serde(flatten)]
    _other: IgnoredAny,
}

#[derive(Deserialize)]
struct Distribution {
    #[serde(rename = "type")]
    kind: Option<String>,
    #[serde(rename = "encodingFormat")]
    format: Option<String>,
    #[serde(rename = "contentUrl")]
    url: Option<String>,
    #[serde(flatten)]
    _other: IgnoredAny,
}

// Check declared evidence even when this offer cannot supply reads. A
// matching DDBJ field never substitutes for the required taxon receipt.
fn check_entry(bytes: &[u8], run: &str, policy: &CatalogPolicy) -> Result<Value> {
    let Receipt(mut row) = serde_json::from_slice(bytes)?;
    ensure!(
        row.get("type").is_none_or(|kind| kind == "sra-run"),
        "mismatched DDBJ run for {run}"
    );
    // The lookup URL alone cannot associate an anonymous response with
    // this run. check_run validates every supplied ID before recording any
    // evidence. Only then may a distribution inherit the run association.
    let identified = CatalogPolicy::RUN_FIELDS
        .iter()
        .any(|&key| row.get(key).is_some());
    if identified {
        policy.check_run(run, &row, false)?;
    }
    // Count advertised directories before decoding optional attributes.
    // A malformed unrelated item must not turn ambiguity into a lookup miss.
    if let Some(items) = row.get_mut("distribution").and_then(Value::as_array_mut) {
        let fastq =
            |item: &Value| item["type"] == "DataDownload" && item["encodingFormat"] == "FASTQ";
        for item in items.iter() {
            if !fastq(item) && CatalogPolicy::run_file(item) {
                policy.check_run(run, item, false)?;
            }
        }
        // Decode only the advertised FASTQ offer. Unrelated distributions
        // can use different URL schemas and supply no download locations.
        items.retain(fastq);
        ensure!(items.len() <= 1, "ambiguous DDBJ FASTQ directories");
        if let Some(item) = items
            .first()
            .filter(|item| identified || CatalogPolicy::run_file(item))
        {
            policy.check_run(run, item, false)?;
            // A recognized directory identifies the experiment even when
            // access fields are missing or the offer cannot serve files.
            if let Some(id) = item["contentUrl"]
                .as_str()
                .and_then(|url| experiment(url, run).ok())
            {
                policy.check_run(run, &serde_json::json!({"experiment_accession":id}), false)?;
            }
        }
    }
    Ok(row)
}

fn directory(bytes: &[u8], run: &str, policy: Option<&CatalogPolicy>) -> Result<String> {
    let entry: Entry = if let Some(policy) = policy {
        serde_json::from_value(check_entry(bytes, run, policy).context(Conflict)?)
    } else {
        serde_json::from_slice(bytes)
    }
    .context("invalid DDBJ entry")?;
    ensure!(
        entry.identifier == run
            && entry.kind == "sra-run"
            && entry.status == "public"
            && entry.accessibility == "public-access",
        "expected a public DDBJ sra-run for {run}"
    );
    let mut links = entry.distribution.into_iter().filter(|item| {
        item.kind.as_deref() == Some("DataDownload") && item.format.as_deref() == Some("FASTQ")
    });
    let first = links.next();
    ensure!(links.next().is_none(), "ambiguous DDBJ FASTQ directories");
    let url = first
        .and_then(|item| item.url)
        .context("no DDBJ FASTQ directory")?;
    experiment(&url, run)?;
    Ok(url)
}

fn experiment<'a>(url: &'a str, run: &str) -> Result<&'a str> {
    let path = url
        .strip_prefix(ROOT)
        .context("unsupported DDBJ FASTQ host or path")?;
    let mut parts = path.split('/');
    let group = parts.next().unwrap_or_default();
    let submission = parts.next().unwrap_or_default();
    let experiment = parts.next().unwrap_or_default();
    let accession = |s: &str, prefix: &str| {
        s.strip_prefix(prefix)
            .is_some_and(|n| (6..=12).contains(&n.len()) && n.bytes().all(|b| b.is_ascii_digit()))
    };
    ensure!(
        group.len() == 6
            && submission.starts_with(group)
            && accession(submission, "DRA")
            && accession(experiment, "DRX")
            && parts.next() == Some("")
            && parts.next().is_none(),
        "invalid DDBJ FASTQ directory for {run}"
    );
    Ok(experiment)
}

pub(super) fn layout(run: &str, names: &[String]) -> Result<()> {
    ensure!(
        names == [format!("{run}.fastq.bz2")]
            || names == [format!("{run}_1.fastq.bz2"), format!("{run}_2.fastq.bz2")],
        "missing, extra or ambiguous DDBJ FASTQ files for {run}"
    );
    Ok(())
}

// Accept a static Apache index. Text in comments, scripts or templates
// cannot supply a missing mate. Reject malformed or nested inactive blocks.
fn next_anchor<'a>(html: &mut &'a str) -> Result<Option<&'a str>> {
    let mut inactive: Option<&str> = None;
    while let Some((_, start)) = html.split_once('<') {
        if let Some(comment) = start.strip_prefix("!--") {
            (_, *html) = comment
                .split_once("-->")
                .context("truncated DDBJ comment")?;
            continue;
        }
        let (tag, rest) = start.split_once('>').context("truncated DDBJ tag")?;
        *html = rest;
        // A literal '>' inside a quoted attribute is not a tag boundary.
        // Apache indexes escape markup. Reject ambiguous tags outright.
        let mut quote = None;
        for byte in tag.bytes() {
            if quote == Some(byte) {
                quote = None;
            } else if quote.is_none() && matches!(byte, b'\'' | b'"') {
                quote = Some(byte);
            }
        }
        ensure!(quote.is_none() && !tag.contains('<'), "invalid DDBJ tag");
        if let Some(closing) = tag.strip_prefix('/') {
            if inactive.is_some_and(|name| name.eq_ignore_ascii_case(closing.trim_ascii_end())) {
                inactive = None;
            }
        } else {
            let end = tag
                .find(|c: char| c.is_ascii_whitespace() || c == '/')
                .unwrap_or(tag.len());
            let (name, attrs) = tag.split_at(end);
            match name.to_ascii_lowercase().as_str() {
                "a" if inactive.is_none() => return Ok(Some(attrs.trim_ascii_start())),
                "script" | "style" | "title" | "textarea" | "template" | "iframe" | "noscript"
                | "noembed" | "noframes" | "xmp" | "plaintext" => {
                    ensure!(inactive.is_none(), "nested inactive DDBJ markup");
                    inactive = Some(name);
                }
                _ => {}
            }
        }
    }
    ensure!(inactive.is_none(), "truncated DDBJ markup");
    Ok(None)
}

// Apache autoindex links are quoted basenames. Never follow arbitrary links,
// including parent, sort, absolute, escaped and relative-path references.
fn links(mut html: &str, run: &str) -> Result<Vec<String>> {
    let mut names = Vec::new();
    while let Some(mut attrs) = next_anchor(&mut html)? {
        let mut seen_href = false;
        while !attrs.is_empty() && attrs != "/" {
            // Apache uses simple attribute names separated by HTML spaces.
            // A slash or non-ASCII space must not hide or invent an href.
            let end = attrs
                .find(|c: char| c.is_ascii_whitespace() || c == '=')
                .unwrap_or(attrs.len());
            let (key, rest) = attrs.split_at(end);
            ensure!(
                !key.is_empty()
                    && key
                        .bytes()
                        .all(|b| b.is_ascii_alphanumeric() || b"-_:".contains(&b)),
                "invalid DDBJ attribute"
            );
            let href = key.eq_ignore_ascii_case("href");
            attrs = rest.trim_ascii_start();
            let Some(value) = attrs.strip_prefix('=') else {
                // A boolean attribute such as download has no value.
                ensure!(!href, "missing DDBJ href");
                continue;
            };
            let value = value.trim_ascii_start();
            let quote = value
                .chars()
                .next()
                .filter(|c| matches!(c, '\'' | '"'))
                .context("invalid DDBJ link")?;
            let (target, rest) = value[1..]
                .split_once(quote)
                .context("unterminated DDBJ link")?;
            ensure!(
                rest.is_empty()
                    || rest == "/"
                    || rest.starts_with(|c: char| c.is_ascii_whitespace()),
                "invalid DDBJ attribute separator"
            );
            attrs = rest.trim_ascii_start();
            if !href {
                continue;
            }
            ensure!(!seen_href, "duplicate DDBJ href");
            seen_href = true;
            // An escape can hide even a digit of the accession. Reject it
            // before filtering by run, without interpreting remote paths.
            let path = target.split(['?', '#']).next().unwrap();
            ensure!(
                !path.contains(['%', '&', '\t', '\r', '\n']),
                "ambiguous encoded DDBJ link"
            );
            // A longer adjacent run can share this prefix. It cannot
            // disambiguate another occurrence later in the same link.
            if target
                .split(run)
                .skip(1)
                .any(|suffix| !suffix.starts_with(|c: char| c.is_ascii_digit()))
            {
                names.push(target.to_owned());
                ensure!(names.len() <= 2, "extra or duplicate DDBJ links for {run}");
            }
        }
    }
    names.sort();
    if !names.is_empty() {
        layout(run, &names)?;
    }
    Ok(names)
}

// A well-formed index without this run permits provider fallback. A
// malformed index or conflicting links for the run cannot establish layout.
fn files(html: &str, run: &str, catalog: bool) -> Result<Vec<String>> {
    let found = links(html, run);
    let names = if catalog {
        found.context(Conflict)?
    } else {
        found?
    };
    ensure!(
        !names.is_empty(),
        "missing, extra or ambiguous DDBJ FASTQ files for {run}"
    );
    Ok(names)
}

pub(super) fn lookup(
    run: &str,
    timeout: Duration,
    policy: Option<&CatalogPolicy>,
) -> Result<Offer> {
    let start = Instant::now();
    let url = format!("https://ddbj.nig.ac.jp/search/api/entries/sra-run/{run}");
    let bytes = http::get(&url, 1 << 20, timeout).context("DDBJ run lookup failed")?;
    let dir = directory(&bytes, run, policy)?;
    let time = timeout
        .checked_sub(start.elapsed())
        .context("DDBJ lookup timed out")?;
    let bytes = http::get(&dir, 2 << 20, time).context("DDBJ directory lookup failed")?;
    let files = files(std::str::from_utf8(&bytes)?, run, policy.is_some())?
        .into_iter()
        .map(|name| {
            let url = format!("{dir}{name}");
            (
                name,
                Archive {
                    urls: vec![url],
                    expected: None,
                },
            )
        })
        .collect();
    Ok(Offer {
        files,
        record: Vec::new(),
        tax_id: None,
    })
}

fn sha256(path: &Path) -> Result<String> {
    let mut hash = Sha256::new();
    io::copy(&mut File::open(path)?, &mut hash)?;
    Ok(format!("{:x}", hash.finalize()))
}

// Only the first file of a pair can finish before a later transfer fails.
// This record is never an offline hit. Require the current directory, a
// fresh strong ETag and the same local bytes that passed stream validation.
pub(super) struct Mate {
    pub len: u64,
    pub sha256: String,
    tag: String,
}

impl Mate {
    pub fn confirmed(&self, sample: &http::Sample) -> bool {
        self.len == sample.total && sample.tag.as_ref() == Some(&self.tag)
    }
}

pub(super) fn pending_mate(dir: &Path, offer: &Offer) -> Result<Option<Mate>> {
    let [(name, archive), _] = offer.files.as_slice() else {
        return Ok(None);
    };
    let record = dir.join(PROGRESS);
    if !matches!(regular_size(&record)?, Some(1..=4096)) {
        return Ok(None);
    }
    type Saved = (String, String, u64, String);
    let Ok((url, tag, len, hash)) = serde_json::from_slice::<Saved>(&fs::read(record)?) else {
        return Ok(None);
    };
    let path = dir.join(name);
    if url != archive.urls[0]
        || len == 0
        || regular_size(&path)? != Some(len)
        || sha256(&path)? != hash
    {
        return Ok(None);
    }
    Ok(Some(Mate {
        len,
        sha256: hash,
        tag,
    }))
}

pub(super) fn validate(path: &Path, expected: &str) -> Result<()> {
    ensure!(
        sha256(path)? == expected,
        "DDBJ partial changed during download"
    );
    let mut decoder = bzip2::read::MultiBzDecoder::new(File::open(path)?);
    let mut first = [0];
    let decoded = decoder
        .read_exact(&mut first)
        .and_then(|_| io::copy(&mut decoder, &mut io::sink()));
    match decoded {
        Ok(n) if first[0] == b'@' && n > 0 => Ok(()),
        Ok(_) => Err(anyhow::anyhow!("expected DDBJ FASTQ data").context(http::Remote)),
        Err(e)
            if e.raw_os_error().is_none()
                && matches!(
                    e.kind(),
                    io::ErrorKind::InvalidInput | io::ErrorKind::UnexpectedEof
                ) =>
        {
            Err(anyhow::Error::from(e)
                .context("invalid DDBJ bzip2 stream or CRC")
                .context(http::Remote))
        }
        Err(e) => Err(e.into()),
    }
}

pub(super) fn cached(dir: &Path, run: &str) -> Result<Option<Resolved>> {
    let marker = dir.join(MARKER);
    if !matches!(regular_size(&marker)?, Some(1..=4096)) {
        return Ok(None);
    }
    let Ok(saved) = serde_json::from_slice::<Vec<(String, u64, String)>>(&fs::read(marker)?) else {
        return Ok(None);
    };
    let names: Vec<_> = saved.iter().map(|(name, _, _)| name.clone()).collect();
    if layout(run, &names).is_err() {
        return Ok(None);
    }
    for (name, len, hash) in saved {
        let path = dir.join(name);
        if len == 0 || regular_size(&path)? != Some(len) || sha256(&path)? != hash {
            eprintln!("mintx: cached DDBJ FASTQ for {run} failed verification, refreshing");
            return Ok(None);
        }
    }
    eprintln!("mintx: verified cached DDBJ FASTQ for {run}");
    Ok(Some(Resolved {
        path: dir.join(&names[0]),
        right: names.get(1).map(|name| dir.join(name)),
        genetic_code: taxonomy::cached_code(dir, run, None),
    }))
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;
    const RUN: &str = "DRR016127";

    fn files(html: &str, run: &str) -> Result<Vec<String>> {
        super::files(html, run, false)
    }

    #[test]
    fn only_public_dra_directory_for_this_run() {
        let dir = format!("{ROOT}DRA001/DRA001688/DRX014496/");
        let entry = json!({"identifier":RUN, "type":"sra-run", "status":"public", "accessibility":"public-access",
            "distribution":[{"type":"DataDownload","encodingFormat":"FASTQ","contentUrl":dir}]});
        let parse = |v: &serde_json::Value| directory(v.to_string().as_bytes(), RUN, None);
        assert_eq!(parse(&entry).unwrap(), dir);
        for (field, wrong) in [
            ("identifier", "DRR016128"),
            ("status", "private"),
            ("accessibility", "controlled-access"),
            ("type", "sra-experiment"),
        ] {
            let mut other = entry.clone();
            other[field] = json!(wrong);
            assert!(parse(&other).is_err());
        }
        for (from, to) in [
            ("https:", "http:"),
            ("ddbj.nig.ac.jp", "ddbj.nig.ac.jp.evil.invalid"),
            ("ddbj.nig.ac.jp", "user@ddbj.nig.ac.jp"),
            ("/public/", "/private/"),
            ("/DRA001/", "/DRA002/"),
            ("DRA001688", "DRA001/../DRA001688"),
            ("DRX014496", "%2fDRX014496"),
            ("DRX014496/", "DRX014496?url=/"),
            ("DRX014496/", "DRX014496"),
            ("DRX014496/", "DRX014496/extra/"),
        ] {
            let mut other = entry.clone();
            other["distribution"][0]["contentUrl"] = json!(dir.replace(from, to));
            assert!(parse(&other).is_err(), "{to}");
        }
        let mut other = entry.clone();
        other["distribution"]
            .as_array_mut()
            .unwrap()
            .push(entry["distribution"][0].clone());
        assert!(parse(&other).is_err());
    }

    #[test]
    fn distribution_identity_requires_its_own_run_or_a_matching_parent() {
        let dir = format!("{ROOT}DRA001/DRA001688/DRX014496/");
        let mut entry = json!({"type":"sra-run","status":"public","accessibility":"public-access",
            "sample_accession":"SAMD7","distribution":[{"type":"DataDownload",
            "encodingFormat":"FASTQ","contentUrl":dir,"sample_accession":"SAMD8"}]});
        let parse =
            |row: &Value, policy| directory(row.to_string().as_bytes(), RUN, policy).unwrap_err();
        let policy = CatalogPolicy::default();
        // An anonymous file cannot identify itself by a directory alone.
        assert!(!parse(&entry, Some(&policy)).is::<Conflict>());
        entry["distribution"][0]["run_accession"] = json!(RUN);
        assert!(!parse(&entry, Some(&policy)).is::<Conflict>());
        // The file now constrains the RUN, but cannot lend its ID to the
        // parent or authorize transfer without the required identifier.
        assert!(parse(&entry, None)
            .to_string()
            .contains("invalid DDBJ entry"));
        let check = |row| policy.check_run(RUN, &row, false);
        assert!(check(json!({"sample_accession":"SAMD7"})).is_err());
        assert!(check(json!({"experiment_accession":"DRX014497"})).is_err());
        check(json!({"sample_accession":"SAMD8","experiment_accession":"DRX014496"})).unwrap();
        entry["distribution"][0]["run_accession"] = json!("DRR016128");
        assert!(parse(&entry, Some(&policy)).is::<Conflict>());
    }

    #[test]
    fn conflicting_entry_and_distribution_keys_fail_before_url_selection() {
        let entry = r#"{"identifier":"DRR016127","type":"sra-run","status":"public",
            "accessibility":"public-access","other":{"key":1},"distribution":[
            {"type":"DataDownload","encodingFormat":"FASTQ","extra":true,
             "contentUrl":"https://ddbj.nig.ac.jp/public/ddbj_database/dra/fastq/DRA001/DRA001688/DRX014496/"}]}"#;
        assert!(directory(entry.as_bytes(), RUN, None).is_ok());
        for (key, conflict) in [
            ("identifier", r#""identifier":"DRR999999""#),
            ("type", r#""type":"sra-study""#),
            ("status", r#""st\u0061tus":"private""#),
            ("accessibility", r#""accessibility":"controlled-access""#),
            ("distribution", r#""distribution":[]"#),
            ("encodingFormat", r#""type":"Other""#),
            ("encodingFormat", r#""encodingFormat":"SRA""#),
            ("contentUrl", r#""contentUrl":"https://other.invalid/""#),
        ] {
            let field = format!(r#""{key}":"#);
            let ambiguous = entry.replacen(&field, &format!("{conflict},{field}"), 1);
            assert!(
                directory(ambiguous.as_bytes(), RUN, None).is_err(),
                "{conflict}"
            );
        }
        let url = directory(entry.as_bytes(), RUN, None).unwrap();
        let array = format!(r#"["DataDownload","FASTQ","{url}"]"#);
        let (prefix, _) = entry.split_once('[').unwrap();
        assert!(directory(format!("{prefix}[{array}]}}").as_bytes(), RUN, None).is_err());
    }

    #[test]
    fn quoted_markup_cannot_supply_a_mate() {
        let left = r#"<a href="DRR016127_1.fastq.bz2">1</a>"#;
        for fake in [
            r#"<span title="><a href='DRR016127_2.fastq.bz2'>"></span>"#,
            r#"<span title='><a href="DRR016127_2.fastq.bz2">'></span>"#,
            r#"<span title="><a href='DRR016127_2.fastq.bz2'>"#,
        ] {
            assert!(files(&format!("{left}{fake}"), RUN).is_err(), "{fake}");
        }
    }

    #[test]
    fn listing_excludes_comments_and_rejects_encoded_orphans() {
        let left = r#"<a href="DRR016127_1.fastq.bz2">1</a>"#;
        let right = r#"<a href="DRR016127_2.fastq.bz2">2</a>"#;
        let pair = format!("{left}{right}");
        for orphan in ["DRR01612%37.fastq.bz2", "DRR01612&#55;.fastq.bz2"] {
            let html = format!(r#"{pair}<a href="{orphan}">extra</a>"#);
            assert!(files(&html, RUN).is_err(), "{orphan}");
        }
        assert!(files(&format!("{left}<!-- {right} -->"), RUN).is_err());
        assert!(files(&format!("<!-- {pair} -->"), RUN).is_err());
        assert!(files(&format!("{pair}<!-- {right}"), RUN).is_err());
        for tag in ["script", "STYLE", "title", "template", "textarea"] {
            let inactive = format!("<{tag}>{right}</{tag}>");
            assert!(files(&format!("{left}{inactive}"), RUN).is_err(), "{tag}");
            assert_eq!(
                files(&format!("{inactive}{pair}"), RUN).unwrap(),
                ["DRR016127_1.fastq.bz2", "DRR016127_2.fastq.bz2"]
            );
        }
        assert_eq!(
            files(&format!("<!-- {right} -->\n{pair}"), RUN).unwrap(),
            ["DRR016127_1.fastq.bz2", "DRR016127_2.fastq.bz2"]
        );
    }

    #[test]
    fn malformed_attributes_cannot_hide_or_invent_run_links() {
        let left = r#"<a href="DRR016127_1.fastq.bz2">"#;
        let right = "<A\x0chReF\t= 'DRR016127_2.fastq.bz2'>";
        let pair = format!("{left}{right}");
        assert!(files(&pair, RUN).is_ok());
        for attrs in ["/href", " download/href", " title='text'href"] {
            let html = format!(r#"{pair}<a{attrs}="{RUN}.fastq.bz2">"#);
            assert!(files(&html, RUN).is_err(), "{attrs}");
        }
        for attrs in [
            " data\u{a0}href",
            " \u{2003}href",
            " href\u{a0}",
            " download\x0bhref",
        ] {
            let html = format!(r#"{left}<a{attrs}="{RUN}_2.fastq.bz2">"#);
            assert!(files(&html, RUN).is_err(), "{attrs}");
        }
    }

    #[test]
    fn apache_links_must_be_unambiguous_basenames() {
        let first = format!("{RUN}_1.fastq.bz2");
        let second = format!("{RUN}_2.fastq.bz2");
        let single = format!("{RUN}.fastq.bz2");
        let parse = |names: &[&str]| {
            let html: String = names
                .iter()
                .map(|n| format!("<a href=\"{n}\">{first}</a>"))
                .collect();
            files(&html, RUN)
        };
        assert_eq!(
            parse(&[&second, &first]).unwrap(),
            [first.clone(), second.clone()]
        );
        assert_eq!(
            parse(&["../", &single, "DRR0161271.fastq.bz2"]).unwrap(),
            std::slice::from_ref(&single)
        );
        let (single, first, second) = (single.as_str(), first.as_str(), second.as_str());
        let orphan = format!(r#"<a download href="{single}">orphan</a>"#);
        let mixed = format!(r#"<a href="{first}"><a href="{second}">{orphan}"#);
        assert!(files(&mixed, RUN).is_err());
        assert_eq!(files(&orphan, RUN).unwrap(), [single]);
        assert!(files(&format!(r#"<a href="{first}" href="{second}">"#), RUN).is_err());
        for names in [
            &[first][..],
            &[second],
            &[single, first],
            &[first, first],
            &[first, second, single],
            &[second, first, first],
        ] {
            assert!(parse(names).is_err());
        }
        for invalid in [
            format!("../{single}"),
            format!("{RUN}1/../{single}"),
            format!("{RUN}1/{RUN}2/../../{RUN}_3.fastq.bz2"),
            format!("{single}?dl=1"),
            format!("https://other.invalid/{single}"),
            format!("{RUN}%2e%2e.fastq.bz2"),
            format!("{RUN}_3.fastq.bz2"),
            format!("{RUN}_orphan.fastq.bz2"),
        ] {
            assert!(parse(&[&invalid]).is_err());
            assert!(parse(&[first, second, &invalid]).is_err());
        }
        assert!(files(&format!(r#"<a data-href="{single}">{single}</a>"#), RUN).is_err());
    }
}
