//! Offline workflow integration. The curl override prevents provider fallback.
use serde_json::{json, Value};
use std::{fs, path::Path, process::Command};
use tempfile::TempDir;

pub fn cli(d: &Path, args: &[&str], ok: bool) -> String {
    let out = Command::new(env!("CARGO_BIN_EXE_mintx"))
        .arg("workflow")
        .args(args)
        .current_dir(d)
        .env("MINTX_CURL", d.join("no-network"))
        .env("MINTX_VDB_LIBRARY", d.join("test-vdb"))
        .env("PATH", d)
        .output()
        .unwrap();
    let err = String::from_utf8(out.stderr).unwrap();
    assert_eq!(out.status.success(), ok, "{args:?}: {err}");
    assert!(!err.contains("panicked"), "{err}");
    err
}
pub fn get(d: &Path, name: &str) -> String {
    fs::read_to_string(d.join(name)).unwrap()
}
pub fn data(d: &Path, name: &str) -> Value {
    serde_json::from_str(&get(d, name)).unwrap()
}
pub fn write(d: &Path, name: &str, value: Value) {
    fs::write(d.join(name), value.to_string()).unwrap()
}
pub fn sequence() -> String {
    let mut seed = 555u32;
    let mut seq = "ATG".to_string();
    while seq.len() < 600 {
        let mut codon = String::new();
        for _ in 0..3 {
            seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
            codon.push(b"ACGT"[(seed >> 30) as usize] as char);
        }
        if !matches!(&*codon, "TAG" | "TAA" | "TGA") {
            seq += &codon
        }
    }
    seq + "TAA"
}
pub fn sample(d: &Path, name: &str, tax: u32, read: &str) {
    write(
        d,
        &format!("{name}.json"),
        json!({"sample":name,"library_type":"bulk-rna","taxid":tax,
        "library":"lib","layout":"SE","runs":[{"id":"r","left":read}]}),
    );
}
pub fn fixture() -> TempDir {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    let seq = sequence();
    let mut fq = String::new();
    for i in 0..=seq.len() - 100 {
        fq += &format!("@r{i}\n{}\n+\n{}\n", &seq[i..i + 100], "I".repeat(100));
    }
    fs::write(d.join("a.fq"), fq.repeat(2)).unwrap();
    fs::write(d.join("b.fq"), fq).unwrap();
    sample(d, "a", 42, "a.fq");
    sample(d, "b", 42, "b.fq");
    fs::write(d.join("catalog.fa"), format!(">t2\n{seq}\n>t1\n{seq}\n")).unwrap();
    tmp
}
pub fn batch(d: &Path, extra: &[&str], ok: bool) -> String {
    let mut args = vec![
        "run",
        "--organism",
        "eukaryote",
        "--genetic-code",
        "1",
        "-t",
        "1",
        "-o",
        "batch",
    ];
    args.extend(extra);
    cli(d, &args, ok)
}
