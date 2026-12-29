//! Metadata selection, public cache validation and archive resolution.
mod workflow_support;

use serde_json::{json, Value};
use std::{fs, io::Write, path::Path};
use workflow_support::*;

const META:&str="run_accession\ttax_id\tlibrary_strategy\tlibrary_source\tlibrary_selection\tlibrary_layout\tinstrument_platform\tbase_count\tleft\n";

fn gzip(d: &Path, name: &str) -> Vec<u8> {
    let mut enc = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
    enc.write_all(&fs::read(d.join(name)).unwrap()).unwrap();
    enc.finish().unwrap()
}

fn ena_report(gz: &[u8], taxid: u32) -> Value {
    json!([{"run_accession":"ERR123456","tax_id":taxid.to_string(),"library_layout":"SINGLE",
        "fastq_bytes":gz.len().to_string(),"fastq_md5":format!("{:x}",md5::compute(gz)),
        "fastq_ftp":"ftp.sra.ebi.ac.uk/vol1/fastq/ERR123/ERR123456/ERR123456.fastq.gz"}])
}

fn ena_cache(d: &Path) -> std::path::PathBuf {
    let cache = d.join("cache/ena/ERR123456");
    fs::create_dir_all(&cache).unwrap();
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        for dir in [&*cache, cache.parent().unwrap()] {
            fs::set_permissions(dir, fs::Permissions::from_mode(0o700)).unwrap();
        }
    }
    let gz = gzip(d, "b.fq");
    fs::write(cache.join("ERR123456.fastq.gz"), &gz).unwrap();
    write(&cache, "filereport.json", ena_report(&gz, 43));
    cache
}

#[test]
fn frozen_ranking_and_verified_public_cache() {
    let tmp = fixture();
    let d = tmp.path();
    let rows = [
        "ERR3\t42\tRNA-Seq\tTRANSCRIPTOMIC\tcDNA\tSINGLE\tILLUMINA\t1000\ta.fq",
        "ERR1\t42\tRNA-Seq\tTRANSCRIPTOMIC\tcDNA\tSINGLE\tILLUMINA\t1000\tb.fq",
        "ERR2\t42\tWGS\tGENOMIC\tRANDOM\tSINGLE\tILLUMINA\t9000000000\t",
        "ERR123456\t43\tRNA-Seq\tTRANSCRIPTOMIC\tcDNA\tSINGLE\tILLUMINA\t2000\t",
        "ERR4\t42\tRNA-Seq\tTRANSCRIPTOMIC\tcDNA\tPAIRED\tILLUMINA\t9000000000\ta.fq",
    ];
    fs::write(d.join("runs.tsv"), format!("{META}{}\n", rows.join("\n"))).unwrap();
    cli(d, &["metadata", "--input", "runs.tsv", "-o", "rank"], true);
    assert_eq!(data(d, "rank/selection.json"), json!([]));
    let tab = get(d, "rank/runs.tsv");
    assert!(tab.lines().nth(1).unwrap().contains("ERR1"));
    assert!(tab.contains("Q30=unknown") && tab.contains("strategy,source"));
    assert!(tab
        .lines()
        .any(|r| r.contains("ERR4") && r.contains("missing_fastq_mate")));
    fs::write(d.join("q.tsv"), "run_accession\tq30_fraction\nERR3\t0.9\n").unwrap();
    cli(
        d,
        &[
            "metadata",
            "--input",
            "runs.tsv",
            "--quality",
            "q.tsv",
            "--select",
            "1",
            "-o",
            "picked",
        ],
        true,
    );
    let selected = data(d, "picked/selection.json");
    assert_eq!(selected[0]["run"], "ERR3");
    assert_eq!(selected[1]["run"], "ERR123456");
    assert_eq!(selected.as_array().unwrap().len(), 2);
    ena_cache(d);
    assert!(batch(
        d,
        &[
            "--selection",
            "picked/selection.json",
            "--sra-cache",
            "cache"
        ],
        true
    )
    .contains("verified cached ENA"));
    assert_eq!(data(d, "batch/0002.input.json")["taxid"], 43);
    cli(
        d,
        &[
            "replay",
            "--manifest",
            "batch/0002.replay.json",
            "-o",
            "offline",
        ],
        true,
    );
    for bad in [
        rows[0].replace("ERR3", "../ERR3"),
        rows[0].replace("1000", "NaN"),
        format!("{}\n{}", rows[0], rows[0]),
    ] {
        fs::write(d.join("bad.tsv"), format!("{META}{bad}\n")).unwrap();
        cli(d, &["metadata", "--input", "bad.tsv", "-o", "no"], false);
        assert!(!d.join("no").exists());
    }
    cli(d, &["metadata", "--runs", "ERR1,ERR1", "-o", "no"], false);
}

const PUBLIC: [&str; 4] = ["--selection", "selected.json", "--sra-cache", "cache"];

#[test]
fn reordered_frozen_columns_normalize_and_rank_stably() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    let header = "tax_id\tignored\tlibrary_source\tsecondary_sample_accession\tstudy_accession\tinstrument_platform\tlibrary_strategy\trun_accession\tlibrary_layout\tsecondary_study_accession\tq30_fraction\tsample_accession\tread_count\tproject";
    let row = " 42 \tfoo\ttranscriptomic\t SAMN7 \tSRP5\tillumina\tRNA-Seq\t ERR2 \tpe\tPRJNA6\t0.90\tSRS1\t10000\tignored";
    let text = format!("{header}\r\n{row}\r\n{}", row.replace("ERR2", "ERR10"));
    fs::write(d.join("in.tsv"), &text).unwrap();
    fs::write(d.join("in.tsv.gz"), gzip(d, "in.tsv")).unwrap();
    let rank = |input: &str, out: &str, ok| {
        cli(
            d,
            &["metadata", "--input", input, "--select", "1", "-o", out],
            ok,
        )
    };
    rank("in.tsv.gz", "rank", true);
    let table = get(d, "rank/runs.tsv");
    let first = table.lines().nth(1).unwrap();
    assert_eq!(first, concat!(
        "SRP5\tPRJNA6\tSRS1\tSAMN7\tERR10\t42\t\t\t\t\tRNA-Seq\ttranscriptomic\t\tpe\tillumina\t10000\t\t\t0.90\t\t\tPRJNA6\tSAMN7\t42\t1\t49\t",
        "library=25 depth=3 (reads_x100) fields=3 Q30=18 missing=scientific_name,tissue_type,dev_stage,library_selection,sample_title,base_count\t\ttrue"
    ));
    assert_eq!(
        data(d, "rank/selection.json"),
        json!([{
            "run":"ERR10","taxid":42,"layout":"PE","left":null,"right":null,"bases":null
        }])
    );
    rank("rank/runs.tsv", "again", true);
    for name in ["runs.tsv", "selection.json"] {
        assert_eq!(
            get(d, &format!("rank/{name}")),
            get(d, &format!("again/{name}"))
        );
    }
    for bad in [
        text.replace("ignored\tlibrary", "tax_id\tlibrary"),
        text.replace("foo", "f\u{7f}oo"),
        format!("{text}\textra"),
        format!("{text}\n42\ttoo short"),
        format!("{text}\n{row}"),
    ] {
        fs::write(d.join("bad.tsv"), bad).unwrap();
        rank("bad.tsv", "bad", false);
        assert!(!d.join("bad").exists());
    }
}

#[test]
fn public_resolution_binds_taxon_provider_and_bytes_before_assembly() {
    let tmp = fixture();
    let d = tmp.path();
    let cache = ena_cache(d);
    let reads = cache.join("ERR123456.fastq.gz");
    let original = fs::read(&reads).unwrap();
    let mut resume = PUBLIC.to_vec();
    resume.push("--resume");
    write(
        d,
        "selected.json",
        json!([{"run":"ERR123456","taxid":43,"layout":"SE"}]),
    );
    write(&cache, "filereport.json", ena_report(&original, 44));
    assert!(batch(d, &PUBLIC, false).contains("provider TaxID 44"));
    assert!(!d.join("batch/0001.input.json").exists());
    assert!(!d.join("batch/0001").exists());
    write(&cache, "filereport.json", ena_report(&original, 43));
    write(
        &cache,
        "ena-taxonomy.json",
        json!({"run_accession":"ERR123456","tax_id":42,"geneticCode":1}),
    );
    assert!(batch(d, &resume, false).contains("provider TaxID 42"));
    fs::remove_file(cache.join("ena-taxonomy.json")).unwrap();
    batch(d, &resume, true);

    // Interrupt after publishing the resolved paths, before sample planning.
    fs::remove_file(d.join("batch/0001.replay.json")).unwrap();
    fs::remove_dir_all(d.join("batch/0001")).unwrap();
    let saved = data(d, "batch/0001.input.json");
    let recorded = saved["runs"][0]["left"].as_str().unwrap();
    assert!(same_file::is_same_file(recorded, &reads).unwrap());
    let mut redirected = saved.clone();
    redirected["runs"][0]["left"] = json!(d.join("a.fq"));
    write(d, "batch/0001.input.json", redirected);
    assert!(batch(d, &resume, false).contains("outside the selected run cache"));
    assert!(!d.join("batch/0001").exists());
    // Keep the child's exact cache path. The temp directory may use a symlink.
    write(d, "batch/0001.input.json", saved);
    let replacement = gzip(d, "a.fq");
    fs::write(&reads, &replacement).unwrap();
    let err = batch(d, &resume, false);
    assert!(err.contains("unverified public reads"), "{err}");
    assert_eq!(fs::read(&reads).unwrap(), replacement);
    assert!(!d.join("batch/0001").exists());
    fs::write(&reads, original).unwrap();
    batch(d, &resume, true);
    batch(d, &resume, true);
    assert_eq!(data(d, "batch/status.json")[0]["state"], "verified");
}

#[cfg(unix)]
#[test]
fn public_refresh_cannot_replace_another_jobs_local_fastq() {
    use std::os::unix::fs::PermissionsExt;
    let tmp = fixture();
    let d = tmp.path();
    let cache = ena_cache(d);
    let reads = cache.join("ERR123456.fastq.gz");
    let original = fs::read(&reads).unwrap();
    let replacement = gzip(d, "a.fq");
    assert_ne!(original, replacement);
    fs::remove_file(cache.join("filereport.json")).unwrap();
    write(d, "report", ena_report(&replacement, 43));
    fs::write(d.join("fresh.gz"), &replacement).unwrap();
    let wrapper = d.join("no-network");
    fs::write(
        &wrapper,
        r#"#!/bin/sh
for url do :; done
echo "$url" >> requests
case "$url" in
  */filereport*) /bin/cat report ;;
  */ERR123456.fastq.gz)
    case "$*" in
      *"--continue-at 0 "*) /bin/cat fresh.gz ;;
      *) printf 'HTTP/1.1 400 Bad Request\r\n\r\n' ;;
    esac ;;
  */tax-id/43) echo '{"taxId":43,"geneticCode":1}' ;;
  *) exit 22 ;;
esac
"#,
    )
    .unwrap();
    fs::set_permissions(&wrapper, fs::Permissions::from_mode(0o700)).unwrap();
    let public = json!({"run":"ERR123456","taxid":43,"layout":"SE"});
    write(
        d,
        "selected.json",
        json!([
            {"run":"ERR1","taxid":43,"layout":"SE","left":reads}, public
        ]),
    );
    assert!(batch(d, &PUBLIC, false).contains("overlaps batch input"));
    assert_eq!(data(d, "batch/status.json")[0]["state"], "completed");
    assert_eq!(fs::read(&reads).unwrap(), original);
    assert!(!d.join("requests").exists());
    assert!(!cache.join(".lock").exists());

    // Control: the same offline provider can actually install the new bytes.
    write(d, "only.json", json!([public]));
    cli(
        d,
        &[
            "run",
            "--selection",
            "only.json",
            "--sra-cache",
            "other",
            "--organism",
            "eukaryote",
            "--genetic-code",
            "1",
            "-t",
            "1",
            "-o",
            "separate",
        ],
        true,
    );
    assert_eq!(
        fs::read(d.join("other/ena/ERR123456/ERR123456.fastq.gz")).unwrap(),
        replacement
    );
    assert_eq!(fs::read(&reads).unwrap(), original);
}

#[cfg(unix)]
#[test]
fn replay_and_resume_reject_changed_indirect_vdb_bases() {
    use std::process::Command;

    let tmp = fixture();
    let d = tmp.path();
    let cc = Command::new("cc")
        .args(["-shared", "-fPIC", "tests/fixtures/vdb.c", "-o"])
        .arg(d.join("test-vdb"))
        .output()
        .unwrap();
    assert!(
        cc.status.success(),
        "{}",
        String::from_utf8_lossy(&cc.stderr)
    );
    let seq = sequence();
    let mut bases = seq.as_bytes()[..124].to_vec();
    bases[100..113].copy_from_slice(b"AGATCGGAAGAGC");
    bases.extend(b"NN");
    bases.extend(mintx_kmer::reverse_complement_sequence(
        &seq.as_bytes()[68..192],
    ));
    fs::write(d.join("bases"), &bases).unwrap();
    fs::write(d.join("local.sra"), "mixed").unwrap();
    fs::write(d.join("long.sra"), "long").unwrap();
    write(
        d,
        "long.json",
        json!({"sample":"long","library_type":"bulk-rna","taxid":42,
        "long":{"library":"L","platform":"ont-drna","runs":[{"id":"L","path":"long.sra"}]}}),
    );
    fs::write(
        d.join("archive.tsv"),
        format!("{META}ERR1\t42\tRNA-Seq\tTRANSCRIPTOMIC\tcDNA\tPE\tILLUMINA\t1000\tlocal.sra\n"),
    )
    .unwrap();
    cli(
        d,
        &[
            "metadata",
            "--input",
            "archive.tsv",
            "--select",
            "1",
            "-o",
            "picked",
        ],
        true,
    );
    for (flag, input, name, field, run) in [
        (
            "--selection",
            "picked/selection.json",
            "short",
            "runs",
            "ERR1",
        ),
        ("--manifest", "long.json", "long", "long_runs", "L"),
    ] {
        let mut args = vec![
            "run",
            flag,
            input,
            "--organism",
            "eukaryote",
            "--genetic-code",
            "1",
            "-l",
            "75",
            "-t",
            "1",
            "-o",
            name,
        ];
        cli(d, &args, true);
        let path = format!("{name}/0001.replay.json");
        let recorded = data(d, &path)["job"]["replay_sha256"][run].clone();
        assert_eq!(recorded.as_str().unwrap().len(), 64);
        assert_eq!(
            recorded,
            data(d, &format!("{name}/0001/summary.json"))["assembly"][field][0]["replay_sha256"]
        );
        let again = format!("{name}-again");
        cli(d, &["replay", "--manifest", &path, "-o", &again], true);
        if name == "short" {
            // Only the already clipped tail changes. Retained reads are identical.
            let mut clipped = bases.clone();
            clipped[123] = if clipped[123] == b'C' { b'A' } else { b'C' };
            fs::write(d.join("bases"), clipped).unwrap();
            let qc = &data(d, "short/0001/summary.json")["assembly"]["runs"][0];
            assert!(qc["adapter_bases"].as_u64().unwrap() > 0);
            let mut resume = args.clone();
            resume.push("--resume");
            assert!(cli(d, &resume, false).contains("decoded reads changed"));
            assert!(
                cli(d, &["replay", "--manifest", &path, "-o", "bad-qc"], false)
                    .contains("decoded reads changed")
            );
            assert!(!d.join("bad-qc").exists());
            fs::write(d.join("bases"), &bases).unwrap();
        }
        let mut changed = bases.clone();
        changed[10] = if changed[10] == b'A' { b'T' } else { b'A' };
        fs::write(d.join("bases"), changed).unwrap();
        assert!(cli(d, &["replay", "--manifest", &path, "-o", "bad"], false)
            .contains("decoded reads changed"));
        assert!(!d.join("bad").exists());
        args.push("--resume");
        assert!(cli(d, &args, false).contains("decoded reads changed"));
        fs::remove_file(d.join(path)).unwrap();
        assert!(cli(d, &args, false).contains("decoded reads changed"));
        fs::write(d.join("bases"), &bases).unwrap();
        cli(d, &args, true);
    }
}

#[cfg(unix)]
#[test]
fn portal_queries_are_bounded_and_check_returned_identifiers() {
    use std::os::unix::fs::PermissionsExt;
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    let wrapper = d.join("no-network");
    fs::write(
        &wrapper,
        r#"#!/bin/sh
set -eu
for url do :; done
printf '%s\n' "$url" >request
/bin/cat response
"#,
    )
    .unwrap();
    fs::set_permissions(wrapper, fs::Permissions::from_mode(0o700)).unwrap();
    let fields = concat!(
        "study_accession,secondary_study_accession,sample_accession,secondary_sample_accession,",
        "run_accession,tax_id,scientific_name,tissue_type,dev_stage,sample_title,library_strategy,",
        "library_source,library_selection,library_layout,instrument_platform,read_count,base_count"
    );
    let row="PRJNA77\tSRP3\tSRS100\tSAMN100\tSRR1\t42\tPlant\tleaf\tseedling\tbulk\tRNA-Seq\tTRANSCRIPTOMIC\tPolyA\tSINGLE\tILLUMINA\t100\t5000";
    fs::write(
        d.join("response"),
        format!("{}\n{row}\n", fields.replace(',', "\t")),
    )
    .unwrap();
    fs::write(d.join("ids"), "SRR1\n").unwrap();
    for (option, value, filter) in [
        ("--runs", "SRR1", "run_accession%3D%22SRR1%22"),
        ("--run-list", "ids", "run_accession%3D%22SRR1%22"),
        (
            "--project",
            "PRJNA77",
            "study_accession%3D%22PRJNA77%22%20OR%20secondary_study_accession%3D%22PRJNA77%22",
        ),
        ("--taxid", "42", "tax_eq%2842%29"),
    ] {
        let dest = &option[2..];
        cli(
            d,
            &["metadata", option, value, "--select", "1", "-o", dest],
            true,
        );
        let request = get(d, "request");
        assert!(request.ends_with(&format!(
            "result=read_run&query={filter}&fields={fields}&format=tsv&limit=0\n"
        )));
        assert!(get(d, &format!("{dest}/runs.tsv")).contains("\tPRJNA77\tSAMN100\t42\t"));
        assert_eq!(data(d, &format!("{dest}/selection.json"))[0]["run"], "SRR1");
    }
    let error = cli(d, &["metadata", "--runs", "SRR1,ERR2", "-o", "bad"], false);
    assert!(error.contains("missing ENA runs") && error.contains("ERR2"));
    cli(d, &["metadata", "--taxid", "43", "-o", "bad"], false);
    fs::write(d.join("response"), "<html>service unavailable</html>").unwrap();
    cli(d, &["metadata", "--project", "PRJNA77", "-o", "bad"], false);
    assert!(!d.join("bad").exists());
}

#[cfg(unix)]
#[test]
fn saturation_rejects_different_decoded_prefixes() {
    let tmp = fixture();
    let d = tmp.path();
    let fixture = fs::read_to_string("tests/fixtures/vdb.c").unwrap();
    let source = d.join("drift.c");
    fs::write(&source, fixture.replace("\"longdrift\"", "\"drift\"")).unwrap();
    assert!(std::process::Command::new("cc")
        .args(["-shared", "-fPIC"])
        .arg(source)
        .arg("-o")
        .arg(d.join("test-vdb"))
        .status()
        .unwrap()
        .success());
    let mut bases = sequence().into_bytes();
    bases[3] = b'C';
    fs::write(d.join("bases"), &bases[..250]).unwrap();
    fs::write(d.join("in.sra"), "mixed").unwrap();
    let mut m = data(d, "a.json");
    m["layout"] = json!("PE");
    m["runs"][0]["left"] = json!("in.sra");
    write(d, "in.json", m);
    let mut args = [
        "saturation",
        "--manifest",
        "in.json",
        "--depths",
        "7,12",
        "-l",
        "75",
        "-t",
        "1",
        "-o",
        "stable",
    ];
    cli(d, &args, true);
    assert!(get(d, "stable/curve.tsv").contains("7\t6\t"));
    fs::write(d.join("in.sra"), "drift").unwrap();
    args[10] = "bad";
    let err = cli(d, &args, false);
    assert!(err.contains("prefix changed"), "{err}");
    assert!(!d.join("bad").exists());
}

#[cfg(unix)]
#[test]
fn fresh_ddbj_taxid_survives_failed_code_lookup() {
    ddbj_with_ena(false);
}

#[cfg(unix)]
#[test]
fn failed_ena_transfer_still_binds_taxid_for_ddbj() {
    ddbj_with_ena(true);
}

#[cfg(unix)]
fn ddbj_with_ena(offer: bool) {
    use std::os::unix::fs::PermissionsExt;
    let tmp = fixture();
    let d = tmp.path();
    if offer {
        let report = ena_report(&gzip(d, "b.fq"), 3702)
            .to_string()
            .replace("ERR123456", "DRR016127");
        fs::write(d.join("offer"), report).unwrap();
    }
    let mut enc = bzip2::write::BzEncoder::new(Vec::new(), bzip2::Compression::fast());
    enc.write_all(&fs::read(d.join("b.fq")).unwrap()).unwrap();
    fs::write(d.join("reads.bz2"), enc.finish().unwrap()).unwrap();
    let wrapper = d.join("no-network");
    fs::write(&wrapper,r#"#!/bin/sh
for url do :; done
echo "$url" >> requests
case "$url" in
  */search/api/entries/sra-run/DRR016127)
    echo '{"identifier":"DRR016127","type":"sra-run","status":"public","accessibility":"public-access","distribution":[{"type":"DataDownload","encodingFormat":"FASTQ","contentUrl":"https://ddbj.nig.ac.jp/public/ddbj_database/dra/fastq/DRA001/DRA001688/DRX014496/"}]}' ;;
  */DRX014496/) echo '<a href="DRR016127.fastq.bz2">reads</a>' ;;
  *.fastq.bz2)
    case "$*" in
      *"--continue-at 0 "*)
        size=$(( $(/usr/bin/wc -c < reads.bz2) + 0 ))
        printf 'HTTP/1.1 200 OK\r\nContent-Length: %s\r\nETag: "v1"\r\n\r\n' "$size"
        /bin/cat reads.bz2 ;;
      *) printf 'HTTP/1.1 400 Bad Request\r\n\r\n' ;;
    esac ;;
  */filereport*fields=run_accession,library_layout*) [ -f offer ] || exit 22; /bin/cat offer ;;
  */filereport*fields=run_accession,tax_id*) [ ! -f offer ] || exit 22; echo '[{"run_accession":"DRR016127","tax_id":"3702"}]' ;;
  */tax-id/3702) exit 22 ;;
  *) exit 22 ;;
esac
"#).unwrap();
    fs::set_permissions(&wrapper, fs::Permissions::from_mode(0o700)).unwrap();
    write(
        d,
        "selected.json",
        json!([{"run":"DRR016127","taxid":42,"layout":"SE"}]),
    );
    let err = batch(d, &PUBLIC, false);
    assert!(get(d, "requests").contains("/tax-id/3702"), "{err}");
    assert!(err.contains("provider TaxID 3702"), "{err}");
    assert!(!d.join("batch/0001.input.json").exists() && !d.join("batch/0001").exists());
    let mut resume = PUBLIC.to_vec();
    resume.push("--resume");
    let calls = get(d, "requests");
    assert!(batch(d, &resume, false).contains("provider TaxID 3702"));
    assert_eq!(get(d, "requests"), calls);
    write(
        d,
        "corrected.json",
        json!([{"run":"DRR016127","taxid":3702,"layout":"SE"}]),
    );
    let mut corrected = vec![
        "run",
        "--selection",
        "corrected.json",
        "--sra-cache",
        "cache",
        "--organism",
        "eukaryote",
        "--genetic-code",
        "1",
        "-t",
        "1",
        "-o",
        "corrected",
    ];
    cli(d, &corrected, true);
    assert_eq!(get(d, "requests"), calls);
    // Even a non-chosen provider may have a usable run taxon.
    let report = ena_report(&gzip(d, "b.fq"), 99)
        .to_string()
        .replace("ERR123456", "DRR016127");
    fs::write(d.join("cache/ena/DRR016127/filereport.json"), report).unwrap();
    corrected.push("--resume");
    assert!(cli(d, &corrected, false).contains("provider TaxID 99"));
    assert_eq!(get(d, "requests"), calls);
}

#[test]
fn species_ranking_follows_merged_strains_and_excludes_unresolved_taxa() {
    let tmp = fixture();
    let d = tmp.path();
    fs::write(d.join("nodes.dmp"),"1|1|no rank||||1|0|\n42|1|species||||1|0|\n43|42|strain||||1|0|\n44|42|subspecies||||1|0|\n").unwrap();
    fs::write(d.join("merged.dmp"), "45|44|\n").unwrap();
    let mut tsv = META.to_string();
    for (run, taxid, bases) in [
        (1, 43, 1000),
        (2, 45, 50000000),
        (3, 1, 400000000),
        (4, 9000, 200000000),
    ] {
        tsv.push_str(&format!(
            "ERR{run}\t{taxid}\tRNA-Seq\tTRANSCRIPTOMIC\tcDNA\tSINGLE\tILLUMINA\t{bases}\ta.fq\n"
        ));
    }
    fs::write(d.join("meta.tsv"), tsv).unwrap();
    cli(
        d,
        &[
            "metadata",
            "--input",
            "meta.tsv",
            "--taxdump",
            ".",
            "--select",
            "1",
            "-o",
            "picked",
        ],
        true,
    );
    let picked = data(d, "picked/selection.json");
    assert_eq!(picked.as_array().unwrap().len(), 1);
    assert_eq!(picked[0]["run"], "ERR2");
    assert_eq!(picked[0]["taxid"], 45);
    assert_eq!(
        get(d, "picked/runs.tsv")
            .matches("unresolved_species")
            .count(),
        2
    );
}
