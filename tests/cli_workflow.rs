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
    let tmp = fixture();
    let d = tmp.path();
    catalog::build_vdb(d);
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
        let root = format!("{name}/0001");
        let models = format!("{name}-models");
        let export = |ok| catalog::fallback(d, &root, &models, ok);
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
            assert!(export(false).contains("short-run reports differ"));
            assert!(!d.join(&models).exists());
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
        assert!(export(false).contains("decoded reads changed"));
        assert!(!d.join(&models).exists());
        fs::write(d.join("bases"), &bases).unwrap();
        cli(d, &args, true);
        export(true);
        fs::remove_file(d.join(if name == "short" {
            "local.sra"
        } else {
            "long.sra"
        }))
        .unwrap();
        fs::remove_file(d.join("bases")).unwrap();
        catalog::fallback(d, &root, &format!("{name}-retired"), true);
        fs::write(d.join("bases"), &bases).unwrap();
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

use workflow_support::catalog::*;

mod catalog_boundaries {
    use super::*;

    #[cfg(unix)]
    #[test]
    fn run_scoped_auxiliary_evidence_blocks_repair() {
        let t = public();
        let d = t.path();
        mock(d);
        build_vdb(d);
        fresh_ena(d);
        let full = ncbi_file();
        let mut aux = json!({"type":"vdbcache","accession":RUN, "tax_id":42, "library_layout":"SINGLE", "geneticCode":1});
        let locate = |extra: &Value| {
            write(
                d,
                "locate",
                json!({"result":[{"bundle":RUN,"status":200,"files":[full,extra]}]}),
            )
        };
        for (k, v) in [
            ("tax_id", json!(43)),
            ("library_layout", json!("PAIRED")),
            ("geneticCode", json!(6)),
        ] {
            let mut bad = aux.clone();
            bad[k] = v;
            locate(&bad);
            assert!(run(d, DOWNLOAD, false).contains("provider identity"));
            for path in [
                REPORT,
                "out",
                "transfers",
                "cache/ena/DRR016127/workflow-taxon.json",
            ] {
                assert!(!d.join(path).exists());
            }
        }
        aux["taxId"] = json!("42");
        locate(&aux);
        run(d, DOWNLOAD, true);
        run(d, RESUME, true);
    }

    #[cfg(unix)]
    #[test]
    fn malformed_distribution_cannot_hide_ambiguous_experiments() {
        let t = public();
        let d = t.path();
        mock(d);
        fresh_ena(d);
        let original = data(d, "entry");
        let mut row = original.clone();
        let items = row["distribution"].as_array_mut().unwrap();
        let mut other = items[0].clone();
        other["contentUrl"] = json!(other["contentUrl"]
            .as_str()
            .unwrap()
            .replace("DRX014496", "DRX014497"));
        items.push(other);
        items.push(json!({"type":"DataDownload","encodingFormat":"XML","contentUrl":7}));
        write(d, "entry", row);
        assert!(run(d, DOWNLOAD, false).contains("ambiguous DDBJ"));
        for path in [
            REPORT,
            "out",
            "transfers",
            "cache/ena/DRR016127/workflow-taxon.json",
        ] {
            assert!(!d.join(path).exists());
        }
        write(d, "entry", original);
        run(d, DOWNLOAD, true);
        run(d, RESUME, true);
    }

    pub(super) fn identities() -> tempfile::TempDir {
        let t = public();
        let d = t.path();
        let mut p = data(d, "plan.json");
        p["libraries"][2]["runs"]
            .as_array_mut()
            .unwrap()
            .push(json!({"id":"ERR123456","source":"accession","taxid":42}));
        write(d, "plan.json", p);
        for id in [RUN, "ERR123456"] {
            ena(d, id);
            let name = format!("cache/ena/{id}/filereport.json");
            let mut row = data(d, &name);
            row[0]["sample_accession"] = json!("SAMEA12345");
            row[0]["secondary_sample_accession"] = json!("ERS12345");
            row[0]["experiment_accession"] = json!("ERX12345");
            write(d, &name, row);
        }
        t
    }

    const OTHER: &str = "cache/ena/ERR123456/filereport.json";

    fn sample_ids(d: &Path, path: &str, first: &str, second: &str) {
        let mut row = data(d, path);
        let obj = row[0].as_object_mut().unwrap();
        for (key, value) in [
            ("sample_accession", first),
            ("secondary_sample_accession", second),
        ] {
            obj.remove(key);
            if !value.is_empty() {
                obj.insert(key.into(), json!(value));
            }
        }
        write(d, path, row);
    }

    #[test]
    fn cross_column_biosample_technical_runs() {
        let t = identities();
        let d = t.path();
        for (a, b) in [(REPORT, OTHER), (OTHER, REPORT)] {
            sample_ids(d, a, "SAMN7", "");
            sample_ids(d, b, "", "SAMN8");
            assert!(run(d, CACHE, false).contains("sample_accession"));
            assert!(!d.join("out").exists());
        }
        sample_ids(d, REPORT, "SRS9", "SAMN7");
        sample_ids(d, OTHER, "SAMN7", "SRS9");
        run(d, CACHE, true);
        run(d, RESUME, true);
        for id in [RUN, "ERR123456"] {
            fs::remove_file(d.join(format!("cache/ena/{id}/{id}.fastq.gz"))).unwrap();
        }
        products(d, "models", true);
        sample_ids(d, REPORT, "SRS9", "SAMN8");
        products(d, "changed", false);
    }

    #[test]
    fn cross_column_biosample_owners() {
        let t = identities();
        let d = t.path();
        let mut p = data(d, "plan.json");
        let r = p["libraries"][2]["runs"]
            .as_array_mut()
            .unwrap()
            .pop()
            .unwrap();
        p["libraries"]
            .as_array_mut()
            .unwrap()
            .push(library("other", "stem", "SE", json!([r])));
        write(d, "plan.json", p);
        let mut row = data(d, OTHER);
        row[0]["experiment_accession"] = json!("ERX54321");
        write(d, OTHER, row);
        sample_ids(d, REPORT, "", "SAMN7");
        sample_ids(d, OTHER, "SAMN7", "");
        assert!(run(d, CACHE, false).contains("sample_accession"));
        sample_ids(d, OTHER, "SAMN8", "");
        run(d, CACHE, true);
    }

    #[test]
    fn contradictory_provider_sample_or_experiment_cannot_be_technical_runs() {
        let t = identities();
        let d = t.path();
        let original = data(d, REPORT);
        for (field, value) in [
            ("sample_accession", "SAMEA12346"),
            ("secondary_sample_accession", "ERS12346"),
            ("experiment_accession", "ERX12346"),
        ] {
            let mut row = original.clone();
            row[0][field] = json!(value);
            write(d, REPORT, row);
            assert!(run(d, CACHE, false).contains(field));
            assert!(!d.join("out").exists());
        }
        write(d, REPORT, original);
        run(d, CACHE, true);
    }

    #[test]
    fn matching_identity_is_pinned_after_retiring_public_reads() {
        let t = identities();
        let d = t.path();
        run(d, CACHE, true);
        run(d, RESUME, true);
        let summary = data(d, "out/summary.json");
        fs::remove_file(d.join(format!("cache/ena/{RUN}/{RUN}.fastq.gz"))).unwrap();
        products(d, "models", true);
        run(d, RESUME, false);
        let mut row = data(d, REPORT);
        row[0]["sample_accession"] = json!("SAMEA98765");
        write(d, REPORT, row);
        products(d, "edited", false);
        assert_eq!(summary, data(d, "out/summary.json"));
        assert!(!d.join("requests").exists());
    }

    #[test]
    fn provider_sample_aliases_and_separate_library_experiments() {
        let t = identities();
        let d = t.path();
        let mut p = data(d, "plan.json");
        let mut other = p["libraries"][2].clone();
        other["runs"] = json!([p["libraries"][2]["runs"]
            .as_array_mut()
            .unwrap()
            .pop()
            .unwrap()]);
        other["library"] = json!("root-b");
        p["libraries"].as_array_mut().unwrap().push(other);
        write(d, "plan.json", p.clone());
        assert!(run(d, CACHE, false).contains("experiment_accession"));
        let mut row = data(d, REPORT);
        row[0]["experiment_accession"] = json!("DRX014496");
        write(d, REPORT, row);
        p["libraries"][3]["sample"] = json!("another");
        write(d, "plan.json", p.clone());
        assert!(run(d, CACHE, false).contains("sample_accession"));
        assert!(!d.join("out").exists());
        p["libraries"][3]["sample"] = json!("s-root");
        write(d, "plan.json", p);
        run(d, CACHE, true);
        run(d, RESUME, true);
    }

    #[cfg(unix)]
    #[test]
    fn later_cached_sample_constrains_first_run_receipt_repair() {
        for cache in ["cache", "missing/../cache"] {
            check_repair(cache);
        }
    }

    #[cfg(unix)]
    fn check_repair(cache: &str) {
        let download = &["--sra-cache", cache, "--download"];
        let t = identities();
        let d = t.path();
        mock(d);
        fs::remove_file(d.join("entry")).unwrap();
        let original = data(d, REPORT);
        fs::remove_file(d.join(REPORT)).unwrap();
        let mut conflict = original.clone();
        conflict[0]["sample_accession"] = json!("SAMEA54321");
        write(d, "offer", conflict);
        let err = run(d, download, false);
        assert!(err.contains("sample_accession"), "{err}");
        assert!(!d
            .join("cache/ena/DRR016127/workflow-identity.json")
            .exists());
        assert!(!d.join(REPORT).exists());
        sample_ids(d, OTHER, "SAMEA12345", "");
        sample_ids(d, "offer", "", "SAMEA54321");
        assert!(run(d, download, false).contains("sample_accession"));
        for name in [
            REPORT,
            "transfers",
            "out",
            "cache/ena/DRR016127/workflow-identity.json",
        ] {
            assert!(!d.join(name).exists());
        }
        write(d, "offer", original);
        sample_ids(d, OTHER, "ERS12345", "SAMEA12345");
        run(d, download, true);
        let requests = get(d, "requests");
        assert!(
            requests.contains("sample_accession,secondary_sample_accession,experiment_accession")
        );
        run(d, &[download.as_slice(), &["--resume"]].concat(), true);
        assert_eq!(requests, get(d, "requests"));
    }

    #[cfg(unix)]
    #[test]
    fn losing_ena_identity_is_pinned_for_ddbj_cache_and_saved_catalog() {
        let t = public();
        let d = t.path();
        mock(d);
        let mut offer = fresh_ena(d);
        let raw = format!("cache/ena/{RUN}/{RUN}.fastq.gz");
        fs::remove_file(d.join(&raw)).unwrap();
        offer[0]["sample_accession"] = json!("SAMD123456");
        offer[0]["experiment_accession"] = json!("DRX014496");
        write(d, "offer", offer);
        run(d, DOWNLOAD, true);
        let requests = get(d, "requests");
        let pin = format!("{DDBJ}/workflow-identity.json");
        let record = data(d, &pin);
        assert_eq!(record["sample_accession"], "SAMD123456");
        assert_eq!(record["experiment_accession"], "DRX014496");
        let saved = get(d, "out/summary.json");
        let second = [
            "coassemble",
            "--plan",
            "plan.json",
            "--sra-cache",
            "cache",
            "-o",
            "second",
        ];
        let taxon = format!("{DDBJ}/workflow-taxon.json");
        let original = data(d, &taxon);
        let mut bad = original.clone();
        bad["sample_accession"] = json!("SAMD987654");
        write(d, &taxon, bad);
        assert!(cli(d, &second, false).contains("sample_accession"));
        assert!(!d.join("second").exists());
        write(d, &taxon, original);
        cli(d, &second, true);
        let payload = format!("{DDBJ}/{RUN}.fastq.bz2");
        fs::remove_file(d.join(&payload)).unwrap();
        std::os::unix::fs::symlink(d.join(DDBJ), d.join("alias")).unwrap();
        fallback(d, "second", "alias/DRR016127.fastq.bz2", false);
        assert!(!d.join(&payload).exists());
        fallback(d, "second", "models", true);
        write(
            d,
            &pin,
            json!({"run_accession":RUN,"sample_accession":"SAMD987654"}),
        );
        fallback(d, "second", "stale", false);
        assert!(!d.join("stale").exists());
        assert_eq!(saved, get(d, "out/summary.json"));
        assert_eq!(get(d, "requests"), requests);
        assert_eq!(get(d, "transfers"), "full\n");
    }

    #[cfg(unix)]
    #[test]
    fn malformed_unrelated_distribution_cannot_hide_one_conflicting_experiment() {
        let t = public();
        let d = t.path();
        mock(d);
        let mut offer = fresh_ena(d);
        offer[0]["experiment_accession"] = json!("DRX014497");
        write(d, "offer", offer.clone());
        let mut row = data(d, "entry");
        row["distribution"]
            .as_array_mut()
            .unwrap()
            .push(json!({"type":"DataDownload","encodingFormat":"XML","contentUrl":7}));
        write(d, "entry", row);
        let err = run(d, DOWNLOAD, false);
        assert!(err.contains("experiment_accession"), "{err}");
        assert!(!d.join(REPORT).exists() && !d.join("out").exists());
        offer[0]["experiment_accession"] = json!("DRX014496");
        write(d, "offer", offer);
        run(d, DOWNLOAD, true);
    }
}

#[cfg(unix)]
fn public_command(d: &Path, command: &str, out: &str) -> std::process::Command {
    let mut cmd = std::process::Command::new(env!("CARGO_BIN_EXE_mintx"));
    cmd.current_dir(d)
        .env_remove("MINTX_VDB_LIBRARY")
        .env_remove("CONDA_PREFIX")
        .env("MINTX_CURL", d.join("no-network"))
        .env("PATH", d)
        .args(["workflow", command, "-t", "1", "-o", out]);
    cmd
}

#[cfg(unix)]
#[test]
fn public_batch_uses_the_first_working_decoder_and_resumes_without_discovery() {
    let t = catalog_boundaries::identities();
    let d = t.path();
    mock(d);
    traced_decoder(d);
    let row = |id| json!({"run":id,"taxid":42,"layout":"SE"});
    write(d, "selected.json", json!([row("ERR123456"), row(RUN)]));
    let lib = d.join("lib");
    fs::create_dir(&lib).unwrap();
    let (first, next) = if cfg!(target_os = "macos") {
        ("libncbi-vdb.3.dylib", "libncbi-vdb.dylib")
    } else {
        ("libncbi-vdb.so.3", "libncbi-vdb.so")
    };
    // The unused alias is a valid native path even with three leading slashes.
    let image = lib.join(first);
    fs::rename(d.join("test-vdb"), &image).unwrap();
    std::os::unix::fs::symlink(format!("//{}", image.display()), lib.join(next)).unwrap();
    let mut cmd = public_command(d, "run", "batch");
    cmd.env("CONDA_PREFIX", d)
        .env("LD_LIBRARY_PATH", "$ORIGIN/../lib")
        .args(PUBLIC)
        .args(["--organism", "eukaryote", "--genetic-code", "1"]);
    for state in ["completed", "verified"] {
        let result = cmd.output().unwrap();
        assert_eq!(result.status.code(), Some(0), "{result:?}");
        for job in data(d, "batch/status.json").as_array().unwrap() {
            assert_eq!(job["state"], state);
        }
        assert_eq!(get(d, "loaded"), "loaded\n");
        assert!(!d.join("requests").exists());
        if state == "completed" {
            fs::remove_file(&image).unwrap();
            fs::create_dir(&image).unwrap();
            cmd.arg("--resume");
        }
    }
}

#[cfg(unix)]
#[test]
fn catalog_checks_later_cache_before_any_native_or_provider_work() {
    use std::os::unix::fs::{symlink, DirBuilderExt, PermissionsExt};
    let t = catalog_boundaries::identities();
    let d = t.path();
    traced_decoder(d);
    mock(d);
    let snapshot = || {
        [RUN, "ERR123456"].map(|id| {
            let dir = d.join("cache/ena").join(id);
            (
                get(&dir, "filereport.json"),
                fs::read(dir.join(format!("{id}.fastq.gz"))).unwrap(),
            )
        })
    };
    let cached = snapshot();
    let variants = d.join("glibc-hwcaps");
    let image = variants.join("x86-64-v2/libncbi-vdb.so.3");
    fs::create_dir_all(image.parent().unwrap()).unwrap();
    fs::rename(d.join("test-vdb"), &image).unwrap();
    let bytes = fs::read(&image).unwrap();
    symlink(format!("//{}", d.join("cache").display()), d.join("via")).unwrap();
    symlink("out/../cache", d.join("dangling")).unwrap();
    let dir = d.join("cache/ddbj/ERR123456");
    fs::DirBuilder::new()
        .recursive(true)
        .mode(0o700)
        .create(&dir)
        .unwrap();
    let alias = dir.join("alias");
    fs::hard_link(&image, &alias).unwrap();
    let invoke = |root: &str, explicit: bool, resume: bool, code: i32| {
        let mut cmd = public_command(d, "coassemble", "out");
        if explicit {
            cmd.env("MINTX_VDB_LIBRARY", &image);
        }
        let out = cmd
            .env("LD_LIBRARY_PATH", d)
            .args(["--plan", "plan.json", "--sra-cache", root, "--download"])
            .args(resume.then_some("--resume"))
            .output()
            .unwrap();
        let err = String::from_utf8(out.stderr).unwrap();
        assert_eq!(out.status.code(), Some(code), "{err}");
        assert_eq!(snapshot(), cached);
        for name in ["requests", "transfers", "missing"] {
            assert!(!d.join(name).exists());
        }
        err
    };
    // Search by name works even when listing is denied.
    fs::set_permissions(&variants, fs::Permissions::from_mode(0o111)).unwrap();
    let checks = std::panic::catch_unwind(|| {
        assert_eq!(fs::read(&image).unwrap(), bytes);
        for root in ["cache", "via", "missing/../cache", "dangling"] {
            for explicit in [false, true] {
                let err = invoke(root, explicit, false, 1);
                let reason = if root == "dangling" {
                    "unresolved cache link"
                } else {
                    "linked cache file"
                };
                assert!(err.contains(reason), "{err}");
                for name in ["out", "loaded", "cache/ena/DRR016127/.lock"] {
                    assert!(!d.join(name).exists());
                }
                assert_eq!(fs::read(&alias).unwrap(), bytes);
            }
        }
        fs::remove_file(&alias).unwrap();
        invoke("via", true, false, 0);
        assert_eq!(get(d, "loaded"), "loaded\n");
        invoke("via", false, true, 0);
        assert_eq!(get(d, "loaded"), "loaded\n");
    });
    fs::set_permissions(&variants, fs::Permissions::from_mode(0o700)).unwrap();
    checks.unwrap_or_else(|error| std::panic::resume_unwind(error));
}
