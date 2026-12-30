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

// Each integration binary compiles its own copy of this fixture module.
#[allow(dead_code)]
pub mod catalog {
    use super::*;
    use std::io::Write;

    pub fn run(d: &Path, more: &[&str], ok: bool) -> String {
        let mut args = vec!["coassemble", "--plan", "plan.json", "-t", "1", "-o", "out"];
        args.extend(more);
        cli(d, &args, ok)
    }

    pub fn reject_both_orders(d: &Path, p: &mut Value, args: &[&str], reason: &str) {
        for _ in 0..2 {
            write(d, "plan.json", p.clone());
            let err = run(d, args, false);
            assert!(err.contains(reason), "{err}");
            assert!(!d.join("out").exists());
            p["libraries"].as_array_mut().unwrap()[1..].reverse();
        }
    }

    pub fn fallback(d: &Path, root: &str, out: &str, ok: bool) -> String {
        let args = [
            "products",
            "--sample",
            root,
            "--complete-fallback",
            "-o",
            out,
        ];
        cli(d, &args, ok)
    }

    pub fn products(d: &Path, out: &str, ok: bool) {
        fallback(d, "out", out, ok);
        assert_eq!(d.join(out).exists(), ok);
    }

    pub fn interleave(l: String, r: String) -> String {
        let l: Vec<_> = l.lines().collect();
        let r: Vec<_> = r.lines().collect();
        assert_eq!(l.len(), r.len());
        l.chunks(4)
            .zip(r.chunks(4))
            .map(|(a, b)| format!("{}\n{}\n", a.join("\n"), b.join("\n")))
            .collect()
    }

    pub fn se_run(id: &str) -> Value {
        json!({"source":"fastq","id":id,"taxid":42,"left":id})
    }

    pub fn technical_copies(mates: bool, split: bool) {
        let t = mixed();
        let d = t.path();
        let mut p = data(d, "plan.json");
        let record = |i, side| {
            let base = if side == 1 { "A" } else { "T" };
            format!("@s{i}/{side}\nACG{base}\n+\nIIII\n")
        };
        let side = if mates { 2 } else { 1 };
        let mut orders = vec![
            vec!["A", "B", "AB"],
            vec!["AB", "A", "B"],
            vec!["AB", "B", "A"],
            vec!["A", "AB", "B"],
        ];
        let mut files = vec![
            ("A", record(0, 1)),
            ("B", record(1, 1)),
            ("AB", record(0, side) + &record(1, side)),
        ];
        if split {
            orders = vec![vec!["A", "BC", "AB", "C"], vec!["AB", "C", "A", "BC"]];
            files[1] = ("BC", record(1, 1) + &record(2, 1));
            files.push(("C", record(2, side)));
        }
        for budget in [8 * files.len(), 0] {
            p["libraries"][2]["input_bases"] = json!(budget);
            for (id, content) in &files {
                let mut text = content.clone();
                if budget > 0 {
                    text += &format!("@extra{id}\nACGTACGT\n+\nIIIIIIII\n");
                }
                fs::write(d.join(id), text).unwrap();
            }
            for ids in &orders {
                p["libraries"][2]["runs"] = ids.iter().map(|id| se_run(id)).collect();
                write(d, "plan.json", p.clone());
                let err = run(d, &[], false);
                assert!(
                    err.contains(if mates { "complementary" } else { "duplicate" }),
                    "{err}"
                );
                assert!(!d.join("out").exists());
            }
        }
        fs::write(d.join("AB"), get(d, "AB").replace("@s0", "@other")).unwrap();
        if mates && !split {
            // A | AB | B still puts s1/2 directly beside s1/1. The same
            // partial ID overlap away from the boundary is incidental.
            assert!(run(d, &[], false).contains("paired FASTQ"));
            assert!(!d.join("out").exists());
            p["libraries"][2]["runs"] = json!([se_run("A"), se_run("B"), se_run("AB")]);
            write(d, "plan.json", p);
        }
        run(d, &[], true);
    }

    pub const CACHE: &[&str] = &["--sra-cache", "cache"];
    #[cfg(unix)]
    pub const DOWNLOAD: &[&str] = &["--sra-cache", "cache", "--download"];
    pub const RESUME: &[&str] = &["--sra-cache", "cache", "--resume", "--download"];
    pub const RUN: &str = "DRR016127";
    pub const REPORT: &str = "cache/ena/DRR016127/filereport.json";
    #[cfg(unix)]
    pub const DDBJ: &str = "cache/ddbj/DRR016127";

    pub fn inventory(pairs: bool) -> Value {
        let ftp = format!("ftp.sra.ebi.ac.uk/vol1/fastq/DRR016/{RUN}/{RUN}");
        let md5 = "e80b5017098950fc58aad83c8c14978e";
        let (paths, sizes, hashes) = if pairs {
            (
                format!("{ftp}_1.fastq.gz;{ftp}_2.fastq.gz"),
                "6;6",
                format!("{md5};{md5}"),
            )
        } else {
            (format!("{ftp}.fastq.gz"), "6", md5.to_owned())
        };
        json!([{"run_accession":RUN,"tax_id":42,"library_layout":"SINGLE",
            "fastq_ftp":paths,"fastq_bytes":sizes,"fastq_md5":hashes}])
    }

    pub fn public() -> tempfile::TempDir {
        let t = mixed();
        let d = t.path();
        let mut plan = data(d, "plan.json");
        plan["libraries"][2]["runs"] = json!([{"id":RUN, "source":"accession","taxid":42}]);
        write(d, "plan.json", plan);
        t
    }

    #[cfg(unix)]
    pub fn fresh_ena(d: &Path) -> Value {
        ena(d, RUN);
        let offer = data(d, REPORT);
        fs::remove_file(d.join(REPORT)).unwrap();
        write(d, "offer", offer.clone());
        offer
    }

    #[cfg(unix)]
    pub fn ncbi_file() -> Value {
        json!({"accession":RUN,"type":"sra","size":6,
            "md5":"e80b5017098950fc58aad83c8c14978e",
            "locations":[{"link":"https://a.ncbi.nlm.nih.gov/DRR016127"}]})
    }

    #[cfg(unix)]
    pub fn ncbi_ambiguity(multiple_results: bool) {
        let t = public();
        let d = t.path();
        mock(d);
        build_vdb(d);
        fresh_ena(d);
        let full = ncbi_file();
        let result = json!({"bundle":RUN,"status":200,"files":[full]});
        let mut contradictory = full.clone();
        contradictory["size"] = json!(7);
        let mut bad_hash = full.clone();
        bad_hash["md5"] = json!("ffffffffffffffffffffffffffffffff");
        bad_hash["noqual"] = json!(false);
        let mut responses = vec![];
        for other in [contradictory, bad_hash] {
            let mut row = result.clone();
            if multiple_results {
                row["files"] = json!([other]);
                responses.push(json!([result, row]));
            } else {
                row["files"] = json!([full, other]);
                responses.push(json!([row]));
            }
        }
        if multiple_results {
            responses.push(json!([result,{"bundle":"DRR123","status":200,"files":[]}]));
        } else {
            for extra in [
                json!({"type":"sra","accession":"DRR123","noqual":true}),
                json!({"type":"sra","accession":RUN,"noqual":"false"}),
            ] {
                let mut row = result.clone();
                row["files"] = json!([full, extra]);
                responses.push(json!([row]));
            }
            for (field, value) in [
                ("tax_id", json!(43)),
                ("taxId", json!("43")),
                ("library_layout", json!("PAIRED")),
                ("geneticCode", json!(6)),
                ("run_accession", json!("DRR123")),
                ("identifier", json!("DRR123")),
            ] {
                for file in [false, true] {
                    let mut row = result.clone();
                    let target = if file { &mut row["files"][0] } else { &mut row };
                    target[field] = value.clone();
                    responses.push(json!([row]));
                }
            }
        }
        for rows in responses {
            write(d, "locate", json!({"result":rows}));
            let err = run(d, DOWNLOAD, false);
            assert!(err.contains("invalid provider identity evidence"), "{err}");
            for path in [
                REPORT,
                "transfers",
                "out",
                "cache/ena/DRR016127/workflow-taxon.json",
                "cache/ena/DRR016127/ena-taxonomy.json",
            ] {
                assert!(!d.join(path).exists(), "{path}");
            }
            run(d, CACHE, false);
        }
        let mut lite = full.clone();
        lite["noqual"] = json!(true);
        lite["size"] = json!(4);
        let mut ok = result.clone();
        ok["taxId"] = json!("42");
        ok["tax_id"] = json!(42);
        ok["library_layout"] = json!("SINGLE");
        ok["geneticCode"] = json!(1);
        ok["files"] = json!([lite,full,{"type":"vdbcache"}]);
        write(d, "locate", json!({"result":[ok]}));
        run(d, DOWNLOAD, true);
        run(d, RESUME, true);
        assert!(!d.join("transfers").exists());
    }

    pub fn library(name: &str, tissue: &str, layout: &str, runs: Value) -> Value {
        json!({"sample":format!("s-{tissue}"),"tissue":tissue,"library":name,"library_type":"bulk-rna",
    "taxid":42,"layout":layout,"orientation":"unstranded","trim":"off","input_bases":0,"runs":runs})
    }

    pub fn mixed() -> tempfile::TempDir {
        let tmp = fixture();
        let d = tmp.path();
        // Give L2 distinct read identities even where L1 has equal inserts.
        fs::write(d.join("a.fq"), get(d, "a.fq").replace("@r", "@leaf")).unwrap();
        let seq = sequence();
        let mut pair = [String::new(), String::new()];
        for i in 0..400 {
            let left = &seq[i..i + 100];
            let right = mintx_kmer::reverse_complement_sequence(&seq.as_bytes()[i + 60..i + 160]);
            for (j, s) in [left, std::str::from_utf8(&right).unwrap()]
                .iter()
                .enumerate()
            {
                pair[j] += &format!("@p{i}/{}\n{s}\n+\n{}\n", j + 1, "I".repeat(100));
            }
        }
        fs::write(d.join("1.fq"), &pair[0]).unwrap();
        fs::write(d.join("2.fq"), &pair[1]).unwrap();
        fs::write(d.join("root.fq"), get(d, "b.fq").replace("@r", "@root")).unwrap();
        let mut leaf = library(
            "leaf",
            "leaf",
            "SE",
            json!([
        {"id":"L2","taxid":42,"source":"fastq","left":"a.fq"},
        {"id":"L1","taxid":42,"source":"fastq","left":"b.fq"}]),
        );
        leaf["input_bases"] = json!(100101);
        let mut flower = library(
            "flower",
            "flower",
            "PE",
            json!([
        {"id":"F","taxid":42,"source":"fastq","left":"1.fq","right":"2.fq"}]),
        );
        flower["input_bases"] = json!(79999);
        flower["orientation"] = json!("reverse");
        flower["trim"] = json!("auto");
        let root = library(
            "root",
            "root",
            "SE",
            json!([
        {"id":"R","taxid":42,"source":"fastq","left":"root.fq"}]),
        );
        write(
            d,
            "plan.json",
            json!({"schema":1,"species":"Synthetic plant","taxid":42,
        "libraries":[leaf,flower,root]}),
        );
        tmp
    }

    pub fn ena(d: &Path, id: &str) {
        let dir = d.join("cache/ena").join(id);
        fs::create_dir_all(&dir).unwrap();
        #[cfg(unix)]
        {
            use std::os::unix::fs::PermissionsExt;
            for p in [dir.as_path(), dir.parent().unwrap()] {
                fs::set_permissions(p, fs::Permissions::from_mode(0o700)).unwrap();
            }
        }
        let mut encoder = flate2::write::GzEncoder::new(vec![], flate2::Compression::fast());
        encoder
            .write_all(get(d, "b.fq").replace("@r", &format!("@{id}.")).as_bytes())
            .unwrap();
        let bytes = encoder.finish().unwrap();
        fs::write(dir.join(format!("{id}.fastq.gz")), &bytes).unwrap();
        write(
            &dir,
            "filereport.json",
            json!([{"run_accession":id,"tax_id":"42","library_layout":"SINGLE",
       "fastq_ftp":format!("ftp.sra.ebi.ac.uk/vol1/fastq/ABC/{id}/{id}.fastq.gz"),
       "fastq_bytes":bytes.len().to_string(),"fastq_md5":format!("{:x}",md5::compute(&bytes))}]),
        );
    }

    #[cfg(unix)]
    pub fn archive(d: &Path, id: &str) -> Value {
        let path = format!("{id}.sra");
        fs::write(d.join(&path), id).unwrap();
        library(
            id,
            id,
            "PE",
            json!([{"source":"sra","left":path,"taxid":42,"id":id}]),
        )
    }

    #[cfg(unix)]
    pub fn archive_pair(d: &Path) -> String {
        let seq = sequence();
        let mate = mintx_kmer::reverse_complement_sequence(&seq.as_bytes()[68..192]);
        let bases = format!("{}NN{}", &seq[..124], std::str::from_utf8(&mate).unwrap());
        fs::write(d.join("bases"), &bases).unwrap();
        bases
    }

    #[cfg(unix)]
    pub fn converted_spots(d: &Path) -> (String, String) {
        let bases = archive_pair(d);
        let fq = |mate, seq: &str| {
            (42..50)
                .map(|row| format!("@converted.{row}/{mate}\n{seq}\n+\n{}\n", "I".repeat(124)))
                .collect::<String>()
        };
        let left = fq(1, &bases[..124]);
        let right = fq(2, &bases[126..]);
        fs::write(d.join("1.fq"), &left).unwrap();
        fs::write(d.join("2.fq"), &right).unwrap();
        let single = format!("@converted.50\n{}\n+\n{}\n", &bases[..124], "I".repeat(124));
        fs::write(d.join("root.fq"), single).unwrap();
        (left, right)
    }

    #[cfg(unix)]
    pub fn build_vdb(d: &Path) {
        compile_vdb(d, Path::new("tests/fixtures/vdb.c"));
    }

    #[cfg(unix)]
    pub fn traced_decoder(d: &Path) {
        let src = d.join("probe.c");
        let c = include_str!("../fixtures/vdb.c").to_owned();
        fs::write(
            &src,
            c + r#"
__attribute__((constructor)) static void trace(void) {
    FILE *f = fopen("loaded", "a");
    if (f) { fputs("loaded\n", f); fclose(f); }
}
"#,
        )
        .unwrap();
        compile_vdb(d, &src);
    }

    #[cfg(unix)]
    pub fn compile_vdb(d: &Path, source: &Path) {
        let build = Command::new("cc")
            .args(["-shared", "-fPIC"])
            .arg(source)
            .arg("-o")
            .arg(d.join("test-vdb"))
            .output()
            .unwrap();
        assert!(build.status.success(), "{build:?}");
    }

    #[cfg(unix)]
    pub fn saved_archive(d: &Path, lite: bool) -> (&'static str, String) {
        build_vdb(d);
        let bases = archive_pair(d);
        let path = if lite { "mixed.sralite" } else { "mixed.sra" };
        let mut p = data(d, "plan.json");
        fs::write(d.join(path), "mixed").unwrap();
        let r = json!({"source":"sra","id":"mixed","left":path,"taxid":42});
        p["libraries"][1]["runs"].as_array_mut().unwrap().push(r);
        write(d, "plan.json", p);
        run(d, &["--quant"], true);
        fs::remove_file(d.join("1.fq")).unwrap();
        (path, bases)
    }

    pub fn hits(d: &Path) -> String {
        use sha2::{Digest, Sha256};
        let catalog = get(d, "out/assembly/full.fa");
        let tx = catalog[1..].split_whitespace().next().unwrap();
        let hits =
            format!("{tx}\tsp|P1|protein\t99\t100\t1\t0\t1\t300\t1\t100\t1e-30\t100\t1\tenzyme\n");
        fs::write(d.join("hits.tsv"), &hits).unwrap();
        fs::write(
            d.join("terms.tsv"),
            "accession\tgo\tec\tpfam\tsource\nP1\tGO:0000123\t.\t.\ttoy\n",
        )
        .unwrap();
        write(
            d,
            "hits.tsv.json",
            json!({"schema":1,"genetic_code":1,
        "catalog_sha256":format!("{:x}",Sha256::digest(&catalog)),
        "hits_sha256":format!("{:x}",Sha256::digest(hits))}),
        );
        tx.to_owned()
    }

    pub fn annotate(d: &Path, out: &str, ok: bool) -> String {
        cli(
            d,
            &[
                "annotate",
                "--sample",
                "out",
                "--hits",
                "hits.tsv",
                "--source",
                "toy",
                "--mapping",
                "terms.tsv",
                "-o",
                out,
            ],
            ok,
        )
    }

    pub fn lineage(d: &Path) {
        let db = d.join("db/toy_odb12");
        fs::create_dir_all(db.join("hmms")).unwrap();
        fs::write(
            db.join("dataset.cfg"),
            "name=toy_odb12\ncreation_date=2026-01-01\nnumber_of_BUSCOs=1\n",
        )
        .unwrap();
        fs::write(db.join("ancestral"), ">0at99\nMKIWTYLEVHPQCPDSKTAF\n").unwrap();
        fs::write(db.join("scores_cutoff"), "0at99 10\n").unwrap();
        let mut hmm = String::from(
            "HMMER3/f\nNAME 0\nLENG 20\nALPH amino\nHMM A C D E F G H I K L M N P Q R S T V W Y\n",
        );
        for i in 1..=20 {
            hmm += &format!("{i} 0.01{}\n", " 7.56".repeat(19));
        }
        fs::write(db.join("hmms/0at99.hmm"), hmm + "//\n").unwrap();
    }

    #[cfg(unix)]
    pub fn mock(d: &Path) {
        use std::os::unix::fs::PermissionsExt;
        let mut bz = bzip2::write::BzEncoder::new(vec![], bzip2::Compression::fast());
        bz.write_all(get(d, "root.fq").as_bytes()).unwrap();
        fs::write(d.join("reads.bz2"), bz.finish().unwrap()).unwrap();
        let dir =
            "https://ddbj.nig.ac.jp/public/ddbj_database/dra/fastq/DRA001/DRA001688/DRX014496/";
        write(
            d,
            "entry",
            json!({"identifier":"DRR016127","type":"sra-run","status":"public","accessibility":"public-access",
        "distribution":[{"type":"DataDownload","encodingFormat":"FASTQ","contentUrl":dir}]}),
        );
        let wrapper = d.join("no-network");
        fs::write(&wrapper, r#"#!/bin/sh
set -eu
for url do :; done
echo "$url" >> requests
case "$url" in
  */search/api/entries/sra-run/DRR016127)
    /bin/cat entry ;;
  */DRX014496/) if [ -f listing ]; then /bin/cat listing; else echo '<a href="DRR016127.fastq.bz2">reads</a>' ; fi ;;
  *.fastq.bz2)
    case "$*" in
      *"--continue-at 0 "*)
        echo full >> transfers
        if [ -f inject ]; then /bin/cat inject > cache/ena/DRR016127/workflow-taxon.json; fi
        size=$(( $(/usr/bin/wc -c < reads.bz2) + 0 ))
        printf 'HTTP/1.1 200 OK\r\nContent-Length: %s\r\nETag: "v1"\r\n\r\n' "$size"
        /bin/cat reads.bz2 ;;
      *) printf 'HTTP/1.1 400 Bad Request\r\n\r\n' ;;
    esac ;;
  */filereport*fields=run_accession,library_layout*) [ -f offer ] || exit 22; /bin/cat offer ;;
  */filereport*fields=run_accession,tax_id*)
    [ -f taxon ] || exit 22
    /bin/cat taxon ;;
  */retrieve?acc=*) /bin/cat locate ;;
  */tax-id/42) if [ -f code ]; then /bin/cat code; else echo '{"taxId":42,"geneticCode":1}' ; fi ;;
  *) exit 22 ;;
esac
"#).unwrap();
        fs::set_permissions(wrapper, fs::Permissions::from_mode(0o700)).unwrap();
    }

    // The archive has no portable names or per-base scores. Its FASTQ
    // neighbour does, even across a differently partitioned conversion.
    #[cfg(unix)]
    pub fn mixed_evidence(change_name: bool) {
        let t = mixed();
        let d = t.path();
        build_vdb(d);
        let bases = archive_pair(d);
        fs::write(d.join("source.sralite"), "long1").unwrap();
        let named = format!("@leafx\n{}\n+\n{}\n", &bases[126..], "I".repeat(124));
        fs::write(d.join("named"), &named).unwrap();
        let lite = (0..8)
            .map(|i| format!("@converted{i}\n{}\n+\n{}\n", &bases[..124], "H".repeat(124)))
            .collect::<String>();
        let mut plan = data(d, "plan.json");
        plan["libraries"][1] = library(
            "flower",
            "flower",
            "SE",
            json!([
                se_run("named"),
                {"id":"archive","taxid":42,"source":"sra","left":"source.sralite"}
            ]),
        );
        for (n, budget) in [(8, 0), (3, 744)] {
            plan["libraries"][1]["input_bases"] = json!(budget);
            let part = lite
                .lines()
                .take(4 * n)
                .map(|s| format!("{s}\n"))
                .collect::<String>();
            fs::write(d.join("root.fq"), named.clone() + &part).unwrap();
            reject_both_orders(d, &mut plan, &[], "duplicate");
        }
        let other = if change_name {
            named.replace("@leafx", "@other")
        } else {
            named.replacen("III", "IJI", 1)
        };
        fs::write(d.join("root.fq"), other + &lite).unwrap();
        for i in 0..2 {
            let out = format!("control{i}");
            write(d, "plan.json", plan.clone());
            let mut args = vec!["coassemble", "--plan", "plan.json", "--quant"];
            args.extend(["-o", &out, "-t", "1"]);
            cli(d, &args, true);
            plan["libraries"].as_array_mut().unwrap()[1..].reverse();
        }
    }
}
