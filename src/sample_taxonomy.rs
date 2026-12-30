//! Resolve only from the supplied snapshot. No public accession lookup.
use super::{state::Inputs, Args};
use crate::db;
use anyhow::{ensure, Context, Result};
use mintx_v3::{
    completeness::{check_index_size, valid_name, FORMAT},
    genetic_code::GeneticCode,
    MemoryLimit, Organism,
};
use serde_json::{json, Value};
use std::{
    collections::{HashMap, HashSet},
    fs::File,
    io::{BufRead, BufReader},
    path::{Path, PathBuf},
};

#[derive(Clone, Copy, Debug, clap::ValueEnum, PartialEq)]
pub enum Mode {
    Broad,
    Specific,
}

pub struct Taxonomy {
    pub organism: Organism,
    pub code: GeneticCode,
    pub info: Value,
    pub markers: Option<Lineage>,
}

pub struct Lineage {
    pub name: String,
    pub path: PathBuf,
    pub hash: String,
    cached: bool,
}

impl Lineage {
    pub fn load(&self, memory: MemoryLimit) -> Result<db::Resource> {
        memory.check("completeness startup")?;
        let result = if self.cached {
            db::read_planned_cache(&self.path, &self.name, &self.hash, memory)?
        } else {
            ensure!(
                self.path.symlink_metadata()?.is_dir(),
                "invalid lineage directory"
            );
            let index = db::directory(&self.path, memory, &self.hash)?;
            db::Resource {
                index,
                source: self.hash.clone(),
            }
        };
        ensure!(result.index.name() == self.name, "lineage name mismatch");
        Ok(result)
    }
}

struct Node {
    parent: u32,
    species: bool,
    code: u32,
    inherited: bool,
}

#[derive(Default)]
struct Ancestry {
    resolved: Option<u32>,
    species: Option<u32>,
    domain: Option<&'static str>,
    code: Option<u32>,
    ids: Vec<u32>,
    names: HashMap<u32, String>,
    merged: Vec<u32>,
    digests: HashMap<String, String>,
}

// Hash raw rows, including delimiters and line endings, during the
// single snapshot scan. Only ancestor scientific names survive the scan.
fn rows(
    path: &Path,
    memory: MemoryLimit,
    mut visit: impl FnMut(&str) -> Result<()>,
) -> Result<String> {
    let mut digest = super::SampleDigest::default();
    let mut reader =
        BufReader::new(File::open(path).with_context(|| format!("open {}", path.display()))?);
    let mut line = String::new();
    let mut n = 0;
    while reader.read_line(&mut line)? != 0 {
        n += 1;
        if n % 16384 == 0 {
            memory.check("reading taxonomy")?;
        }
        digest.update(line.as_bytes());
        visit(line.trim_end()).with_context(|| format!("{} line {n}", path.display()))?;
        line.clear();
    }
    memory.check("reading taxonomy")?;
    Ok(digest.finish())
}

fn read_merged(
    root: &Path,
    memory: MemoryLimit,
    result: &mut Ancestry,
) -> Result<HashMap<u32, u32>> {
    let mut merged = HashMap::new();
    let path = root.join("merged.dmp");
    if path.try_exists()? {
        let hash = rows(&path, memory, |line| {
            let mut fields = line.split('|').map(str::trim);
            let old: u32 = fields.next().unwrap().parse()?;
            let new: u32 = fields.next().context("missing merged taxid")?.parse()?;
            ensure!(merged.insert(old, new).is_none(), "duplicate merged ID");
            Ok(())
        })?;
        result.digests.insert("merged.dmp".into(), hash);
    }
    Ok(merged)
}

fn read_nodes(
    root: &Path,
    memory: MemoryLimit,
    result: &mut Ancestry,
) -> Result<HashMap<u32, Node>> {
    let mut nodes = HashMap::new();
    let hash = rows(&root.join("nodes.dmp"), memory, |line| {
        let mut fields = line.split('|').map(str::trim);
        let id: u32 = fields.next().unwrap().parse()?;
        let parent = fields.next().context("missing parent")?.parse()?;
        let species = fields.next().context("missing rank")? == "species";
        let code = fields.nth(3).context("missing nuclear code")?.parse()?;
        let flag = fields.next().context("missing inheritance flag")?;
        ensure!(matches!(flag, "0" | "1"), "invalid code inheritance flag");
        ensure!(
            nodes
                .insert(
                    id,
                    Node {
                        parent,
                        species,
                        code,
                        inherited: flag == "1"
                    }
                )
                .is_none(),
            "duplicate node"
        );
        Ok(())
    })?;
    result.digests.insert("nodes.dmp".into(), hash);
    Ok(nodes)
}

// Resolve a batch with one scan. An unresolved TaxID does not imply species rank.
pub(crate) fn species_ids(root: &Path, ids: &HashSet<u32>) -> Result<HashMap<u32, u32>> {
    let mut snapshot = Ancestry::default();
    let merged = read_merged(root, MemoryLimit::default(), &mut snapshot)?;
    let nodes = read_nodes(root, MemoryLimit::default(), &mut snapshot)?;
    let mut species = HashMap::new();
    let mut seen = HashSet::new();
    for &original in ids {
        seen.clear();
        let mut id = original;
        loop {
            ensure!(seen.insert(id), "taxonomy cycle for TaxID {original}");
            if let Some(&next) = merged.get(&id) {
                id = next;
                continue;
            }
            let Some(node) = nodes.get(&id) else { break };
            if node.species {
                species.insert(original, id);
                break;
            }
            if node.parent == id {
                break;
            }
            id = node.parent;
        }
    }
    Ok(species)
}

fn ancestry(root: &Path, mut id: u32, memory: MemoryLimit) -> Result<Ancestry> {
    let mut result = Ancestry::default();
    let merged = read_merged(root, memory, &mut result)?;
    let mut seen = HashSet::new();
    while let Some(&next) = merged.get(&id) {
        ensure!(seen.insert(id), "cycle in merged IDs");
        result.merged.push(id);
        id = next;
    }
    drop(merged);
    let nodes = read_nodes(root, memory, &mut result)?;
    if !nodes.contains_key(&id) {
        return Ok(result);
    }
    result.resolved = Some(id);
    loop {
        ensure!(seen.insert(id), "taxonomy cycle");
        let node = nodes.get(&id).context("missing parent node")?;
        result.ids.push(id);
        if node.species && result.species.is_none() {
            result.species = Some(id);
        }
        if !node.inherited && result.code.is_none() {
            result.code = Some(node.code);
        }
        match id {
            2759 => result.domain = Some("eukaryota"),
            2 => result.domain = Some("bacteria"),
            2157 => result.domain = Some("archaea"),
            _ => {}
        }
        if id == 1 {
            break;
        }
        id = node.parent;
    }
    drop(nodes);
    let hash = rows(&root.join("names.dmp"), memory, |line| {
        let mut fields = line.split('|').map(str::trim);
        let id = fields.next().unwrap().parse::<u32>()?;
        if result.ids.contains(&id) {
            let name = fields.next().context("missing taxon name")?;
            if fields.nth(1) == Some("scientific name") {
                ensure!(
                    !name.is_empty() && result.names.insert(id, name.to_owned()).is_none(),
                    "invalid scientific name"
                );
            }
        }
        Ok(())
    })?;
    result.digests.insert("names.dmp".into(), hash);
    Ok(result)
}

fn candidates(a: &Ancestry, input_id: u32, args: &Args) -> Result<Vec<String>> {
    if let Some(name) = &args.lineage {
        ensure!(valid_name(name), "expected versioned lineage");
        return Ok(vec![name.clone()]);
    }
    let mut choices = Vec::new();
    let mut map = HashMap::new();
    if let Some(path) = &args.lineage_map {
        rows(path, args.memory(), |line| {
            let (id, name) = line
                .split_once('\t')
                .context("expected taxid and versioned lineage")?;
            ensure!(valid_name(name), "invalid versioned lineage");
            let id = id.parse::<u32>()?;
            ensure!(id > 0, "lineage mapping needs a positive taxid");
            ensure!(
                map.insert(id, name.to_owned()).is_none(),
                "duplicate lineage mapping"
            );
            Ok(())
        })?;
    }
    if args.lineage_mode == Mode::Specific || args.lineage_map.is_some() {
        // A supplied exact mapping is still usable with explicit organism
        // and code when there is no resolved ancestry to walk.
        if a.resolved.is_none() {
            if let Some(name) = map.get(&input_id) {
                choices.push(name.clone());
            }
        }
        for id in &a.ids {
            if let Some(name) = map.get(id) {
                choices.push(name.clone());
            }
            if matches!(id, 1 | 131567 | 2759 | 2 | 2157) {
                break;
            }
            if let Some(name) = a.names.get(id) {
                let stem = name.to_ascii_lowercase().replace(' ', "_");
                for suffix in ["odb12.2", "odb12"] {
                    let name = format!("{stem}_{suffix}");
                    if valid_name(&name) {
                        choices.push(name);
                    }
                }
            }
        }
    }
    if let Some(domain) = a.domain {
        choices.extend([format!("{domain}_odb12.2"), format!("{domain}_odb12")]);
    }
    Ok(choices)
}

pub(crate) fn lineage_paths(root: &Path, name: &str) -> [PathBuf; 2] {
    [
        root.join("completeness")
            .join(FORMAT)
            .join(format!("{name}.idx")),
        root.join(name),
    ]
}

pub(crate) struct DiscoveryPath {
    pub path: PathBuf,
    pub must_be_absent: bool,
}

// Ordinary samples predate absent_inputs. Reconstruct the namespace
// reserved by select, including candidates it never needed to inspect.
// Only the misses before the first hit affect the discovery decision.
pub(crate) fn discovery_paths(plan: &Value) -> Result<Vec<DiscoveryPath>> {
    let tax = &plan["taxonomy"];
    let mut paths = Vec::new();
    if let Some(dir) = plan["taxdump"].as_str() {
        let dir = Path::new(dir);
        super::require_local(dir)?;
        ensure!(dir.is_dir(), "missing taxdump directory");
        if tax["snapshot_sha256"].get("merged.dmp").is_none() {
            paths.push(DiscoveryPath {
                path: dir.join("merged.dmp"),
                must_be_absent: true,
            });
        }
    }
    let selected = &tax["selected"];
    let Some(root) = plan["db_dir"].as_str() else {
        ensure!(selected.is_null(), "missing lineage database");
        return Ok(paths);
    };
    let root = Path::new(root);
    super::require_local(root)?;
    ensure!(root.is_dir(), "missing lineage database");
    ensure!(
        tax["index_format"] == FORMAT,
        "incompatible lineage index format"
    );
    let mut found = false;
    for choice in tax["candidates"]
        .as_array()
        .context("missing lineage candidates")?
    {
        let name = choice
            .as_str()
            .filter(|name| valid_name(name))
            .context("invalid lineage candidate")?;
        for path in lineage_paths(root, name) {
            if selected["name"] == name && selected["path"].as_str().map(Path::new) == Some(&path) {
                found = true;
            }
            paths.push(DiscoveryPath {
                path,
                must_be_absent: !found,
            });
        }
    }
    ensure!(
        found || selected.is_null(),
        "selected lineage outside recorded discovery order"
    );
    Ok(paths)
}

pub(crate) fn select(
    root: &Path,
    choices: &[String],
    output: &Path,
    inputs: &mut Inputs,
    memory: MemoryLimit,
) -> Result<Option<Lineage>> {
    // Reserve even absent candidates. Creating the output must not change
    // the result of discovery on the next --resume.
    let paths: Vec<_> = choices
        .iter()
        .map(|name| lineage_paths(root, name))
        .collect();
    let reserved: Vec<_> = paths
        .iter()
        .flat_map(|[idx, dir]| {
            [
                ("lineage index", Some(idx.as_path())),
                ("lineage directory", Some(dir.as_path())),
            ]
        })
        .collect();
    mintx_io::paths::validate_paths(&reserved, &[], Some(("output", output)))?;
    for (name, [idx, dir]) in choices.iter().zip(paths) {
        let index = db::index_metadata(&idx)?;
        let path = if let Some(meta) = &index {
            // Capture identity before hashing. State::open rechecks it
            // before accepting or creating the immutable plan.
            inputs.add(&idx)?;
            // Reject oversized caches before reading them for provenance.
            check_index_size(memory, meta.len())?;
            idx
        } else {
            inputs.absent(&idx);
            let Some(meta) = db::entry_metadata(&dir)? else {
                inputs.absent(&dir);
                continue;
            };
            ensure!(meta.is_dir(), "invalid lineage directory {}", dir.display());
            inputs.add_lineage(&dir)?;
            dir
        };
        let hash = db::fingerprint(&path)?;
        return Ok(Some(Lineage {
            name: name.clone(),
            path,
            hash,
            cached: index.is_some(),
        }));
    }
    Ok(None)
}

pub fn resolve(args: &Args, id: u32, inputs: &mut Inputs) -> Result<Taxonomy> {
    let a = match &args.taxdump {
        Some(root) => ancestry(root, id, args.memory())?,
        None => Ancestry::default(),
    };
    let code = match args.genetic_code {
        Some(code) => code,
        None => {
            let number = a
                .code
                .context("unavailable taxonomy or nuclear code, supply --genetic-code")?;
            number.to_string().parse().map_err(|_| {
                anyhow::anyhow!("unsupported nuclear code {number}, supply --genetic-code")
            })?
        }
    };
    let organism = args
        .organism
        .or_else(|| {
            a.domain.map(|d| {
                if d == "eukaryota" {
                    Organism::Eukaryote
                } else {
                    Organism::Prokaryote
                }
            })
        })
        .context("unavailable domain, supply --organism")?;
    let choices = candidates(&a, id, args)?;
    let markers = match &args.db_dir {
        Some(root) => {
            ensure!(root.is_dir(), "invalid --db-dir");
            select(root, &choices, &args.output, inputs, args.memory())?
        }
        None => None,
    };
    ensure!(
        markers.is_some() || args.lineage.is_none(),
        "explicit lineage unavailable offline"
    );
    let status = if a.resolved.is_none() {
        "unavailable"
    } else if a.species.and_then(|s| a.names.get(&s)).is_none() {
        "species_unavailable"
    } else {
        "resolved"
    };
    let info = json!({
        "status":status,"input_taxid":id,"merged_from":a.merged,"taxid":a.resolved,
        "species_taxid":a.species,"species":a.species.and_then(|s|a.names.get(&s)),"domain":a.domain,
        "snapshot_sha256":a.digests,"ancestry":a.ids,"scientific_names":a.names,"nuclear_code":a.code,
        "genetic_code":code.number(),"code_override":args.genetic_code.is_some(),
        "organism":format!("{organism:?}").to_lowercase(),"organism_override":args.organism.is_some(),
        "lineage_policy":if args.lineage.is_some() {"explicit"} else if args.lineage_map.is_some() {"mapped"} else if args.lineage_mode==Mode::Broad {"broad"} else {"specific"},
        "candidates":choices,"index_format":FORMAT,
        "selected":markers.as_ref().map(|m|json!({"name":m.name,"path":m.path,"sha256":m.hash})),
    });
    Ok(Taxonomy {
        organism,
        code,
        info,
        markers,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::sample::state::State;
    use sha2::{Digest, Sha256};
    use std::fs;

    fn unpack(root: &Path, name: &str) -> Result<PathBuf> {
        let dir = root.join(name);
        fs::create_dir_all(dir.join("hmms"))?;
        fs::write(
            dir.join("dataset.cfg"),
            format!("name={name}\ncreation_date=2026-01-01\nnumber_of_BUSCOs=1\n"),
        )?;
        let protein = "MKIWTYLEVHPQCPDSKTAF";
        fs::write(dir.join("ancestral"), format!(">0at99\n{protein}\n"))?;
        fs::write(dir.join("scores_cutoff"), "0at99 10\n")?;
        let mut hmm = format!(
            "HMMER3/f\nNAME 0\nLENG {}\nALPH amino\nHMM A C D E F G H I K L M N P Q R S T V W Y\n",
            protein.len()
        );
        for i in 1..=protein.len() {
            hmm += &format!("{i} 0.01{}\n", " 7.56".repeat(19));
        }
        fs::write(dir.join("hmms/0at99.hmm"), hmm + "//\n")?;
        Ok(dir)
    }

    #[test]
    fn unpacked_lineage_hash_covers_the_builder_input() -> Result<()> {
        let temp = tempfile::tempdir()?;
        let root = temp.path();
        let name = "toy_odb12";
        let dir = unpack(root, name)?;
        let mut inputs = Inputs::default();
        let lineage = select(
            root,
            &[name.into()],
            &root.join("out"),
            &mut inputs,
            Default::default(),
        )?
        .unwrap();
        fs::write(dir.join("scores_cutoff"), "0at99 11\n")?;
        let error = lineage
            .load(Default::default())
            .err()
            .context("accepted different cutoff")?;
        assert!(error.to_string().contains("lineage changed while indexing"));
        Ok(())
    }

    #[test]
    fn unpacked_inputs_and_inventory_remain_required_through_publication() -> Result<()> {
        for replay in [false, true] {
            for change in [
                "hmms/0at99.hmm",
                "scores_cutoff",
                "hmms/new.hmm",
                "ancestral",
            ] {
                let temp = tempfile::tempdir()?;
                let root = temp.path();
                let out = root.join("out");
                let name = "toy_odb12";
                let dir = unpack(root, name)?;
                let open = |resume| -> Result<_> {
                    let mut inputs = Inputs::default();
                    let lineage =
                        select(root, &[name.into()], &out, &mut inputs, Default::default())?
                            .unwrap();
                    let plan = json!({"sha256":lineage.hash});
                    let mut state = State::open(&out, resume, inputs, plan, &["markers"])?;
                    state.stage("markers", &[], |_| {
                        assert!(!resume, "expected replay");
                        Ok(json!({"source":lineage.load(Default::default())?.source}))
                    })?;
                    Ok(state)
                };
                let mut state = open(false)?;
                if replay {
                    drop(state);
                    state = open(true)?;
                }
                let path = dir.join(change);
                if change == "ancestral" {
                    fs::remove_file(path)?;
                } else {
                    let incoming = root.join("incoming");
                    fs::write(&incoming, "replacement")?;
                    fs::rename(incoming, path)?;
                }
                let error = state.finish(json!({})).unwrap_err();
                assert!(
                    error.to_string().contains("lineage inventory changed"),
                    "{error}"
                );
                assert!(!out.join("summary.json").exists());
            }
        }
        Ok(())
    }

    #[test]
    fn valid_same_name_index_replacement_cannot_change_planned_evidence() -> Result<()> {
        let temp = tempfile::tempdir()?;
        let root = temp.path();
        let cache = root.join("completeness").join(FORMAT);
        fs::create_dir_all(&cache)?;
        let name = "toy_odb12";
        let path = cache.join(format!("{name}.idx"));
        let dir = unpack(root, name)?;
        let index = db::directory(&dir, Default::default(), &db::fingerprint(&dir)?)?;
        let install = |source| -> Result<()> {
            let mut bytes = vec![source; 64];
            index.write(&mut bytes)?;
            let checksum = Sha256::new()
                .chain_update(name)
                .chain_update(&bytes)
                .finalize();
            bytes.extend_from_slice(&checksum);
            let next = root.join("replacement");
            fs::write(&next, bytes)?;
            fs::rename(next, &path)?;
            Ok(())
        };
        install(b'a')?;
        let mut inputs = Inputs::default();
        let lineage = select(
            root,
            &[name.into()],
            &root.join("out"),
            &mut inputs,
            Default::default(),
        )?
        .unwrap();
        assert_eq!(lineage.load(Default::default())?.source, "a".repeat(64));
        install(b'b')?;
        assert!(inputs.verify().is_err());
        let error = lineage
            .load(Default::default())
            .err()
            .context("accepted replacement")?;
        assert!(error.to_string().contains("lineage index changed"));
        let fresh = select(
            root,
            &[name.into()],
            &root.join("out"),
            &mut Inputs::default(),
            Default::default(),
        )?
        .unwrap();
        assert_eq!(fresh.load(Default::default())?.source, "b".repeat(64));
        Ok(())
    }
}
