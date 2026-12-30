# Short-read diversity and phasing in MinTx

The profile and phased FASTA options ship in MinTx 0.11.0. The measurements
below used development builds based on 0.9.2. For the cost of selecting
representatives directly from fragment links, see [native phase selection](diversity_representatives.md#native-runtime).

**Keep the primary catalog and defaults.** The [profile](profile.md)
describes expressed RNA. The [phased FASTA](phasing.md) resolved some
local disagreements and introduced others. Together they cost about 5×
the default wall time. Neither establishes genomic
heterozygosity (H), DNA genotypes, ploidy or donor count.

[Plants](#plant-assemblies) · [Simulations](#known-truth-simulations) ·
[Bank voles](#bank-vole-liver) · [Costs](#release-costs)

## Libraries and replay

The [sample table](evidence/diversity_samples.tsv) covers 67 RNA libraries,
99 FASTQ files and 52.4 million fragments (mates count once). Take the first
`fragments` in ENA source order. Per file, SHA-256 covers only the exact
decompressed bytes of complete records in the prefix (`prefix_sha256_*`)
or reserved interval (`held_sha256_*`). `unknown` means no confident label.
`.` marks nulls. Totals can repeat genes across libraries.

* The 29 main Arabidopsis libraries used one million fragments each.
  The `split` into 5 `development` and 24 `test` libraries preceded scoring.
  Later analyses reused them.
  * [Cubillos et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC4277215/)
    ([GSE43560](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE43560))
    studied seven individual reciprocal Col × Cvi F1s and four equal
    parental pools of two plants per line. The methods specify RNA.
    GEO entry GSM1065343 mentions cDNA.
  * [Fort et al.](https://onlinelibrary.wiley.com/doi/10.1111/tpj.13740)
    used six pools of about 300 triploid embryos each from reciprocal
    Col 2x and C24 4x crosses.
  * [Song et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC7203931/) used
    12 single plants with ERCC, two per strain (C24, Wa, Ws) at each
    ploidy (2x, 4x).
* The [wheat](https://pmc.ncbi.nlm.nih.gov/articles/PMC5303294/) `supplement`
  used four libraries (two 3x, two 6x), 500,000 pairs each, donors unknown.
* The 23 `external` Arabidopsis libraries comprise
  [GSE217278](https://www.frontiersin.org/journals/plant-science/articles/10.3389/fpls.2022.1070397/full)
  (Col background or h1 crossed with Ler, five embryo and six endosperm
  samples, 400,000 PE150 pairs each) and [GSE52806](https://elifesciences.org/articles/3198)
  (Col/Cvi, eight crosses and four selfs, 500,000 SE40/80 reads each).
  Tissue ploidy is nominal. Donor counts are unknown. Imprinting and
  contamination may affect ratios.
* `constituents` covers 11 bank vole runs.

Use the same local regular files with separate destinations. Omit
`-2 R2.fq.gz` for single-end reads. Supply no donor, ploidy or SNP labels.

```sh
mintx assemble -1 R1.fq.gz -2 R2.fq.gz -t 4 --no-default-outputs \
  --representatives rep.fa --report report.tsv -o full.fa \
  --profile-out profile.json --phased-out alt.fa
```

Omit the last two options for the baseline. Primary FASTA, representatives
and non-timing report fields matched. Compare full catalogs from the same
invocation (primary → alternate). Require identical order, lengths and IDs
after stripping terminal `.phased`.

### Reading the tables

Join [effects](evidence/diversity_effects.tsv) and
[signals](evidence/diversity_signals.tsv) by sample `id`, one row per run.
Blind diagnostics use the first 100,000 fragments up to 30 million bases
across mates. Rates are fractions.

* `site_fraction` = `biallelic` / `callable` contexts. Its use as an H proxy
  requires one declared donor without declared haploidy. `expressed_pi`
  averages the probability of different fragment votes across callable
  contexts. `median_depth` counts fragments.
* `maf_median` gives median minor allele frequency. `low_maf`, `multi` and
  `hap_gt2` give shares with MAF <0.20 at depth ≥50, >2 alleles at variable
  sites and >2 haplotypes in informative `phase_windows`, respectively.
  `duplicate_fraction` measures repeated fragments. `template_fraction`
  gives the replicated biallelic share and `replicated_*` counts by depth.
* `dosage`, `excess` and [two-parent RNA contribution](diversity_dosage.md)
  describe the spectrum. `reason` and `excess_reason` explain abstentions
  for `two_parent` and `excess`. The conditional ratio abstained in all
  56 plant libraries. `central` counts callable central positions and
  `near_windows` / `near_positions` count qualifying windows and differences.
  `plus_fraction` and `plus_pi` add [nearby variation](diversity_nearby.md)
  to the site fraction and π. These additions never select bases.

## Plant assemblies

Use nuclear Arabidopsis TAIR10 transcripts at Salmon 2.13.0 TPM ≥1
(low 1 to <5) and minimap2 2.30 `-x asm5 -c --secondary=yes -N 20`.
In `bench/orf_default_comparison.py`, `score` finds maximum one-to-one
matches with block ≥100 bases, identity ≥95% and both lengths covered
≥90% (`bi90`, low subset `low90`) or ≥95% (`bi95`). Genomic split alignments
in `bench/evaluate_real_rnaseq_assemblies.py` flag possible chimeras.
All four counts stayed equal per library. Wheat lacks these scores.

| Split | Libraries | Records | Changed | Bases changed | bi90 | bi95 | low90 | Chimera candidates |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| test | 24 | 649,670 | 1,075 | 1,192 | 7,913 | 2,302 | 106 | 427 |
| external | 23 | 199,852 | 65 | 66 | 1,840 | 430 | 0 | 6,044 |

### Parental markers

Use distinct syntenic substitutions relative to Col from
[Jiao et al.](https://www.nature.com/articles/s41467-020-14779-y)
([data](https://1001genomes.org/data/legacy_projects/MPIPZ/MPIPZJiao2020/releases/current/strains/)).
Map to the genome with minimap2
`-x splice:hq -u b -C5 -c --secondary=yes -N 20 --cs=short`. Fix primary
placements (`tp:A:P`, MAPQ ≥30, identity ≥98%, query coverage ≥95%).
Count a switch when successive SNPs differ in parental origin. Each site
must be assignable to a parent in both sequences. Count distinct
coordinate–parent combinations lost or gained per catalog. `both_*` counts
coordinate pairs with both parental combinations.

| Marker subset | Libraries | Pairs | Switches | Repaired / introduced | Alleles lost / gained | Both |
|---|---:|---:|---:|---:|---:|---:|
| F1 | 6 | 123,062 | 23,259 → 22,967 | 315 / 23 | 47 / 263 | 10,217 → 10,431 |
| Parent pools | 3 | 60,302 | 11,281 → 11,143 | 151 / 13 | 22 / 135 | 4,822 → 4,933 |
| Triploid embryos | 5 | 227,025 | 40,945 → 40,463 | 582 / 100 | 80 / 435 | 18,922 → 19,299 |
| Test total | 14 | 410,389 | 75,485 → 74,573 | 1,048 / 136 | 149 / 833 | 33,961 → 34,663 |
| External | 19 | 163,456 | 19,334 → 19,301 | 47 / 14 | 8 / 39 | 6,495 → 6,527 |

Switches fell in all 14 comparable test libraries. Distances of 26–75 bp
accounted for 813 fewer switches and 151–250 bp added eight. Of 19 external
libraries with markers, 12 improved and seven tied. The stricter independent
paired mode in `bench/diversity_markers.py` excludes split alignments and
uncallable pairs. It gave 75,440 → 74,528 over 410,290 test pairs and
19,270 → 19,237 over 162,994 external pairs. Pairs can share loci. Neither
proxy verifies individual switches or proves fewer genomic errors.

Local read support, π, replication, coverage and noise (`error_proxy`) guide
the conservative rule. All 24 test libraries used r = 2 starts per allele
(`min_starts`) and matched the fixed-two control, showing no adaptive
advantage. We rejected fixed k = 27 with error correction. It gave 7,893
versus 7,913 bi90 matches, 450 versus 427 chimera candidates and more
switches in all 14 comparable libraries.

Recount offline from the project root.

```python
import csv

def rows(name):
    with open(f"docs/evidence/diversity_{name}.tsv", encoding="utf-8") as f:
        yield from csv.DictReader(f, delimiter="\t")

split = {r["id"]: r["split"] for r in rows("samples")}
for s in ("test", "external"):
    data = [r for r in rows("effects")
            if split[r["id"]] == s and r["pairs"] != "."]
    keys = "pairs", "switch_before", "switch_after"
    print(s, len(data), [sum(int(r[k]) for r in data) for k in keys])
```

## Known-truth simulations

[Simulation totals](evidence/diversity_simulated.tsv) use the
[full benchmark](diversity_benchmark.md) `bench.diversity_benchmark`,
CPython 3.11.17, one thread, 38 default settings per seed. Use `--seeds`
31,79 (development), 114,228,451 (test), 733,1039,1741 (fresh) and
110101,110102,110103 (novel) separately. Designs repeat per seed.
`all` includes `twin_pool`. Two donors (AA + BB) duplicate one AB donor's
FASTQ and blind evidence despite different H. Sum `distinct` rows outside
development to omit duplicates. `single` and `pool` partition these cases.
`two` counts libraries with r = 2.

`_0` and `_1` denote primary and alternate. Simulated near recovery differs
from bi90. One-to-one matches require ≥90% of both lengths, ≥98% identity,
no N and one true haplotype compatible at every covered SNP. Exact requires
identity through both ends. Minor haplotypes have <20% RNA share. Adjacent
calls on fixed primary placements conflict if no haplotype fits both.

| Cases | Libraries | Near | Exact | Minor near | Incompatible | Common pairs |
|---|---:|---:|---:|---:|---:|---:|
| Single | 279 | 10,342 → 11,034 | 1,034 → 1,050 | 638 → 638 | 17,251 → 15,770 | 261,708 |
| Pool (2–16 donors) | 54 | 4,078 → 4,076 | 414 → 414 | 3,307 → 3,305 | 398 → 391 | 99,362 |
| Distinct | 333 | 14,420 → 15,110 | 1,448 → 1,464 | 3,945 → 3,943 | 17,649 → 16,161 | 361,070 |

Net gains were 690 near and 16 exact matches. Both near losses involved
minor haplotypes in pools. Among common pairs, 1,517 became concordant
and 29 became discordant. `*_increased` and `*_decreased` count libraries.

In a [separate study](diversity_nearby.md), adding nearby variation reduced
H mean absolute error per 1,000 bases from 5.084 to 2.164 in 192 core
evaluation cases and 5.184 to 2.269 in 192 fresh cases. Overlap can double
count sites. Errors rose for sparse variation and some zero-H paralogs.

### Exploratory classification

An offline rule used eight metrics. Double MAF p10, p50, p90 and imbalance
for scale. Also use `low_maf`, `multi`, `hap_gt2` and `template_fraction`.
Average absolute differences over ≥5 shared metrics. Per class, average
the nearest template distances from seeds 31 and 79. Choose the closest,
favoring lower ploidy or single on ties.
Abstain if any class is incomparable.

Forced ploidy predictions matched 14/24 test libraries. The rule labeled
all eight known pools single and missed the vole pool too. Choosing primary
for predicted pools or ≥3x improved neither plant switch total over using
all alternates. MinTx omits this classifier. It makes no ploidy or pooling
calls and has no donor-driven mode.

## Bank vole liver

All 11 [Konczal et al.](https://pubmed.ncbi.nlm.nih.gov/24119300/) PE100
runs (PRJNA222572) cover ten animals and one physical pool of equal amounts
of their total RNA mixed before mRNA selection. Fit on the first million
pairs per library without genotypes. Reserve the next million for checks.
Join [constituents](evidence/diversity_constituents.tsv) by `id`. Keep
`donor` as text, including `021`.

[Study data](https://doi.org/10.5061/dryad.bh23t)
([archive](https://zenodo.org/records/4973304)) gave 23,679 distinct
genotyped C3W contig–position sites from 23,682 rows. `H_panel` divides
heterozygotes by ascertained sites (undefined for the pool). `pi_panel`
averages 2p(1−p) using genotype allele shares or all ten donors equally.
Same-study ascertainment limits comparisons to ranks. Individual
`H_panel` spanned 26.99%–30.13%. Spearman correlations were 0.176 with
blind `site_fraction` and 0.382 with `median_biallelic_rate` over ten
non-overlapping 100,000-pair blocks. Heterogeneous excess appeared in
3/10 pool and 3/100 individual blocks. The rest abstained. One pool cannot
measure sensitivity. All 11 first-block two-parent ratios abstained.

Of 161,534 outputs, 174 changed at 188 bases. With independent
[RefSeq GCF_982192425.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_982192425.1/)
RNA targets and Salmon on reserved pairs, bi90 stayed at 12,479.
On primary C3W transcript coordinates, bases absent from donor genotypes
(`wrong_*`) stayed at 202/318,438 calls for individuals and 17/45,633 for
the pool. Consecutive pairs unexplained by any single contributing genotype
(`no_donor_*`) stayed at 301/264,148 and 62/38,848. Neither tests true phase.

At zero-based edit offsets 10, 40 and 70, count distinct strand-normalized
81-mers unique to one edit-window set and present exactly in ≥2 different
withheld fragments. Support was 100 → 122 summed over individuals and
7 → 6 in the pool. `gained` / `lost` also exclude words anywhere in the
opposite catalog (94 / 7 and 6 / 0). Net gains need not equal support changes.

### Post hoc panel comparison

For [locus counts](evidence/diversity_loci.tsv), a temporary trace build
reproduced release JSON bytes on all 110 blocks. After blind
measurement, match callable 12+12 flanks uniquely anywhere on either C3W
strand for 25- and 55-base spans separately. Count once per library, block
and panel coordinate if either window is callable. Within the fitting
million, `first` is block one, `remaining` the next nine and `all` both.
Distinct library–locus and locus counts are non-additive across blocks.

`het` and `fixed` describe individual genotypes. Pool sites vary among donors.
`adjacent` requires another diverse marker within 12 bases for that sample.
`site` and `near` count callable direct and nearby (central seven) positions,
`both` their intersection. `*_any` or `hit` accepts a direct biallelic event
or qualifying nearby difference. `*_pair` requires exact panel reference
and alternate bases. `any_pair` counts either recovery,
`duplicate_pair` both and `increment` nearby alone. `both_*` requires both
callable and `both_union` credits either recovery. This de-duplication
applies only to validation. JSON sums remain additive.

With `neighborhood=all`, `site_pair` → `any_pair` across all blocks gave
424 → 437 of 698 heterozygous observations, 1 → 2 discordances among 3,243
fixed and 79 → 80 of 312 pool observations. Where both were callable,
heterozygous recovery was 45 → 49 of 53. Block one gave 35 → 35 of 55
heterozygotes (37 directly callable), 0 → 0 of 302 fixed and 5 → 5 of 26
pool observations. Only 241 distinct panel coordinates appeared.
Ascertainment, expression and reference bias preclude global sensitivity
estimates. No tuning used these results.

## Release costs

Apple M2 Max, 64 GB, Darwin 27.3, rustc 1.100.1 release. Use the command
above (`-t 4`) and identical gzip inputs. SRR649742, SRR649738,
SRR11093799 and SRR5120188 used one million fragments each. DRR016127
used a separate PE101 panel of one million pairs outside the 67. SRR649741
used two million SE100 reads.

One warm-up and eight balanced interleaved repeats per sample per mode
(four modes) gave 216 runs, 192 measured. Primary and representative FASTAs
and non-timing report fields matched. Optional files were deterministic.
Take median paired time ratios or peak RSS differences per sample, then
medians across samples. Wall ranges span sample medians.

| Mode / comparator | Wall | CPU | Peak RSS change |
|---|---:|---:|---:|
| Current default / pre-feature | 0.974× | 0.992× | +1.30 MiB |
| Profile only / current default | 1.305× (1.174–1.426) | 1.160× | −0.21 MiB |
| Profile and alternate / current default | 4.859× (4.444–6.607) | 4.523× | +71.70 MiB |

One-minute host load (19.8–124.4) limits timing comparisons. No baseline
speedup is established.

| SHA-256 | Digest |
|---|---|
| Evaluation binary | `01e41ca0f8d9e65553fb928b26cde28af995ea2e24117c4de25a2a347d43faa4` |
| Pre-feature binary | `adc7b0812f367540dafd9b210b07b343c63670d920e21ee86a443cf39f5fe77b` |
| [Build inventory](diversity_benchmark.md#optional-fixed-policy-controls) | `0c97a621e2220782f9d252ee9a96743da2af9c7ca6a7c156018c7d028d23adad` |
