# Protein filtering on six eukaryotes

[`mintx select --coding-map`](v3.md#protein-filtering) now filters proteins by default.
At 5 million pairs per species with standard groups, filtering reduced duplicated markers from 107 to 37 but cost 1,369 matches relative to the original coding selection. Adding fragment counts gave 201 more matches than filtering alone.

These runs used no `--recovery` flag. The [recovery comparison](selection_recovery.md) tests `balanced` and `sensitive` against the same protein filtering defaults. To replay either protein mode below with a matching v3 report, replace both translation flags with [`--assembly-report report.tsv`](v3.md#protein-filtering). Keep `--fragment-counts` explicit for `supported` and omit the report for `--no-protein-filter`.

## Recovery and selection time

The [earlier comparison](representative_selection.md) describes the inputs, scoring and limitations.
`base` uses standard groups at 5M pairs. Distinct groups at 5M (`distinct`) and standard groups at 1M (`nested`) are sensitivity checks only. The nested sample retains the 5M eligible targets. No independent species were used for validation.

The historical mode labels correspond to these options in the current CLI.

| Mode | Options with `--coding-map map.tsv` | Ranking |
|---|---|---|
| `coding` | `--no-protein-filter` restores the original coding rules | Seven columns ending in `reason` |
| `protein` | The default without counts, equivalent to explicit `--protein-filter` | Adds `protein_witness` |
| `supported` | `--fragment-counts quant.tsv` from a full short-read fit | Adds `protein_witness` |

Both protein modes require the same genetic code and ORF starts as assembly. The opt-out rejects translation and count options. Selection never infers a counts file or runs quantification.

| Tag | Mode | Records | Matches | Short | Loss | F1 90 | C | D | Candidate chimeras | Select (s) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| base | coding | 130,855 | 17,921 | 71 | 5.215% | 15.1257% | 514 | 107 | 0.5024% | 0.581 |
| base | protein | 114,631 | 16,552 | 91 | 12.456% | 15.2865% | 513 | 37 | 0.3662% | 1.624 |
| base | supported | 114,120 | 16,753 | 88 | 11.393% | 15.4818% | 513 | 32 | 0.3668% | 1.622 |
| distinct | coding | 133,805 | 18,015 | 71 | 4.718% | 15.0050% | 514 | 116 | 0.5142% | 0.618 |
| distinct | protein | 118,759 | 16,721 | 91 | 11.562% | 15.1331% | 514 | 48 | 0.3802% | 1.668 |
| distinct | supported | 118,319 | 16,900 | 88 | 10.615% | 15.3002% | 515 | 45 | 0.3856% | 1.695 |
| nested | coding | 56,820 | 8,003 | 55 | 4.873% | 10.1504% | 331 | 42 | 0.4326% | 0.251 |
| nested | protein | 53,867 | 7,695 | 72 | 8.534% | 10.0277% | 332 | 20 | 0.4015% | 0.644 |

Counts sum across species. One-to-one RNA matches require ≥90% coverage of both sequences, ≥95% identity and ≥100 bp. The Short column counts matches from queries <500 nt. Loss = 1 − total matches / full matches (18,907 at 5M, 8,413 at 1M).

F1 90 (200 × matches / (records + targets) in percent) and candidate chimera rates are unweighted species means. C (complete, including D) and D (duplicated) count native MinTx markers out of 125 per species, 750 total. These estimates are separate from official BUSCO scores.

Base D rates were 14.27% for `coding`, 4.93% for `protein` and 4.27% for `supported`. Compared with `coding`, `supported` had 1,168 fewer one-to-one matches overall, including 901 fewer in rice.

Provisional goals were F1 90 ≥15%, pooled loss ≤6%, C ≥68.4%, D ≤5%, candidate chimeras ≤0.50% and added wall time ≤20%. **No base mode met all goals.** Coding exceeded the D and chimera limits. Both protein modes reached 68.4% C and met the D limit but exceeded the loss limit. Even with protection for partial ORFs, short matches fell well below the full catalog's 161. Keep the full FASTA for short transcripts and alternative isoforms.

Base marker transitions use coding as the starting point. S means single complete, F fragmented and M missing. All unlisted markers stayed unchanged.

- `protein` had 69 D→S, 37 D→D, 1 D→F, 1 S→F, 1 S→M, 2 M→S and 1 F→M.
- `supported` had 75 D→S, 32 D→D, 1 S→F, 2 S→M and 2 M→S.

## Duplicated markers and recovery limits

The [standard 5M diagnostic](evidence/protein_diagnostics.tsv) counts each unordered pair of full hits once per D marker. It compares the longest complete ATG ORFs (≥100 aa) for equality, then strict contiguous containment. Near requires a longest common subsequence (LCS) covering ≥95% of the **longer** protein. LCS counts residues in order with gaps allowed and does not measure alignment identity.

| Input | Unit | Exact | Contained | Near | Other | Missing ORF | Total |
|---|---|---:|---:|---:|---:|---:|---:|
| Full | Pairs | 271 | 60 | 156 | 217 | 26 | 730 |
| Full | D markers | 70 | 13 | 47 | 73 | 10 | 213 |
| Coding | Pairs | 59 | 32 | 60 | 105 | 0 | 256 |
| Coding | D markers | 10 | 14 | 27 | 56 | 0 | 107 |

Each marker takes its worst pair class. Other (two proteins failing all tests) takes precedence over missing ORF (either protein absent), then near, contained and exact. All pairs were exact, contained or near for 130 of 213 full and 51 of 107 coding D markers. Of the 256 coding pairs, 205 shared a group. Similarity alone cannot distinguish isoforms from duplicated genes.

Rerunning the same diagnostic on `supported` found no identical or contained protein pairs among its 32 D markers. Seven had only near pairs, all across groups.

**The 6% loss limit requires at least 17,773 matches.** Enforcing all same-group conflicts from equality, containment or ≥95% LCS of the **shorter** protein on the full catalog allows at most **17,526**. Within each group the audit assigns queries by decreasing protein length then ID to the first clique where they conflict with every member, starting a new clique if needed. Each clique can supply at most one match. Maximizing one-to-one matches over the union of each clique's targets while ignoring conflicts between cliques gives an optimistic upper bound.

This theoretical bound applies only to that rule and panel. The filter checks equality globally, limits work per group and uses the longer length for LCS when both proteins have unique support. Earlier survivors serve as witnesses before depth ranking and output caps. These runs used no caps.

## Reproduction and cost

Follow the [assembly protocol](representative_selection.md#protocol-and-commands). Use the same full FASTA IDs and sequences, confidence table and map across modes. Set `code=6` for *Tetrahymena* and `code=1` otherwise. Use `--orf-starts atg` for assembly and both protein modes. Selection needs no marker data or reference RNA alignments.

```sh
mintx select --transcripts full.fa --support confidence.tsv --coding-map map.tsv \
  --no-protein-filter --ranking coding.tsv -o coding.fa
mintx select --transcripts full.fa --support confidence.tsv --coding-map map.tsv \
  --genetic-code "$code" --orf-starts atg \
  --ranking protein.tsv -o coding_nr.fa
```

For `supported`, reuse the matching full `quant.tsv`. Run the separate `mintx quant` command only if that fit is unavailable.

```sh
mintx quant --transcripts full.fa -1 reads_1.fq.gz -2 reads_2.fq.gz \
  --threads 4 -o quant.tsv
mintx select --transcripts full.fa --support confidence.tsv --coding-map map.tsv \
  --genetic-code "$code" --orf-starts atg \
  --fragment-counts quant.tsv --ranking supported.tsv -o supported.fa
```

Coding controls matched the earlier FASTAs byte for byte. Repeats reproduced [FASTA and ranking hashes](evidence/protein_selection.tsv). Direct RNA and genome realignments of all 12 new base FASTAs confirmed the subset scores.

On macOS with an Apple M2 Max, we timed only the local release `select` command including ranking and uncompressed FASTA output. Each base mode had one warmup and five timed runs per species in rotating order. Times sum species medians. Other tags had one timed run per species and mode.

Base peak RSS across species was 121,520,128 bytes for coding, 137,969,664 for protein and 140,279,808 for supported. For rough context, selection took 0.70% (coding) and about 1.94% (both protein modes) of the [earlier 83.48 s standard assembly](representative_selection.md#group-diagnostics-and-cost). Timing excludes quantification. Without an existing fit, `supported` requires an extra pass over paired reads for the default full `mintx quant` fit. End-to-end overhead remains unmeasured.

Rerun native completeness on each output. The [audit](../bench/protein_redundancy.py) takes eligible target IDs as a JSON array and restricts the full RNA PAF including secondary hits to input FASTA IDs. Repeat for `full.fa` with its own marker TSV and output path.

```sh
python3 bench/protein_redundancy.py --fasta coding.fa --map map.tsv \
  --markers coding.markers.tsv --genetic-code "$code" \
  --eligible eligible.json --paf full.rna.paf --output coding.audit.json
```
