**Language:** [中文](README.md) | [English](README_EN.md)

# RefAnno: Multi-source Gene Structure Integration and Representative Transcript Refinement

> **What this tool does, in one sentence:** RefAnno integrates multiple candidate gene predictions (GFF3/GTF) — optionally combined with short-read RNA-seq, homologous proteins and PacBio Iso-seq — into one coherent, evidence-checked **protein-coding gene set** (main output: `final.gff3`), recording why each gene was retained and why its representative transcript was chosen. It integrates and refines candidate gene models; **it does not invent new genes from scratch**.

**RefAnno is a good fit if you:**
- Have several conflicting gene sets (e.g., ANNEVO, Helixer, Tiberius, BRAKER, EGAPx, EviAnn, miniprot) and do not know which to keep;
- Prefer auditable evidence over black-box scores or simple majority voting;
- Want to combine automatic integration with **manual curation (e.g., GSAman)** so human reviewers only spend time on the loci that actually need a human eye.

**Three design principles:**
1. **Never invents genes.** Every output gene comes from your input candidate models. RefAnno does not stitch unrelated fragments into new loci.
2. **No "longer is better" bias.** Representative selection gives **no bonus for exon count, UTR length or CDS length**.
3. **Protein homology retains and ranks — it never vouches for wrong junctions.** Homologous protein alignments can retain or prioritize a model, but cannot supply splice-junction support to an incorrect intron chain.

---

## ⚠️ What you get in v1.5.0: which output file should you use?

In v1.4.x, getting all retained genes meant opening two files (`final.gff3` and `weak.gff3`) at once. Starting with **v1.5.0**, the default main output **`final.gff3` contains all retained genes** (both the high-confidence and weak-support tiers) in one ready-to-use file. If you want only the stricter high-confidence subset, simply use `high_confidence.gff3`.

| File | What is inside | When to use it |
|---|---|---|
| **`final.gff3`** | **All retained genes (high-confidence + weak tiers combined)** | **Primary result for most users**: downstream analysis, comparisons and benchmarks out of the box |
| `high_confidence.gff3` | **High-confidence tier only** (independent direct evidence or multi-source chain consensus) | When you want a stricter, conservative subset (same genes as v1.4.x `final.gff3`) |
| `weak.gff3` | **Weak-support tier only** (models retained via family-indirect evidence, trusted-source channel, etc.) | To inspect the weaker-supported genes separately |
| `final.proteins.faa` | Proteins translated from `final.gff3` transcripts | Proteins matching the main result |
| `high_confidence.proteins.faa` / `weak.proteins.faa` | Proteins of each respective subset | Proteins matching each subset |

**Upgrading from v1.4.x — quick cheatsheet:**
- Used to read `final.gff3` expecting only high-confidence genes? Read **`high_confidence.gff3`** instead (same gene set, plus an `annotation_tier` tag).
- Used to concatenate `final.gff3` and `weak.gff3` yourself? Just read **`final.gff3`** directly now.
- `weak.gff3` is unchanged. The two subsets are disjoint and their union equals `final.gff3` exactly.

**Filtering inside GFF3:** every `gene` row carries an **`annotation_tier`** attribute:
- `annotation_tier=high_confidence`
- `annotation_tier=weak`

Or skip manual filtering and load `high_confidence.gff3` or `weak.gff3` directly.

---

## Installation

### Option A: Conda + pip (recommended)

```bash
conda env create -f environment.yml
conda activate refanno
python -m pip install --no-deps .
refanno --version    # RefAnno 1.5.0
```

The environment provides Python, `pysam` and `miniprot`. The `--no-deps` flag prevents pip from re-installing packages already managed by Conda. You can also run RefAnno directly from the source directory without installing (`python3 RefAnno.py` or `python3 -m refanno`).

### Option B: Docker

```bash
docker pull ghcr.io/shengxinzhuan/refanno:1.5.0
docker run --rm -v "$PWD":/data -w /data ghcr.io/shengxinzhuan/refanno:1.5.0 --version
```

### Requirements
- Python ≥ 3.8, `pysam`;
- `miniprot` (called automatically when you supply `--proteins`);
- Optional: `minisplice` (for splice-site sequence scoring; compile from source — see below).

---

## Quick start

### Scenario A: You have RNA-seq (standard recommended run)

Prepare four inputs: **candidate GFF sets, genome FASTA, short-read RNA-seq BAM(s), and close-relative protein FASTA**.

```bash
refanno \
  --set annevo=ANNEVO.gff3 \
  --set helixer=Helixer.gff3 \
  --set egapx=EGAPx.gff3 \
  --set miniprot=miniprot.gff3 \
  --genome genome.fa \
  --bam RNA.sorted.bam \
  --proteins close_relative_proteins.faa \
  --threads 16 \
  --outdir RefAnno_out
```

- `--set` and `--bam` can be repeated. Evidence from multiple BAMs is pooled.
- RefAnno extracts splice junctions and CDS depth directly from BAMs — no pre-built junction table needed.
- Protein alignment runs automatically through `miniprot` and is cached by content fingerprint (changing inputs or parameters invalidates the cache automatically).

**First stop after the run:** open **`RefAnno_out/qc_report.html`** in any browser (works offline). Take **`RefAnno_out/final.gff3`** as your main gene set.

### Scenario B: No RNA-seq (predictions + homologous proteins only)

Simply omit `--bam`:

```bash
refanno \
  --set A=A.gff3 --set B=B.gff3 --set C=C.gff3 \
  --genome genome.fa \
  --proteins close_relative_proteins.faa \
  --threads 16 \
  --outdir RefAnno_out
```

- **Iso-seq is optional**, not a prerequisite: add `--isoseq isoseq.bam` if you have long reads (plus optional `--utr-consensus` to refine UTRs without changing CDS coordinates).
- Want sequence-level splice-site checks in transcriptome-free runs? Add `--minisplice` (details below).

### Scenario C: Human-in-the-loop curation with GSAman

RefAnno connects bidirectionally with [GSAman](https://github.com/CJ-Chen/GSAman) (a local, WYSIWYG gene-structure manual curator): **RefAnno ranks the riskiest loci so humans review only what matters, and curated models flow back into consensus.**

**Step 1 — RefAnno → GSAman (import into manual editor):**

```bash
cp RefAnno_out/final.gff3 RefAnno_out/final.gsaman.gff3
```
1. Open `final.gsaman.gff3` in GSAman (the `.gsaman` suffix enables GSAman edit mode on import);
2. Also load your genome FASTA and the RNA-seq BAM(s) from this run;
3. Load **`curation_sites.bed`** — your **review task list**: it contains only genes flagged for review, sorted from highest to lowest risk, with the primary issue encoded in the feature name (e.g., `internal_stop`, `homology_only`). Step through it from top to bottom;
4. Optional tracks: `supporting_junctions.bed` (junction support evidence) and `gene_confidence.bed` (evidence-tier background colors).

**Track colors and scores:**
- `Red`: contains an internal stop codon (highest priority);
- `Green`: exact Iso-seq support or complete short-read support with no review flags;
- `Yellow`: partial short-read support;
- `Orange`: retained only via homologous protein or tandem-family indirect evidence;
- `Grey`: no valid supporting evidence.

Column-5 BED scores are 0–1000 confidence values (tier base scores: isoseq_exact 900, short_read_complete 800, short_read_partial 550, homology_only 400, family_indirect 300, annotation_only 200; −30 per unsupported junction and −50 per review flag; internal stops pinned to 50).

**Step 2 — GSAman → RefAnno (re-import curated GFF3 back into consensus):**

Export your curated GFF3 from GSAman (e.g. `curated.gff3`) and feed it back as an input set alongside automated predictions:

```bash
refanno --set curated=curated.gff3 --set annevo=ANNEVO.gff3 --set egapx=EGAPx.gff3 \
  --genome genome.fa --proteins close_relative_proteins.faa \
  --trusted-set curated --threads 16 --outdir RefAnno_out_v2
```

`--trusted-set curated` allows single-source models in your curated set to pass retention. **It affects retention only — during representative ranking it never overrides models with direct RNA or protein experimental evidence.** Omit `--trusted-set` to treat the curated set as an ordinary pool member.

---

## How RefAnno makes decisions (3-minute overview)

RefAnno avoids opaque all-in-one scores by answering three separate questions:

### 1. Is the model structurally supported? (Labeled, not blindly deleted)
Each CDS intron is checked against transcript evidence:
- A junction is supported when short-read unique reads ≥ `--min-sj` (default 3) or Iso-seq molecules ≥ `--min-isoform-molecules` (default 2);
- `structure_status` summarizes evidence: `exact_isoseq` (full Iso-seq exact chain meeting molecule threshold), `supported` (all CDS junctions supported), `sequence_supported` (no RNA data, but all splice sites pass sequence scoring), `partial` (partial support), `unsupported` (RNA present without structural support) or `untested` (no RNA data).

**Key rule:** `structure_status` mainly guides representative ranking. A `partial` label **never deletes a locus by itself** — the gene can still be retained by multi-source consensus or protein support.

### 2. Should this gene be kept? (Evidence gates)
A model is retained if **any** of these gates passes:
1. **Multi-source consensus:** the exact CDS intron chain is supported by **≥2 input sets**;
2. **RNA evidence gate:** a single-source model retained by RNA must have **all** CDS junctions supported for multi-exon models (not just scattered junctions), or mean CDS depth ≥ `--rna-gate-min-depth` (default **20×**) for single-exon models. Exact Iso-seq chains passing molecule thresholds bypass this gate. This blocks spurious single-source structures built from stray alignments;
3. **Protein homology gate:** same-strand protein hit with **identity ≥ 0.3, coverage of model CDS ≥ 0.5 and coverage of query protein ≥ 0.5**, with no internal stop codon. Partial hits from different proteins are never stitched together to fake coverage;
4. **Trusted-source channel:** `egapx`, `eviann` (and alias `e`) are trusted by default; add your own with `--trusted-set NAME`. **Note:** trusted status affects retention only and never overrides models with direct experimental evidence in ranking;
5. **Tandem-family rescue:** true tandem duplicates are not wiped out just because multi-mapped reads diluted per-copy coverage. Candidate family members on the same strand (gap ≤ 20 kb, CDS length ratio ≤ 1.8, CDS block-count difference ≤ 1) sharing protein target or global protein similarity ≥ 0.7 may share **family-level** evidence (protein support, multi-mapping CDS coverage ≥ 0.5 with mean depth ≥ 5, or multi-mapping junctions at ≥3× the single-copy threshold). **Unique read depth, unique junctions and Iso-seq exact chains are never shared across copies.** Tandem members are labeled (`tandem` or `duplicate`), never merged or deleted.

### 3. Which model is the main representative? (Fixed evidence hierarchy)
For conflicting models on the same strand (reciprocal CDS overlap max direction > `--conflict-overlap`, default 0.3, so nested short models do not mask longer ones), primary representative selection follows a strict hierarchy:

**Iso-seq exact chain > short-read RNA-supported chain > direct protein-supported model > tandem-family support > multi-source consensus > trusted source**

Within a tier, candidates are compared by CDS completeness (`complete_cds`), structure coverage, Iso-seq molecule count, CDS depth and coverage — **never by exon count, UTR length or CDS length**.

- **Good losing chains can be reattached as alternative isoforms:** losing conflict models that are multi-exonic, have a complete ORF with CDS ≥ 150 bp (`--reattach-min-cds`), have full RNA junction support or independent protein support, and pass structural checks (`valid_alternative`) are reattached to the winning gene (`reason=locus_conflict_reattach`) — **without creating a new gene or replacing the primary representative**. At most 2 alternatives are reattached per gene (`--reattach-max-per-gene`), and total transcripts per gene default to 3 (`--max-isoforms`, range 1–3; set 1 to disable alternatives).
- **Antisense genes do not compete:** conflict resolution applies only to same-strand overlaps.

Two easy-to-read fields in outputs explain every call:
- `reason` (why retained): e.g., `2set_chain_consensus`, `unique_with_protein`, `tandem_family_support`;
- `selection` (why chosen as primary representative): e.g., `rna_structure_depth`, `protein_coverage`, `isoseq_chain_abundance`.

---

## Output files at a glance (grouped by what you actually need)

### Everyday files
| File | What it gives you |
|---|---|
| `final.gff3` / `final.proteins.faa` | **Main result**: all retained genes and their protein sequences |
| `high_confidence.gff3` / `high_confidence.proteins.faa` | High-confidence subset |
| `weak.gff3` / `weak.proteins.faa` | Weak-support subset |
| `qc_report.html` | Offline QC report in your browser: evidence distributions, input-set fates, anomaly warnings, top-risk genes |
| `decision_report.tsv` | Per-transcript audit table: structure status, evidence class, ORF status, `reason`, `selection`, `review` flags |

### For IGV and manual curation
- `review.gff3` — models flagged for review;
- `supporting_junctions.bed` — supported junctions of retained transcripts;
- `curation_sites.bed` — risk-ranked review task list (loads directly in GSAman or IGV);
- `gene_confidence.bed` — confidence-colored background track for all retained genes (BED9 itemRgb).

### When you want to trace "why did this gene survive?"
- `decision_events.tsv` — fate of every input model (primary, alternative or dropped) with reasons;
- `evidence_sources.tsv` — one row per `(transcript, evidence source)` mapping each retained transcript to its supporting GFF sets, BAMs, proteins and Iso-seq;
- `evidence_profile.tsv` — per-model summary with locus IDs, decision buckets, conflict roles, biotype, per-BAM intron support, minimum CDS depth and tandem-fusion/paralog-chimera candidate flags (flags are **review hints only**, never automatic deletions);
- `junction_evidence.tsv` — per-junction unique/multi reads, Iso-seq molecules and motifs;
- `input_fates.tsv`, `family_rescues.tsv`, `changes.tsv` (UTR edits), `feature_counts.tsv`;
- `summary.json` — run totals (`genes` = total genes in `final.gff3`, `final_genes` = high-confidence subset count, `weak_genes` = weak subset count, matching `output_tier` in `decision_report.tsv`);
- `run_manifest.json` — full reproducibility record: command line, parameters, versions, phase timings, peak memory and SHA256 checksums of all input and output files.

### Common parameters (defaults are benchmark-tuned)
| Parameter | Default | What it controls |
|---|---|---|
| `--threads` | 4 | CPU threads (8–16 recommended on multi-core nodes) |
| `--trusted-set NAME` | — | Add an input set name to trusted retention (default trusted: `egapx`, `eviann`, `e`) |
| `--max-isoforms` | 3 | Maximum transcripts per gene (1–3; set 1 for primary only) |
| `--min-sj` | 3 | Short-read unique reads required to support a junction |
| `--min-isoform-molecules` | 2 | Iso-seq molecules required to support a chain/junction |
| `--min-protein-identity` | 0.3 | Minimum protein sequence identity for protein gate |
| `--min-protein-coverage` | 0.5 | Minimum fraction of model CDS covered by protein hit |
| `--min-protein-query-coverage` | 0.5 | Minimum fraction of query protein aligned |
| `--rna-gate-min-depth` | 20 | Minimum mean CDS depth for single-exon single-source RNA retention |
| `--conflict-overlap` | 0.3 | Same-strand CDS overlap threshold defining conflicting models |
| `--id-prefix` | `REFA` | Prefix for output gene IDs (e.g., `REFA000001`) |
| `--gff-qualifiers` | off | Add `biotype`, `pseudo`, `partial` and noncanonical-junction attributes to GFF gene rows |
| `--utr-consensus` | off | Refine UTRs from Iso-seq local dominant chains (CDS unchanged) |
| `--citation` | — | Print citation info and exit |

Run `refanno --help` for the full list. Ablation switches (`--no-rna-gate`, `--no-family-rescue`, `--no-conflict-reattach`, `--keep-locus-conflicts`, `--uniform-source-weights`, `--no-splice-scores`, `--rank-by-source-weight`) are off by default and only needed for benchmark ablations.

---

## Optional: splice-site sequence scoring with minisplice

`minisplice` scores donor/acceptor splice sites from DNA sequence alone (no RNA needed). It is not on conda, so compile it once:

```bash
git clone https://github.com/lh3/minisplice && cd minisplice && make
```

Then pass `--minisplice /path/to/minisplice` to RefAnno:
- **Without RNA-seq:** multi-exon models with all splice-site scores ≥ `--min-splice-score` (default 2) get `sequence_supported` status (used in ranking; **cannot retain a gene on its own**);
- **With RNA-seq:** junctions with reads support but very low sequence scores get flagged with `weak_splice_sites` for review — often a sign of multi-mapping artifacts;
- **Better protein alignments:** when miniprot ≥ 0.16 is used, scores are passed via `--spsc` to improve distant homolog alignments;
- You can also supply a pretrained model (`--splice-model model.kan`) or precomputed genome scores (`--splice-scores scores.tsv.gz`) to skip training.

---

## Built-in tool 1: Validate gene structures with transcript evidence (`refanno validate`)

Checks any GFF3 (RefAnno output or EVM/Mikado/PASA results) against Iso-seq and/or short-read BAMs **without needing a reference annotation**. Classic use case — **hold-out validation**: run RefAnno without `--isoseq`, then test how well its retained models match held-out Iso-seq.

**Validate the complete output (just pass `final.gff3`):**
```bash
refanno validate \
  --gff RefAnno_out/final.gff3 \
  --genome genome.fa \
  --isoseq isoseq.bam --bam RNA.sorted.bam \
  --decision-report RefAnno_out/decision_report.tsv \
  --outdir validate_all
```

**Break results down by tier (high-confidence vs weak):**
```bash
refanno validate \
  --gff RefAnno_out/high_confidence.gff3 \
  --weak-gff RefAnno_out/weak.gff3 \
  --genome genome.fa \
  --isoseq isoseq.bam --bam RNA.sorted.bam \
  --decision-report RefAnno_out/decision_report.tsv \
  --outdir validate_by_tier
```

> **Common pitfall to avoid:** **Do not pass `--gff final.gff3 --weak-gff weak.gff3` together!** Since v1.5.0 `final.gff3` already includes weak-tier genes, doing so counts weak genes twice. For separate tier summaries, pass `high_confidence.gff3` and `weak.gff3` (which are disjoint).

Verdicts per transcript: `exact` (exact Iso-seq chain), `partial` (at least one supported junction), `depth_only` (coverage depth only), `none` (locus has reads but structure unsupported), `untestable` (no Iso-seq reads over the locus — excluded from rate denominators). Results are written to `validation.tsv` and `validation_by_class.tsv`.

## Built-in tool 2: Calibrate evidence tiers against a reference (`refanno calibrate`)

When you have a trusted reference annotation (e.g., from a closely related line), measure exact-match rates (with Wilson 95% intervals) per evidence tier and confidence color band:

```bash
refanno calibrate \
  --gff RefAnno_out/high_confidence.gff3 \
  --weak-gff RefAnno_out/weak.gff3 \
  --reference trusted_annotation.gff3 \
  --outdir calibration
```
To evaluate the complete retained output as a single set, pass `--gff RefAnno_out/final.gff3` alone (again, do not also pass `weak.gff3`). Outputs include `calibration_by_class.tsv` and `calibration_by_band.tsv`.

---

## Preparing input alignments (quick tips)

### Short-read RNA-seq with STAR
- **Only pass RNA-seq BAMs to `--bam`.** ATAC, Hi-C or DNA resequencing BAMs do not measure expression and will mislead CDS depth estimates (especially for single-exon genes). RefAnno warns at runtime if a BAM has <1% spliced reads (statistics recorded in `run_manifest.json`).
- Two-pass STAR alignment helps detect novel junctions. Keep `NH` (unique vs multi-mapping) and `XS` (strand) tags:

```bash
STAR --genomeDir star_index --readFilesIn sample_R1.fastq.gz sample_R2.fastq.gz \
  --readFilesCommand zcat --runThreadN 16 --twopassMode Basic \
  --alignSJoverhangMin 8 --alignSJDBoverhangMin 1 \
  --outFilterMultimapNmax 200 --outFilterMultimapScoreRange 50 --outFilterMismatchNmax 50 \
  --outSAMattributes NH HI AS nM NM MD jM jI XS MC --outSAMprimaryFlag AllBestScore \
  --outSAMtype BAM SortedByCoordinate --genomeLoad NoSharedMemory
samtools index -c Aligned.sortedByCoord.out.bam
```
RefAnno scans each BAM sequentially for junctions and CDS depth in one pass (indexing is not strictly required by RefAnno, but keep sorted/indexed BAMs for IGV).

### Optional Iso-seq with minimap2
```bash
minimap2 -ax splice:hq -ub --secondary=no -t 16 genome.fa isoseq.hifi.fastq.gz \
  | samtools sort -@ 8 -o isoseq.bam -
samtools index -c isoseq.bam
```
Use `-ub` (not `-uf`) to avoid negative-strand orientation bias. For lower-quality long reads use `-x splice` instead of `-x splice:hq`.

### Important warning about `--proteins`
**Use proteins from a close-relative species**, **not proteins predicted from the target genome itself**. Using self-derived proteins creates circular self-confirmation (predictors confirming their own mistakes and transposon ORFs). RefAnno warns you if more than 30% of protein hits have identity 1.0.

---

## FAQ

**Q1. How do `final.gff3`, `high_confidence.gff3` and `weak.gff3` relate?**
`final.gff3` is the complete retained set. `high_confidence.gff3` and `weak.gff3` are its two disjoint subsets, and together they equal `final.gff3`. Use `final.gff3` by default; reach for `high_confidence.gff3` when you want a more conservative set.

**Q2. I used RefAnno 1.4.x in an existing script that reads `final.gff3`.**
If that script expected only high-confidence genes, point it to `high_confidence.gff3`. If you wanted all retained genes, it now gets the right set directly from `final.gff3` without merging files yourself.

**Q3. Most genes are labeled `untested` — is something wrong?**
Not if you ran without `--bam` (and Iso-seq): `untested` simply means no transcriptomic evidence was supplied. Look at protein support and multi-source consensus, optionally enable minisplice sequence checks, and review weak-tier loci with GSAman.

**Q4. Why doesn't RefAnno merge two slightly different chains from two tools into a new chain?**
By design. RefAnno groups models by complete CDS intron chain rather than voting locally on individual boundaries, and never synthesizes chimeric genes from incompatible fragments.

**Q5. Is the output standard GFF3?**
Yes — standard GFF3 (`gene`, `mRNA`, `exon`, `CDS` with attributes), loadable in IGV or downstream tools. Enable `--gff-qualifiers` if you also want `biotype`/`pseudo`/`partial` hints (helpful for GenBank-style checks).

---

## Development & tests

Core modules live in `refanno/` (`cli.py` entry point, `adjudication.py` retention and ranking, `consensus.py` isoforms and UTRs, `output.py` files and reports, `validate.py` / `calibrate.py` subcommands, `audit.py` run manifests).

Install in editable mode and run the test suite:
```bash
python -m pip install --no-deps -e .
python -m unittest discover -v
```
Tests cover synthetic-BAM end-to-end workflows, protein retention, tandem rescue, conflict reattachment, RNA-gate ablations, cross-file consistency and golden-file fingerprints. If you intentionally change output formats, run `python -m tests.update_golden` and explain why in the commit. GitHub Actions runs the test suite on every push/PR and builds GHCR Docker images on `v*` tags.

Benchmark scripts comparing RefAnno with EVM, Mikado and PASA on matched input sets are in `bench/` (see `bench/README.md`).

## License and citation

RefAnno is released under the **MIT License** (see `LICENSE`).

Run `refanno --citation` for citation details; `CITATION.cff` enables Zenodo DOI generation per version. Please cite the exact software version you used (the RefAnno article is in preparation and will be listed here once published).
## Version history

### v1.5.1 (Jan 2027)
- **Fixed spurious multi-locus merging caused by cross-locus isoform attachment**: previously, with Iso-seq evidence enabled, isoform attachment and conflict reattachment could attach candidate models that conflict with neighboring retained loci to the wrong gene. Their CDS was then included in the gene's combined CDS footprint, producing spurious multi-locus merge calls in gene-level statistics and downstream analyses. Attached and conflict-reattached isoforms are now checked for CDS conflict against other retained primary representatives using the `--conflict-overlap` threshold. Pass `--allow-cross-locus-isoforms` to restore the previous behavior if needed.
- **Much faster Iso-seq evidence queries**: reworked `IsoIndex` with precomputed intron caches, direct lookup by exact CDS intron chain, and rarest-junction inverted lookup, plus faster overlap calculations. Model evaluation, UTR consensus, and output stages with Iso-seq inputs are substantially faster, with identical outputs.
- Added regression unit tests for the cross-locus isoform guard; full test suite passes.

### v1.5.0 (Jan 2027)
- Default main output `final.gff3` now contains all retained genes (high-confidence + weak tiers); added `high_confidence.gff3` for the high-confidence-only subset and an `annotation_tier` gene attribute.
