This repo contains a collection of pipelines to process scNMT sequencing data, intended for DKFZ A290 internal use.



# Important notes

- A lot of steps of the pipeline have issues with the Windows filesystem (e.g. the O drive). As a result, it is recommended to have **the pipeline folder, the output directory and the reference files all on a Linux volume** (e.g. scratch).
- Paths in the config file (see below) must be **absolute** paths and must not contain whitespaces.
- STAR requires a significant amount of RAM (up to 10 times the size of the unzipped genome) at indexing step. **Make sure your machine has enough RAM left.**

# Preparation
## Environment setup

The pipeline assumes avaiability of the following commands.

- `conda`
- `snakemake` >=9.19 (required for batch modules)

One way to get `conda` is to install Miniforge, following instructions on [their GitHub repo](https://github.com/conda-forge/miniforge), but feel free to choose any alternative.

Once `conda` is available, create a conda environment called "snakemake" and install necessary packages, which are `snakemake`, `pandas`, `xlrd` and `openpyxl`. To ensure portability, you can use the the provided environment file:

```bash
conda env create -n snakemake -f envs/snakemake.yaml
```

## Reference genome and annotation

For most popular species, these files can be downloaded from [EMSELBL](https://www.ensembl.org/index.html).

For mouse GRCm39 release 115, use the following commands:

```bash
curl -O https://ftp.ensembl.org/pub/release-115/fasta/mus_musculus/dna/Mus_musculus.GRCm39.dna_sm.primary_assembly.fa.gz
curl -O https://ftp.ensembl.org/pub/release-115/gtf/mus_musculus/Mus_musculus.GRCm39.115.gtf.gz
```

Similarly, for human GRCh38 release 115, use:

```bash
curl -O https://ftp.ensembl.org/pub/release-115/fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna_sm.primary_assembly.fa.gz
curl -O https://ftp.ensembl.org/pub/release-115/gtf/homo_sapiens/Homo_sapiens.GRCh38.115.gtf.gz
```

Decompress the downloaded references before configuring the pipeline, for example with `gunzip` on each `.fa.gz` and `.gtf.gz` file. Use the resulting `.fa` and `.gtf` paths in `snakeconfig.yaml`.

## Input layout

Organize data by batch, with separate modality folders inside each batch. For example, `batch_01` has both modalities, `batch_02` only cDNA, and `batch_03` only gDNA:

```bash
mkdir -p data/batch_01/cDNA/fastq data/batch_01/gDNA/fastq data/batch_02/cDNA/fastq data/batch_03/gDNA/fastq results
```

```text
scNMT_pipeline/
├── data/
│   ├── batch_01/
│   │   ├── cDNA/
│   │   │   ├── run1_meta.tsv
│   │   │   ├── run2_meta.tsv
│   │   │   └── fastq/
│   │   │       ├── <fqid>_R1.fastq.gz
│   │   │       ├── <fqid>_R2.fastq.gz
│   │   │       └── ... facility metadata and sidecar files
│   │   └── gDNA/
│   │       ├── metadata.tsv
│   │       └── fastq/
│   ├── batch_02/
│   │   └── cDNA/
│   │       ├── metadata.tsv
│   │       └── fastq/
│   └── batch_03/
│       └── gDNA/
│           ├── metadata.tsv
│           └── fastq/
└── results/
    ├── batch_01/
    │   ├── cDNA/
    │   └── gDNA/
    ├── batch_02/
    │   └── cDNA/
    └── batch_03/
        └── gDNA/
```

Only the modalities selected for a batch need data. Selecting `both` requires metadata and samples with FASTQ IDs in both modality folders; an empty or missing selected modality produces an error.

The pipeline discovers metadata tables (`.xls`, `.xlsx`, `.csv`, or `.tsv`) directly inside each selected `data/<batch>/<modality>/` folder. Keep unrelated tables inside `fastq/` so they are not interpreted as sample metadata. Facility metadata and sidecar files inside `fastq/` can remain in place.

Current facility tables, such as `48006_meta.tsv`, use `SAMPLE_NAME`, `FASTQ_FILE`, and `READ`, with one row for each mate:

| SAMPLE_NAME | FASTQ_FILE | READ |
| --- | --- | --- |
| cell_A | run1_cell_A_R1.fastq.gz | 1 |
| cell_A | run1_cell_A_R2.fastq.gz | 2 |

The pipeline derives the FASTQ ID (`run1_cell_A` in this example) by removing `_R1.fastq.gz` or `_R2.fastq.gz` and verifies that `READ` is `1` or `2` and matches the filename. The mate rows form one read pair. Legacy tables with `Sample Name` and `Unique ID / Lane` remain supported. The reader normalizes these formats internally without changing the metadata files. Rows with a blank `SAMPLE_NAME` are skipped only for `Undetermined*` FASTQs; other rows missing a sample name cause an error.

FASTQs are searched under the modality's `fastq/` folder, using either the flat layout shown above or the facility layout `<fqid>/fastq/<fqid>_R1.fastq.gz` and `<fqid>/fastq/<fqid>_R2.fastq.gz`.

Within one batch and modality, exactly matching `SAMPLE_NAME` values (or legacy `Sample Name` values) across metadata tables identify the same cell sequenced multiple times. Distinct FASTQ IDs are combined for that cell; repeated rows for the same FASTQ ID, including the two mate rows, contribute only one read pair. Keep sample names consistent across runs and use `samples` to select cells belonging to the dataset. Sample names, FASTQ IDs, and dataset names may contain only letters, digits, underscores, dots, and hyphens; sample names containing spaces remain unsupported. Different batches and modalities handle sample names and FASTQ IDs independently: identical names in different batches stay separate, and the pipeline does not intersect, match, or merge cells between modalities. Match cells manually using the generated outputs.

## Configuration

Copy `snakeconfig.example.yaml` to `snakeconfig.yaml`, set the shared reference paths, and list the batches to process:

```yaml
reference:
  genome: /absolute/path/to/genome.fa
  genes: /absolute/path/to/annotation.gtf
  star_index: /absolute/path/to/star_index
  biscuit_index: /absolute/path/to/biscuit/genome  # File prefix, not a directory.

batches:
  batch_01:
    modality: both
  batch_02:
    modality: cDNA
  batch_03:
    modality: gDNA

# Optional absolute overrides; defaults are data/ and results/ beside Snakefile.
# datadir: /absolute/path/to/data
# outdir: /absolute/path/to/results
```

Each batch must specify `modality: cDNA`, `gDNA`, or `both`. Batch IDs allow only letters, digits, and underscores; they name the input folders, output folders, and final matrices. cDNA uses STAR with UMITE (`star_umite`); gDNA uses BISCUIT with Methscan (`biscuit_methscan`).

`datadir` is the root containing the batch folders, and `outdir` is the output root. They default to `data/` and `results/` beside the `Snakefile`. All explicitly configured paths must be absolute and contain no whitespace.

### Shared references and existing indexes

The top-level `reference` settings apply to every batch. A batch may override individual reference fields through its own `reference` section. `reference.genes` is required for cDNA. `reference.genome` is required for gDNA and when building a STAR index; a cDNA-only batch using an existing STAR index can omit it. Use uncompressed genome and annotation files.

Supply either or both index settings to reuse existing indexes and skip the corresponding index builders:

| Setting | Value and required files |
| --- | --- |
| `reference.star_index` | Absolute directory containing `Genome`, `SA`, `SAindex`, and `genomeParameters.txt`. |
| `reference.biscuit_index` | Absolute prefix whose files have suffixes `.bis.amb`, `.bis.ann`, `.bis.pac`, `.dau.bwt`, `.dau.sa`, `.par.bwt`, and `.par.sa`. For `/refs/biscuit/genome`, one required file is `/refs/biscuit/genome.bis.amb`. |

Use indexes compatible with the aligner version and reference genome/annotation for the batch. Validation checks that the required files exist; it cannot verify that compatibility. Multiple batches may share supplied indexes. STAR shared-memory cleanup waits for all alignments using the same index and does not make an existing batch's counting depend on a newly added batch.

If `reference.star_index` is omitted, the workflow generates one shared index in a `star_index` folder beside `reference.genome`, together with its `star_genome_generate.log`. That folder must be writable. Every cDNA batch using the same genome reuses that one index instead of generating a copy per batch, so batches sharing a genome must also agree on `reference.genes` and `star_index_args`.

`--sjdbOverhang` is not configured by hand. The workflow samples the leading reads of a few FASTQ pairs per cDNA batch and uses the longest read length minus one, as STAR recommends. When several batches share a generated index, the longest read across all of them sets the value. Adding a batch with longer reads therefore regenerates the shared index; supply `reference.star_index` to pin an existing one instead.

If `reference.biscuit_index` is omitted, that index is still generated per batch under `results/<batch>/gDNA/reference/`.

### Batch overrides and resequencing

A batch can override `samples`, individual `reference` fields, processing option strings such as `star_align_args` or `methscan_filter_args`, and modality-specific metadata/FASTQ locations through `ilse_info`:

```yaml
batches:
  batch_01:
    modality: both
    samples: ['plate1_.*']
    ilse_info:
      cDNA:
        metadata:
          - /absolute/path/to/batch_01/cDNA/run1_meta.tsv
          - /absolute/path/to/batch_01/cDNA/run2_meta.tsv
        fastqdir: /absolute/path/to/batch_01/cDNA/fastq
      gDNA:
        samples: []
```

Each metadata or FASTQ directory override accepts a YAML list of absolute paths or a whitespace-separated string. Omitted fields use the batch's standard input layout. In batch mode, `ilse_info` must be inside a batch; a top-level `ilse_info` is rejected to avoid accidentally reusing inputs across batches.

The optional `samples` patterns must match the complete `SAMPLE_NAME` (or legacy `Sample Name`). For example, `['plate1_.*', 'plate2_.*']` selects those two plates. Omit the filter or use `samples: []` to include all samples. A modality's `ilse_info.<modality>.samples` overrides the batch filter; an explicit empty list includes all its samples. A filter selecting no samples with FASTQ IDs causes an error.

For resequencing, add the new metadata table directly to the same batch/modality folder and its FASTQs to that folder's `fastq/` directory. Exactly matching sample names automatically combine distinct FASTQ pairs across those tables. No merge-group configuration is needed. Add a new batch entry and input folder to process an independent batch; existing outputs are reused when their inputs and settings are unchanged.

Run the same Snakemake command after adding deliveries, keeping the existing `results/` and `.snakemake/` directories. Adding resequencing to an existing batch realigns affected cells using all their FASTQs and regenerates that batch's downstream aggregate outputs. Independent batches remain complete unless their own inputs, processing settings, or workflow rules change.

### Existing configurations without batches

The earlier configuration remains supported when `batches` is absent: use top-level `dataset`, `modality`, `reference`, and optional `ilse_info`, with inputs in `data/cDNA/` and `data/gDNA/`. Outputs retain their original paths, `results/cDNA/<dataset>.star_umite.h5ad` and `results/gDNA/<dataset>.biscuit_methscan.h5ad`. Existing input files do not need to move unless switching to the batch layout.

In this mode, if `modality` is omitted, `pipeline: star_umite` selects cDNA and `pipeline: biscuit_methscan` selects gDNA. Flat `ilse_info.metadata` and `ilse_info.fastqdir` fields remain valid for a single modality; `both` uses nested `ilse_info.cDNA` and `ilse_info.gDNA` sections. Set `pipeline: star_umite` for cDNA or both. Shared index settings are supported in this mode too.

## UMITE configuration

cDNA counting uses [UMITE](https://github.com/enricofrigoli/umite), installed from that repository at the commit pinned in `envs/umite.yaml` rather than from PyPI. The fork adds CIGAR-aware feature lookup, so a spliced read no longer overlaps features inside the intron it spans, and strand-resolved counting through `umicount --stranded`. Change the pinned commit in that file to move to a newer revision; the conda environment is rebuilt on the next run.

`umiextract_args` and `umicount_args` are passed to their commands verbatim, so replace the whole string when changing an option. `umiextract_args` must set `--umilen` explicitly, because UMITE otherwise falls back to 8 nt without warning. Unknown options are rejected when the config is read, as are the inputs, output directory, log, cores and `--only_umi` (the workflow keeps internal reads, which umicount counts separately). An unknown top-level config key that nearly matches a known one, such as `umiextract_arg`, is also rejected instead of being ignored. For `umicount_args`, the workflow supplies the inputs, outputs, log paths, cores, GTF options, and `--combine_unspliced` itself, and rejects a configuration that repeats any of them. `--no_dedup` is unsupported because the workflow requires deduplicated UMI counts and the duplicate-count matrix.

Set `--umilen` to the number of random bases in your TSO: the Smart-seq3 TSO has 8, other TSOs have 12. With a length that is too short, UMITE still assigns truncated UMIs to part of the reads, so the counts look plausible while dropping and merging molecules. The cDNA QC table reports the UMI length the raw reads actually fit (`best_umilen`), and its log warns when most cells disagree with `--umilen`. Libraries with different UMI lengths go into separate batches, each with its own `umiextract_args`; a batch can take a subset of one sequencing run through `samples`.

The default `umiextract_args` tighten fuzzy matching to one anchor mismatch, one indel and one mismatch in the trailing GGG (`--anchor_mismatches 1 --anchor_indels 1 --trailing_hamming_threshold 1`). UMITE's own limits (2, 1, 2) let 2-3% of internal reads through with a false UMI: the "anchor" is then a genomic stretch resembling the TSO, and each false UMI is counted as a separate molecule. In cells with few TSO reads that reached 17-24% of UMI reads. The tighter limits still accept the common first-base error (`TTTGCGCAATG`) and lost 0.2-1.9% of true TSO reads in tests on 8-nt and 12-nt libraries; exact matching alone loses 5-19%.

The pipeline's default `umicount_args` includes `--stranded umi`. UMITE itself defaults to `no` when you replace this string and omit `--stranded`. Configure it globally or inside a batch:

```yaml
umicount_args: >-
  --mm_count_primary
  --UMI_correct
  --stranded umi
```

The supported modes are:

- `umi` resolves the strand of UMI-containing readpairs only. SmartSeq3 internal fragments carry no strand information, only the TSO-marked readpairs do, so this is the recommended mode.
- `no` ignores strand entirely. Other fixes in the fork, including CIGAR-aware overlap, can still change counts relative to the PyPI release.
- `yes` and `reverse` treat every readpair as stranded, with R1 or R2 as the sense mate.

UMITE stores the parsed annotation per strand only when reads will query it by strand, and refuses a dump whose mode differs from `--stranded`. The mode therefore names the dump, `results/<batch>/cDNA/reference/umicount_GTF_dump.<mode>.pkl`, and changing it parses the GTF again instead of failing.

The fork also replaces the old tuple pickle with a version 2 dictionary containing `version`, `stranded`, and `gtf_data`. The H5AD converter reads this format. The new cache filenames avoid reusing old `umicount_GTF_dump.pkl` files; leave Snakemake's default rerun triggers enabled when migrating.

Preview the migration with `snakemake -n --cores 4 --sdm conda`. Changing `envs/umite.yaml` also changes the environment used by UMI extraction, so Snakemake can schedule extraction, alignment, and downstream counting again for existing cells. Create the environments without processing data using `snakemake --cores 1 --sdm conda --conda-create-envs-only`.

## BISCUIT configuration

Set `min_fastq_reads_gDNA` to skip near-empty gDNA FASTQ pairs before alignment. A pair is kept only if both mates contain at least that many reads; skipped pairs are logged as warnings, and a cell is dropped when none of its pairs remain. It defaults to `15000` in `defaultconfig.yaml`; `0` disables the check. Set it at the top level for all batches or inside a batch to override it:

```yaml
min_fastq_reads_gDNA: 0
```

BISCUIT is pinned to `1.11.0.20261112` and dupsifter to `1.4.0.20260818` in
`envs/biscuit.yaml`; BISCUIT 1.10.2 cannot be installed with dupsifter 1.3
(conflicting libdeflate). Since 1.10.2, BISCUIT includes the fix for malformed
NOMe methylation statistics emitted by 1.7.1. Run with `--sdm conda` to use the
pinned environment.

`align_to_ref` requests 18 threads and 48 GB: with 8 threads and 16 GB, most
mm39 alignments were killed by LSF for exceeding memory, and peaks reach about
47 GB at 16 threads. The peak depends on read content rather than depth, and
some cells need about 96 GB, so each retry asks for another 48 GB; run with
`--retries 2` (or more) to use it.

Trim Galore is pinned to 2.7.0 in `envs/biscuit.yaml`.

`biscuit_pileup_args` defaults to `-p -5 9`. `-p` keeps reads flagged as an improper pair: BISCUIT discards them by default, and post-bisulfite libraries produce many of them. `-5 9` leaves the first 9 bases of every read out of the methylation calls (BISCUIT's default is 3). scBS/scNMT libraries are primed with 9-nt random oligos, which are copied into those bases: in pancreas and liver cells, CpG methylation at read positions 4-8 of both reads was 36-50% against a plateau near 61%, and HCH was raised. This removes about 5% of the CpG calls of a cell. Changing it reruns pileup and everything after it; alignment and deduplication are not repeated as long as the deduplicated BAMs are still there (the workflow keeps them). NOMe-seq mode (`-N`) is always added by the workflow because the HCG/GCG/GCH context labels and the HCH conversion QC depend on it, so leave it out of this string.

`nome_seq` (default `true`) states whether the library was treated with a GpC methyltransferase. In NOMe-seq, GCG carries both CpG methylation and the GpC accessibility label, so CpG methylation is read only from HCG (`<sample>_HCG.bed`). For libraries without the methyltransferase, set `nome_seq: false` at the top level or inside a gDNA batch: methscan then reads `<sample>_CG.bed`, which holds every covered CpG (HCG and GCG), roughly a third more sites in mouse. The pileup itself is unchanged; HCG rows are identical in both beds. Switching an existing batch re-runs pileup, because its VCF is temporary, and everything from Methscan preparation onwards; alignment is kept.

```yaml
nome_seq: false
```

## Methscan configuration

Methscan options for gDNA are configured through six option strings in `snakeconfig.yaml`. Set them at the top level for all batches or inside a batch to override its settings. Copy and edit the defaults below to override `defaultconfig.yaml`:

```yaml
methscan_prepare_args: >-
  --input-format biscuit_short
methscan_filter_args: >-
  --min-sites 50000
  --min-meth 40
  --max-meth 90
methscan_smooth_args: ""
methscan_scan_args: ""
methscan_matrix_args: ""
methscan_profile_args: >-
  --strand-column 6
```

Each string is passed as command-line options to the corresponding `methscan prepare`, `filter`, `smooth`, `scan`, `matrix`, or `profile` command. Empty strings use the tool defaults for the remaining options. The workflow controls threads and input/output paths; leave those out of these strings. Keep `--input-format biscuit_short` for the BISCUIT BED files generated by this pipeline. The preparation and filtering values shown above preserve the pipeline's existing defaults.

`methscan_matrix_args` cannot include `--sparse`, because H5AD conversion requires CSV output. `methscan_scan_args` cannot include `--write-header`, because the downstream matrix step requires a BED file without a header. To select cells from a file, include `--cell-names /absolute/path/to/cells.txt` in `methscan_filter_args`. This file must exist; the workflow tracks it as an input so changes trigger filtering again.

`methscan_profile_args` is used only when `generate_QC_plots` is set; see [Region profiles](#region-profiles).

## Outputs

Each batch and modality writes its intermediate files, logs, and final matrix to its own directory beneath `results/` (or the configured `outdir`):

- cDNA: `results/<batch>/cDNA/<batch>.star_umite.h5ad`.
- gDNA: `results/<batch>/gDNA/<batch>.biscuit_methscan.h5ad`, with each cell's metadata in `obs`.
- gDNA: `results/<batch>/gDNA/<batch>.gDNA.cell_metadata.tsv`, one row per cell (see below).

### gDNA cell metadata

`<batch>.gDNA.cell_metadata.tsv` has one row for every cell the batch was meant
to process: each `SAMPLE_NAME` in the metadata tables that has a FASTQ pair and
passes the `samples` filter. Cells that never reached the matrix keep their row,
with the measurements they did not get left empty. `status` says how far each
cell got:

| `status` | Meaning |
| --- | --- |
| `below_min_fastq_reads` | every FASTQ pair was below `min_fastq_reads_gDNA`; never processed |
| `no_methscan_data` | processed, but absent from `methscan prepare` |
| `failed_methscan_filter` | in `methscan prepare`, removed by `methscan filter` |
| `in_matrix` | passed the filter; a row of the H5AD |

The other columns are:

- From the facility metadata: `RUN_ID`, `RUN_DATE`, `CYCLE_COUNT`, `INDEX`, `INSTRUMENT_MODEL`, `PIPELINE_VERSION`, `ILSE_NO` and `SEQUENCING_KIT`, each listing a cell's distinct values separated by `;`. `READ_COUNT` is the cell's read pairs, summed over its FASTQ pairs. Legacy `Sample Name` tables have none of these columns.
- `fastq_ids`, and `fastq_ids_below_min_reads` for pairs skipped by the read threshold.
- Every column of the per-cell metrics table (see [Quality control](#quality-control)): conversion, duplication, mapping and read counts. A count two tools both report, such as `primary_reads`, appears once.
- `methscan_n_obs`, `methscan_n_meth` and `methscan_global_meth_frac` from the unfiltered Methscan data.

The H5AD's `obs` holds the same columns for the cells in the matrix.

Generated reference artifacts are stored in `results/<batch>/<modality>/reference/`, except the shared STAR index described above, which is generated beside `reference.genome`. Supplied indexes are reused at their configured locations. A batch with both modalities produces two independent matrices for subsequent manual cell matching.

The `star_umite` branch pools exonic and intronic UMI evidence for each gene before UMI correction and deduplication (`--combine_unspliced`). The final H5AD uses `umicount/umite.U.tsv`, containing combined deduplicated UMI counts. Non-UMI internal fragment counts (`umite.R.tsv`) and duplicate counts (`umite.D.tsv`) remain separate TSV outputs.

## Quality control

`generate_QC_plots` adds reports and plots under
`results/<batch>/<modality>/qc/`. It is on by default, can be set to false for
all batches or inside a single batch, and is purely additive: every QC rule
reads files the pipeline already produces, so turning it off never changes an
analysis result.

The gDNA per-cell tables under `qc/tables/` are written either way, because the
cell metadata and the H5AD `obs` are built from them.

```
results/<batch>/<modality>/qc/
    multiqc/multiqc_report.html                  MultiQC report for this modality
    tables/<batch>.<modality>.per_cell_metrics_mqc.tsv   one row per cell
    tables/cell_inventory.tsv                    gDNA: cells the batch meant to process
    cell_stats.png                               gDNA: CpG count vs global methylation
    plate/plate_qc.png                           gDNA: metrics on the 384-well grid
    profiles/<region>_CpG.csv                    gDNA: Methscan profile, CpG
    profiles/<region>_GpC.csv                    gDNA: Methscan profile, GpC
    profiles/<region>_profiles.pdf               gDNA: per-cell profile plots
```

One report is written per batch **and modality**. The pipeline never matches
cells across modalities, and cDNA and gDNA sample names are independent, so a
combined report would imply a correspondence that does not exist.

### cDNA

Per-cell mapping statistics come from STAR's `Log.final.out`, which MultiQC
reads directly. `umicount` reports its per-cell read funnel (total reads,
uncounted, UMI, internal and duplicate reads) into `umicount/umicount.log`;
those lines are extracted into the per-cell table. `umiextract` writes a log
per FASTQ ID with the number of reads given a UMI; `qc/tables/umiextract_metrics.tsv`
collects them per cell (`umiextract_umi_pct`) and adds a check of the UMI
length on the first 10,000 raw read-1 records: `tso_start_pct` is the share
starting with the anchor, `trailing_at_umilen_pct` the share of those with the
trailing sequence right after `--umilen` bases, and `best_umilen` the length
that fits most of them. `qc/logs/umiextract_metrics.log` summarizes the batch
and warns when most cells fit a different length than `--umilen`.

There is no trimming report for cDNA because no trimming step runs: adapters
are clipped inside STAR through `star_align_args`. The closest available
read-loss measure is STAR's `% of reads unmapped: too short`, which is in the
per-cell table.

### gDNA

| Source | Metric |
| --- | --- |
| `biscuit pileup -w` | HCH methylation, bisulfite conversion rate, CpG average |
| `<sample>_GCH.bed` | GpC methylation (`gpc_meth_pct`, `gch_sites`; only with `nome_seq: true`). BISCUIT's own GC average is not used: it includes GCG, whose CpG methylation makes unlabelled cells look labelled |
| `dupsifter` stat file | duplicate percentage |
| `samtools flagstat` | primary, secondary, supplementary and mapped reads |
| `trim_galore` | per-mate trimming reports, read into MultiQC |

Conversion is estimated from **HCH**, the only cytosine class that is neither CpG
nor GpC. In NOMe-seq the GpC methyltransferase methylates GpC, so the usual
CpH-based conversion estimate is inflated by the accessibility signal itself.
BISCUIT reports HCH when `pileup` runs in NOMe-seq mode. QC uses its
`WholeGenome` summary when present, otherwise a site-count-weighted average
of chromosome rows. The summary is never added to the chromosome counts.
Percentages such as `2.000%` give HCH methylation of 2% and a conversion proxy
of 98%; zero HCH coverage produces a missing conversion value. Endogenous
HCH methylation can also contribute to this proxy, particularly in neurons.

QC rejects malformed rows and invalid numeric values instead of silently
reporting zero methylation. Existing malformed statistics must be regenerated
with the pinned BISCUIT version from the deduplicated BAMs, then QC rerun;
upgrading the environment alone does not repair old files.

Conversion rate, duplicate percentage and mapping rate are also drawn on the
384-well plate layout, where failures that follow plate position rather than
the cell stand out. Cell names must end in a well ID such as `_A1` or `_P24`;
when they do not, the plot is replaced by a note instead of failing.

### Region profiles

`reference.profile_regions` maps a name to a BED file. Each entry is profiled
with `methscan profile` for both marks and plotted per cell:

```yaml
reference:
  profile_regions:
    TSS: /absolute/path/to/TSS.bed
    CTCF: /absolute/path/to/CTCF_sites.bed
```

Names are used as wildcards, output filenames and plot titles, so they may
contain only letters, digits, underscores, dots and hyphens. Adding a region
set needs no workflow change. Region files must be stranded BED, use the same
chromosome names as the genome, and keep each chromosome's regions grouped
together; Methscan rejects a file that returns to a chromosome it has left.
Strand handling comes from `methscan_profile_args`, which defaults to
`--strand-column 6` so upstream and downstream are not averaged together.

CpG profiles reuse the existing `methscan/compact_data`. GpC profiles need
their own `methscan/compact_data_GpC`, prepared from the `_GCH.bed` files that
the pipeline already writes but nothing else consumes. Both are profiled
**unfiltered**, because these plots exist to show the cells that filtering
would remove. With `nome_seq: false` there is no GpC signal: the profiles show
CpG methylation from all CpGs only, no GCH beds or `compact_data_GpC` are made,
and the per-cell table leaves out `gpc_meth_pct`.

Each region set produces one paginated PDF with a panel per cell, CpG in blue
and GpC in red. Where the GpC labelling worked, accessibility rises over the
region while CpG methylation falls; a cell whose GpC trace stays flat did not
get labelled, and a cell with too little coverage is visibly noisy.

To generate QC for one batch without running anything else:

```bash
snakemake --cores 8 --sdm conda --config generate_QC_plots=True \
    batch_01_gDNA_qc_multiqc
```

# Running the pipeline

Change to the directory containing the script and activate the snakemake environment.

```bash
cd /path/to/pipeline/directory
conda activate snakemake
```

Run all batches and their selected modalities from `snakeconfig.yaml`:

```bash
snakemake --cores 24 --sdm conda --keep-incomplete
```

Change the number of cores to match your system's capabilities. For a dry run, add `-n`. Choose each batch's modalities in its configuration entry. For an existing configuration without `batches`, command-line selection remains available through `--config modality=cDNA`, `modality=gDNA`, or `modality=both`; cDNA and both require `pipeline=star_umite`.

# Known issues

If STAR is interrupted from outside (e.g. command line interruption or killed due to memory shortage), the loaded genome might stay in memory and become locked, preventing the next STAR instance to load any genome at all.
When this happens, use `STAR --genomeDir [/path/to/STAR/indices] --genomeLoad Remove`.
