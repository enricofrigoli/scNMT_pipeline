"""Validate configuration and resolve independent batches and demultiplexed layers."""

import argparse
from collections import defaultdict
from copy import deepcopy
import difflib
from pathlib import Path
import gzip
import logging
import os
import re
import shlex

import pandas as pd


MODALITIES = ("cDNA", "gDNA")
PIPELINES = ("star_umite", "biscuit_methscan")
METHSCAN_STEPS = ("prepare", "filter", "smooth", "scan", "matrix", "profile")
# umicount --stranded modes; "umi" strand-resolves only the UMI-containing
# readpairs, since SmartSeq3 internal fragments are not strand-specific.
UMICOUNT_STRAND_MODES = ("no", "umi", "yes", "reverse")
METADATA_EXTENSIONS = (".xls", ".xlsx", ".csv", ".tsv")
STAR_INDEX_FILES = ("Genome", "SA", "SAindex", "genomeParameters.txt")
BISCUIT_INDEX_SUFFIXES = (
    ".bis.amb", ".bis.ann", ".bis.pac", ".dau.bwt", ".dau.sa", ".par.bwt", ".par.sa",
)
STAR_INDEX_DIRNAME = "star_index"
READ_LENGTH_SAMPLE_FILES = 8
# Facility metadata carried into each gDNA cell's metadata row. SAMPLE_NAME is
# the key; READ_COUNT is summed over the cell's FASTQ pairs, the others list
# each distinct value once.
FACILITY_CELL_COLUMNS = (
    "SAMPLE_NAME", "RUN_ID", "RUN_DATE", "READ_COUNT", "CYCLE_COUNT", "INDEX",
    "INSTRUMENT_MODEL", "PIPELINE_VERSION", "ILSE_NO", "SEQUENCING_KIT",
)
READ_LENGTH_SAMPLE_RECORDS = 1000
BATCH_OPTIONS = {
    "modality", "samples", "reference", "ilse_info",
    "umiextract_args", "umicount_args", "star_index_args", "star_align_args",
    "biscuit_index_alg", "biscuit_align_args", "biscuit_pileup_args",
    "generate_QC_plots", "min_fastq_reads_gDNA", "nome_seq",
    *(f"methscan_{step}_args" for step in METHSCAN_STEPS),
}
# Top-level keys the workflow reads, plus the ones normalization adds. Other
# keys are preserved, but one that nearly matches a known key is rejected,
# because a misspelt option would otherwise be silently ignored.
KNOWN_TOP_LEVEL_KEYS = BATCH_OPTIONS | {
    "batches", "dataset", "pipeline", "datadir", "outdir",
    "umicount_stranded", "umiextract_settings", "methscan_filter_cell_names",
}
# umiextract options the workflow supplies or that would change what it counts.
UMIEXTRACT_RESERVED = {
    "read1": "read 1 comes from the metadata",
    "read2": "read 2 comes from the metadata",
    "output_dir": "the output directory is fixed by the rule",
    "cores": "cores come from the Snakemake thread allocation",
    "logfile": "the log path is fixed by the rule",
    "only_umi": "the workflow keeps internal reads, which umicount counts separately",
}


def absolute_path(value: str, label: str) -> Path:
    """Validate a configured path without requiring an output to exist yet."""
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"{label} must be a non-empty absolute path")
    path = Path(value)
    if not path.is_absolute() or any(char.isspace() for char in value):
        raise ValueError(f"{label} must be an absolute path without whitespace: {value}")
    return path


def validate_identifier(value: str, label: str) -> str:
    """Keep sample and dataset names safe as path components and shell arguments."""
    if (
        not isinstance(value, str)
        or not re.fullmatch(r"[\w.-]+", value)
        or value in (".", "..")
    ):
        raise ValueError(
            f"{label} must contain only letters, digits, underscores, dots or hyphens"
        )
    return value


def normalize_config(raw_config: dict, base_dir: str | Path) -> dict:
    """Resolve defaults and legacy settings, validating active references."""
    config = deepcopy(raw_config)
    config["dataset"] = validate_identifier(config.get("dataset"), "dataset")
    pipeline = config.get("pipeline", "star_umite")
    if pipeline not in PIPELINES:
        raise ValueError(f"Unexpected pipeline {pipeline!r}; choose star_umite or biscuit_methscan")
    config["pipeline"] = pipeline
    modality = config.get(
        "modality", "gDNA" if pipeline == "biscuit_methscan" else "cDNA"
    )
    if modality not in (*MODALITIES, "both"):
        raise ValueError("modality must be cDNA, gDNA or both")
    config["modality"] = modality
    selected = list(MODALITIES) if modality == "both" else [modality]
    if "cDNA" in selected and pipeline != "star_umite":
        raise ValueError(
            "cDNA requires pipeline: star_umite "
            "(also for modality: both)"
        )

    generate_qc_plots = config.get("generate_QC_plots", True)
    if not isinstance(generate_qc_plots, bool):
        raise ValueError("generate_QC_plots must be true or false")
    config["generate_QC_plots"] = generate_qc_plots

    base_dir = Path(base_dir).resolve()
    for key, default in (("datadir", "data"), ("outdir", "results")):
        config[key] = str(absolute_path(config.get(key, str(base_dir / default)), key))

    reference = config.get("reference")
    if not isinstance(reference, dict):
        raise ValueError('No "reference" mapping found in config file')
    required = []
    if "gDNA" in selected or ("cDNA" in selected and not reference.get("star_index")):
        required.append("genome")
    if "cDNA" in selected:
        required.append("genes")
    for key in required:
        path = absolute_path(reference.get(key), f"reference.{key}")
        if not path.is_file():
            raise ValueError(f"reference.{key} file does not exist: {path}")
    if generate_qc_plots and "gDNA" in selected:
        reference["profile_regions"] = validate_profile_regions(reference)

    if "cDNA" in selected and "star_index" in reference:
        index_dir = absolute_path(reference["star_index"], "reference.star_index").resolve()
        if not index_dir.is_dir():
            raise ValueError(f"reference.star_index directory does not exist: {index_dir}")
        validate_index_files([index_dir / name for name in STAR_INDEX_FILES], "reference.star_index")
        reference["star_index"] = str(index_dir)
    if "gDNA" in selected and "biscuit_index" in reference:
        prefix = absolute_path(reference["biscuit_index"], "reference.biscuit_index")
        validate_index_files(
            [Path(str(prefix) + suffix) for suffix in BISCUIT_INDEX_SUFFIXES],
            "reference.biscuit_index (file prefix)",
        )
        reference["biscuit_index"] = str(prefix)

    if "gDNA" in selected:
        minimum = config.get("min_fastq_reads_gDNA", 0)
        if isinstance(minimum, bool) or not isinstance(minimum, int) or minimum < 0:
            raise ValueError("min_fastq_reads_gDNA must be a non-negative integer")
        config["min_fastq_reads_gDNA"] = minimum
        nome_seq = config.get("nome_seq", True)
        if not isinstance(nome_seq, bool):
            raise ValueError("nome_seq must be true or false")
        config["nome_seq"] = nome_seq
        config["methscan_filter_cell_names"] = validate_methscan_args(config)
    if "cDNA" in selected:
        config["umicount_stranded"] = validate_umicount_args(config)
        # The Snakefile always merges defaultconfig.yaml, which sets the string.
        if "umiextract_args" in config:
            config["umiextract_settings"] = validate_umiextract_args(config)

    ilse_info = config.get("ilse_info") or {}
    if not isinstance(ilse_info, dict):
        raise ValueError("ilse_info must be a mapping keyed by cDNA and/or gDNA")
    if "metadata" in ilse_info or "fastqdir" in ilse_info:
        if modality == "both":
            raise ValueError(
                "modality: both requires separate ilse_info.cDNA and "
                "ilse_info.gDNA overrides; remove flat ilse_info to use data/ defaults"
            )
        if any(layer in ilse_info for layer in MODALITIES):
            raise ValueError("Do not mix flat and modality-specific ilse_info settings")
        ilse_info = {modality: ilse_info}
    config["ilse_info"] = ilse_info
    return config


def validate_index_files(paths: list[Path], label: str) -> None:
    """Check required index components without rebuilding or modifying them."""
    missing = [str(path) for path in paths if not path.is_file()]
    if missing:
        raise ValueError(f"{label} is missing index files: {', '.join(missing)}")


def validate_profile_regions(reference: dict) -> dict:
    """Resolve the optional region files profiled for QC, keyed by plot name."""
    regions = reference.get("profile_regions") or {}
    if not isinstance(regions, dict):
        raise ValueError(
            "reference.profile_regions must be a mapping of names to BED files"
        )
    resolved = {}
    for name, value in regions.items():
        # The name becomes a wildcard, a path component and a plot title.
        label = validate_identifier(str(name), "reference.profile_regions name")
        path = absolute_path(value, f"reference.profile_regions.{label}")
        if not path.is_file():
            raise ValueError(
                f"reference.profile_regions.{label} file does not exist: {path}"
            )
        resolved[label] = str(path)
    return resolved


def qc_targets(layer: dict, modality: str) -> list[str]:
    """List the QC files a prepared layer produces when QC is enabled."""
    qc_dir = Path(layer["outdir"]) / "qc"
    targets = [
        str(qc_dir / "multiqc/multiqc_report.html"),
        str(qc_dir / f"tables/{layer['dataset']}.{modality}.per_cell_metrics_mqc.tsv"),
    ]
    if modality != "gDNA":
        return targets
    targets.append(str(qc_dir / "cell_stats.png"))
    targets.append(str(qc_dir / "plate/plate_qc.png"))
    regions = layer["reference"].get("profile_regions") or {}
    targets.extend(
        str(qc_dir / f"profiles/{region}_profiles.pdf") for region in regions
    )
    return targets


def shared_star_index_dir(genome: str) -> str:
    """Generate one index per genome instead of one per batch."""
    genome_dir = Path(genome).resolve().parent
    if not os.access(genome_dir, os.W_OK):
        raise ValueError(
            "cannot generate a STAR index beside a read-only reference genome: "
            f"{genome_dir}. Supply reference.star_index to reuse an existing index."
        )
    return str(genome_dir / STAR_INDEX_DIRNAME)


def detect_read_length(fastq: str, max_records: int = READ_LENGTH_SAMPLE_RECORDS) -> int:
    """Measure the longest read among the leading records of one gzipped FASTQ."""
    longest = 0
    with gzip.open(fastq, "rt") as handle:
        for index, line in enumerate(handle):
            if index >= max_records * 4:
                break
            if index % 4 == 1:
                longest = max(longest, len(line.strip()))
    return longest


def detect_sjdb_overhang(fqid_to_reads: dict, modality: str) -> int:
    """Apply STAR's max(read length) - 1 guidance by sampling a few read pairs."""
    fqids = sorted(fqid_to_reads)
    step = max(1, len(fqids) // READ_LENGTH_SAMPLE_FILES)
    longest = 0
    for fqid in fqids[::step][:READ_LENGTH_SAMPLE_FILES]:
        for read in ("read1", "read2"):
            longest = max(longest, detect_read_length(fqid_to_reads[fqid][read]))
    if longest < 2:
        raise ValueError(
            f"{modality}: could not measure a read length from the FASTQ files, so "
            "--sjdbOverhang is unknown; supply reference.star_index to skip generation"
        )
    return longest - 1


def reject_misspelt_keys(config: dict) -> None:
    """Fail on an unknown top-level key that looks like a known one."""
    for key in config:
        if not isinstance(key, str) or key in KNOWN_TOP_LEVEL_KEYS:
            continue
        close = difflib.get_close_matches(key, KNOWN_TOP_LEVEL_KEYS, n=1, cutoff=0.8)
        if close:
            raise ValueError(
                f"Unknown config key {key!r}; did you mean {close[0]!r}? "
                "The workflow would ignore it."
            )


def normalize_run_config(raw_config: dict, base_dir: str | Path) -> dict:
    """Validate a batch manifest, or preserve the legacy single-dataset mode."""
    reject_misspelt_keys(raw_config)
    if "batches" not in raw_config:
        return normalize_config(raw_config, base_dir)
    config = deepcopy(raw_config)
    batches = config["batches"]
    if not isinstance(batches, dict) or not batches:
        raise ValueError("batches must be a non-empty mapping of batch names to settings")
    if config.get("ilse_info"):
        raise ValueError(
            "With batches, put ilse_info overrides inside each batch; "
            "global ilse_info would reuse inputs across batches"
        )
    if "modality" in config:
        raise ValueError("With batches, set modality inside each batch")
    if config.get("pipeline", "star_umite") not in PIPELINES:
        raise ValueError("Unexpected pipeline; choose star_umite or biscuit_methscan")
    reference = config.get("reference", {})
    if not isinstance(reference, dict):
        raise ValueError("reference must be a mapping")
    base_dir = Path(base_dir).resolve()
    for key, default in (("datadir", "data"), ("outdir", "results")):
        config[key] = str(absolute_path(config.get(key, str(base_dir / default)), key))
    for batch, settings in batches.items():
        if not isinstance(batch, str) or not re.fullmatch(r"[A-Za-z0-9_]+", batch):
            raise ValueError("Batch names must contain only ASCII letters, digits and underscores")
        if not isinstance(settings, dict):
            raise ValueError(f"Batch {batch}: settings must be a mapping")
        if settings.get("modality") not in (*MODALITIES, "both"):
            raise ValueError(f"Batch {batch}: modality must be cDNA, gDNA or both")
        unknown = settings.keys() - BATCH_OPTIONS
        if unknown:
            raise ValueError(
                f"Batch {batch}: unsupported settings: "
                f"{', '.join(sorted(str(key) for key in unknown))}"
            )
        if "reference" in settings and not isinstance(settings["reference"], dict):
            raise ValueError(f"Batch {batch}: reference must be a mapping")
    return config


def prepare_batch_configs(config: dict, base_dir: str | Path) -> dict:
    """Resolve independent input roots and settings before preparing modalities."""
    config = normalize_run_config(config, base_dir)
    if "batches" not in config:
        return {None: config}
    common = {key: value for key, value in config.items() if key != "batches"}
    batch_configs = {}
    for batch, settings in config["batches"].items():
        batch_config = deepcopy(common) | deepcopy(settings)
        batch_config["dataset"] = batch
        batch_config["datadir"] = str(Path(config["datadir"]) / batch)
        batch_config["outdir"] = str(Path(config["outdir"]) / batch)
        batch_config["pipeline"] = (
            "biscuit_methscan" if settings["modality"] == "gDNA" else "star_umite"
        )
        batch_config["reference"] = (
            deepcopy(config.get("reference", {}))
            | deepcopy(settings.get("reference", {}))
        )
        batch_config["ilse_info"] = deepcopy(settings.get("ilse_info", {}))
        try:
            batch_configs[batch] = normalize_config(batch_config, base_dir)
        except ValueError as exc:
            raise ValueError(f"Batch {batch}: {exc}") from exc
    return batch_configs


def validate_umicount_args(config: dict) -> str:
    """Validate counting options and resolve the strand mode shared with the GTF dump."""
    value = config.get("umicount_args", "")
    if not isinstance(value, str):
        raise ValueError(
            'umicount_args must be a string of command-line options; '
            'use "" for no extra options'
        )
    try:
        tokens = shlex.split(value)
    except ValueError as exc:
        raise ValueError(f"Invalid quoting in umicount_args: {exc}") from exc

    # The workflow supplies these itself, from the rule's inputs and outputs.
    reserved = {
        "-f": "--bams is built from the aligned BAMs",
        "--bams": "--bams is built from the aligned BAMs",
        "-d": "the output directory is fixed by the rule",
        "--output_dir": "the output directory is fixed by the rule",
        "-c": "cores come from the Snakemake thread allocation",
        "--cores": "cores come from the Snakemake thread allocation",
        "-l": "the log path is fixed by the rule",
        "--logfile": "the log path is fixed by the rule",
        "-g": "the GTF comes from reference.genes",
        "--gtf": "the GTF comes from reference.genes",
        "--GTF_dump": "the dump is written by the parse_dump_GTF rule",
        "--GTF_skip_parse": "the dump is read from the parse_dump_GTF rule",
        "--combine_unspliced": "the rule always combines spliced and unspliced UMIs",
        "--no_dedup": "the workflow requires deduplicated UMI and duplicate-count matrices",
    }
    stranded = "no"
    for index, token in enumerate(tokens):
        flag, separator, inline = token.partition("=")
        if flag in reserved:
            raise ValueError(f"umicount_args cannot use {flag}: {reserved[flag]}")
        if flag != "--stranded":
            continue
        if separator:
            stranded = inline
        elif index + 1 == len(tokens) or tokens[index + 1].startswith("-"):
            raise ValueError(
                "umicount_args --stranded requires a mode: "
                f"{', '.join(UMICOUNT_STRAND_MODES)}"
            )
        else:
            stranded = tokens[index + 1]
        if stranded not in UMICOUNT_STRAND_MODES:
            raise ValueError(
                f"umicount_args --stranded must be one of "
                f"{', '.join(UMICOUNT_STRAND_MODES)}: {stranded}"
            )
    return stranded


class RaisingArgumentParser(argparse.ArgumentParser):
    """An argument parser that reports errors as ValueError instead of exiting."""

    def error(self, message: str):
        raise ValueError(message)


def umiextract_parser() -> argparse.ArgumentParser:
    """Mirror the options of UMITE's umiextract, abbreviations included."""
    parser = RaisingArgumentParser(prog="umiextract_args", add_help=False)
    parser.add_argument("-1", "--read1", nargs="+")
    parser.add_argument("-2", "--read2", nargs="*")
    parser.add_argument("-d", "--output_dir")
    parser.add_argument("-c", "--cores")
    parser.add_argument("-l", "--logfile")
    parser.add_argument("-u", "--only_umi", action="store_true", default=None)
    parser.add_argument("--umilen", type=int)
    parser.add_argument("-a", "--anchor")
    parser.add_argument("-t", "--trailing")
    parser.add_argument("-s", "--search_region", type=int)
    parser.add_argument("-f", "--fuzzy_umi", action="store_true")
    parser.add_argument("--min_seqlen", type=int)
    parser.add_argument("--anchor_mismatches", type=int)
    parser.add_argument("--anchor_indels", type=int)
    parser.add_argument("--trailing_hamming_threshold", type=int)
    return parser


def validate_umiextract_args(config: dict) -> dict:
    """Check the UMI extraction options and return the settings QC needs."""
    value = config.get("umiextract_args", "")
    if not isinstance(value, str):
        raise ValueError("umiextract_args must be a string of command-line options")
    try:
        tokens = shlex.split(value)
    except ValueError as exc:
        raise ValueError(f"Invalid quoting in umiextract_args: {exc}") from exc
    try:
        parsed, unknown = umiextract_parser().parse_known_args(tokens)
    except ValueError as exc:
        raise ValueError(f"Invalid umiextract_args: {exc}") from exc
    if unknown:
        raise ValueError(f"umiextract_args has unknown options: {' '.join(unknown)}")
    for option, reason in UMIEXTRACT_RESERVED.items():
        if getattr(parsed, option) is not None:
            raise ValueError(f"umiextract_args cannot use --{option}: {reason}")
    # UMITE silently falls back to 8 nt, which is wrong for longer UMIs.
    if parsed.umilen is None:
        raise ValueError(
            "umiextract_args must set --umilen; check the UMI length of the TSO"
        )
    if parsed.umilen <= 0:
        raise ValueError("umiextract_args --umilen must be a positive integer")
    settings = {
        "umilen": parsed.umilen,
        "anchor": parsed.anchor if parsed.anchor is not None else "ATTGCGCAATG",
        "trailing": parsed.trailing if parsed.trailing is not None else "GGG",
    }
    for key in ("anchor", "trailing"):
        if not re.fullmatch(r"[ACGT]+", settings[key]):
            raise ValueError(
                f"umiextract_args --{key} must be an uppercase DNA sequence: {settings[key]!r}"
            )
    for option in ("anchor_mismatches", "anchor_indels", "trailing_hamming_threshold"):
        if (getattr(parsed, option) or 0) < 0:
            raise ValueError(f"umiextract_args --{option} must not be negative")
    return settings


def validate_methscan_args(config: dict) -> list[str]:
    """Validate stage options and identify external inputs used by filtering."""
    tokens_by_step = {}
    for step in METHSCAN_STEPS:
        key = f"methscan_{step}_args"
        value = config.get(key, "")
        if not isinstance(value, str):
            raise ValueError(
                f'{key} must be a string of command-line options; '
                'use "" for no extra options'
            )
        try:
            tokens_by_step[step] = shlex.split(value)
        except ValueError as exc:
            raise ValueError(f"Invalid quoting in {key}: {exc}") from exc

    incompatible = (
        ("matrix", "--sparse", "H5AD conversion requires the default CSV matrices"),
        ("scan", "--write-header", "the downstream matrix step requires a BED without a header"),
    )
    for step, flag, reason in incompatible:
        if any(token.split("=", 1)[0] == flag for token in tokens_by_step[step]):
            raise ValueError(f"methscan_{step}_args cannot use {flag}: {reason}")

    cell_names = None
    tokens = tokens_by_step["filter"]
    for index, token in enumerate(tokens):
        if token == "--cell-names":
            if index + 1 == len(tokens) or tokens[index + 1].startswith("--"):
                raise ValueError("methscan_filter_args --cell-names requires a file path")
            cell_names = tokens[index + 1]
        elif token.startswith("--cell-names="):
            cell_names = token.split("=", 1)[1]
    if cell_names is None:
        return []
    path = absolute_path(cell_names, "methscan_filter_args --cell-names")
    if not path.is_file():
        raise ValueError(f"methscan_filter_args --cell-names file does not exist: {path}")
    return [str(path)]


def path_list(value: str | list, label: str, *, directory: bool = False) -> list[str]:
    """Accept existing whitespace-separated paths and YAML lists."""
    paths = value.split() if isinstance(value, str) else value
    if not isinstance(paths, list) or not paths:
        raise ValueError(f"No paths provided for {label}")
    result = []
    for value in paths:
        path = absolute_path(value, label)
        if not (path.is_dir() if directory else path.is_file()):
            kind = "directory" if directory else "file"
            raise ValueError(f"{label} {kind} does not exist: {path}")
        result.append(str(path))
    return result


def sample_patterns(value: str | list | None, modality: str) -> list:
    """Compile optional full-match sample filters independently for each layer."""
    value = value or []
    if isinstance(value, str):
        value = [value]
    if not isinstance(value, list) or any(not isinstance(p, str) for p in value):
        raise ValueError(
            f"{modality}: samples must be a regex string or a list of regex strings"
        )
    try:
        return [re.compile(pattern) for pattern in value]
    except re.error as exc:
        raise ValueError(f"{modality}: invalid sample filter regex: {exc}") from exc


def read_metadata(filename: str) -> pd.DataFrame:
    """Normalize facility per-read tables and legacy per-pair sample tables."""
    suffix = Path(filename).suffix.lower()
    if suffix in (".xls", ".xlsx"):
        table = pd.read_excel(filename, dtype=str, keep_default_na=False)
    elif suffix in (".csv", ".tsv"):
        table = pd.read_csv(
            filename, sep="\t" if suffix == ".tsv" else ",",
            dtype=str, keep_default_na=False,
        )
    else:
        raise ValueError(f"Unexpected metadata extension {suffix!r}: {filename}")
    table.columns = table.columns.str.strip()
    if table.columns.duplicated().any():
        raise ValueError(f"Duplicate metadata column names in {filename}")

    facility_format = "SAMPLE_NAME" in table.columns or "FASTQ_FILE" in table.columns
    required = (
        ("SAMPLE_NAME", "FASTQ_FILE", "READ") if facility_format
        else ("Sample Name", "Unique ID / Lane")
    )
    for column in required:
        if column not in table.columns:
            raise ValueError(
                f"Missing column {column!r} in {filename}. "
                f"Found: {list(table.columns)}. Expected SAMPLE_NAME, FASTQ_FILE "
                "and READ, or legacy Sample Name and Unique ID / Lane."
            )
    if not facility_format:
        return table

    # The facility includes an unnamed pair of reads that could not be assigned
    # to a cell. These are not cell libraries and must not enter the workflow.
    unnamed = table["SAMPLE_NAME"].str.strip().eq("")
    undetermined = table["FASTQ_FILE"].str.startswith("Undetermined")
    table = table.loc[~(unnamed & undetermined)].copy()
    if table["SAMPLE_NAME"].str.strip().eq("").any():
        raise ValueError(f"Missing SAMPLE_NAME for a named FASTQ file in {filename}")

    paired_ids = []
    for _, row in table.iterrows():
        match = re.fullmatch(r"([\w.-]+)_R([12])\.fastq\.gz", row["FASTQ_FILE"])
        if match is None:
            raise ValueError(
                f"Unexpected FASTQ_FILE {row['FASTQ_FILE']!r} in {filename}; "
                "expected <FASTQ ID>_R1.fastq.gz or <FASTQ ID>_R2.fastq.gz"
            )
        fqid, mate = match.groups()
        if row["READ"].strip() != mate:
            raise ValueError(
                f"READ {row['READ']!r} does not match FASTQ_FILE "
                f"{row['FASTQ_FILE']!r} in {filename}"
            )
        paired_ids.append(fqid)

    normalized = {
        "Sample Name": table["SAMPLE_NAME"],
        "Unique ID / Lane": pd.Series(paired_ids, index=table.index, dtype=str),
    }
    for column, values in normalized.items():
        if column in table.columns and not table[column].equals(values):
            raise ValueError(f"Conflicting facility and legacy column {column!r} in {filename}")
        table[column] = values
    return table


def find_fastq_pair(fqid: str, searchdirs: list[str], modality: str) -> dict[str, str]:
    """Resolve one exact read pair, ignoring facility sidecar files."""
    for searchdir in searchdirs:
        root = Path(searchdir)
        for directory in (root / fqid / "fastq", root / fqid, root):
            reads = {
                f"read{read}": directory / f"{fqid}_R{read}.fastq.gz"
                for read in (1, 2)
            }
            if all(path.is_file() for path in reads.values()):
                return {key: str(path) for key, path in reads.items()}
    raise ValueError(
        f"{modality}: could not find a complete FASTQ pair for ID {fqid!r}; "
        f"expected {fqid}_R1.fastq.gz and {fqid}_R2.fastq.gz in {searchdirs} "
        f"(directly, under {fqid}/, or under {fqid}/fastq/)"
    )


def fastq_has_min_reads(fastq: str, minimum: int) -> bool:
    """Check a four-line gzipped FASTQ, stopping once the threshold is reached."""
    if minimum == 0:
        return True
    with gzip.open(fastq, "rb") as handle:
        for line_number, _ in enumerate(handle, start=1):
            if line_number == minimum * 4:
                return True
    return False


def record_facility_values(cell: dict, row: pd.Series, fqid: str) -> None:
    """Accumulate one metadata row's facility columns into its cell's record."""
    for column in FACILITY_CELL_COLUMNS:
        if column in ("SAMPLE_NAME", "READ_COUNT") or column not in row.index:
            continue
        value = str(row[column]).strip()
        if value and value not in cell["values"].setdefault(column, []):
            cell["values"][column].append(value)
    # READ_COUNT is per FASTQ file. Counting mate 1 once per FASTQ ID gives read
    # pairs; legacy per-pair tables have no READ column and one row per pair.
    if "READ_COUNT" in row.index and str(row.get("READ", "1")).strip() == "1":
        count = str(row["READ_COUNT"]).strip()
        if count:
            if not count.isdigit():
                raise ValueError(f"READ_COUNT must be a whole number: {count!r}")
            cell["read_counts"][fqid] = int(count)


def cell_inventory(cells: dict, retained_fqids: set) -> list[dict]:
    """List every cell a gDNA batch was meant to process, processed or not."""
    inventory = []
    for sample, cell in cells.items():
        skipped = [fqid for fqid in cell["fqids"] if fqid not in retained_fqids]
        record = {
            "SAMPLE_NAME": sample,
            # Refined from the Methscan outputs once the cell is processed.
            "status": (
                "below_min_fastq_reads" if len(skipped) == len(cell["fqids"])
                else "processed"
            ),
        }
        for column in FACILITY_CELL_COLUMNS:
            if column == "READ_COUNT":
                if cell["read_counts"]:
                    record[column] = sum(cell["read_counts"].values())
            elif column in cell["values"]:
                record[column] = ";".join(cell["values"][column])
        record["fastq_ids"] = ";".join(cell["fqids"])
        record["fastq_ids_below_min_reads"] = ";".join(skipped)
        inventory.append(record)
    return inventory


def prepare_modality_config(config: dict, modality: str) -> dict:
    """Build one isolated workflow's config and sample-to-read lookup tables."""
    layer_config = deepcopy(config)
    layer_config["modality"] = modality
    layer_config["pipeline"] = (
        config["pipeline"] if modality == "cDNA" else "biscuit_methscan"
    )
    layer_config["outdir"] = str(Path(config["outdir"]) / modality)
    reference_dir = Path(layer_config["outdir"]) / "reference"
    if modality == "cDNA":
        external_index = config["reference"].get("star_index")
        index_dir = external_index or shared_star_index_dir(config["reference"]["genome"])
        layer_config["star_index_dir"] = index_dir
        layer_config["star_index_generated"] = external_index is None
        layer_config["star_index_inputs"] = [
            str(Path(index_dir) / name) for name in STAR_INDEX_FILES
        ]
    else:
        external_index = config["reference"].get("biscuit_index")
        index_dir = reference_dir / "biscuit_index"
        prefix = external_index or str(index_dir / "genome.fa")
        layer_config["biscuit_index_prefix"] = prefix
        layer_config["biscuit_index_inputs"] = (
            [prefix + suffix for suffix in BISCUIT_INDEX_SUFFIXES]
            if external_index else [str(index_dir)]
        )
    layer_dir = Path(config["datadir"]) / modality
    overrides = config["ilse_info"].get(modality) or {}
    if not isinstance(overrides, dict):
        raise ValueError(f"ilse_info.{modality} must be a mapping")
    metadata = overrides.get("metadata")
    if metadata is None:
        if not layer_dir.is_dir():
            raise ValueError(f"{modality}: input directory does not exist: {layer_dir}")
        metadata = [
            str(path) for path in sorted(layer_dir.iterdir())
            if path.is_file() and path.suffix.lower() in METADATA_EXTENSIONS
        ]
        if not metadata:
            raise ValueError(
                f"{modality}: no metadata tables found directly in {layer_dir}; "
                "expected .xls, .xlsx, .csv or .tsv"
            )
    metadata = path_list(metadata, f"{modality} metadata")
    fastqdirs = path_list(
        overrides.get("fastqdir", [str(layer_dir / "fastq")]),
        f"{modality} FASTQ", directory=True,
    )
    layer_config["ilse_info"] = {"metadata": metadata, "fastqdir": fastqdirs}
    layer_config["samples"] = overrides.get("samples", config.get("samples", []))
    patterns = sample_patterns(layer_config["samples"], modality)

    sample_to_fqid = defaultdict(list)
    fqid_to_reads = {}
    fqid_to_sample = {}
    cells = {}
    for filename in metadata:
        for _, row in read_metadata(filename).iterrows():
            if pd.isna(row["Unique ID / Lane"]) or not row["Unique ID / Lane"].strip():
                continue
            sample = row["Sample Name"]
            if patterns and not any(p.fullmatch(str(sample)) for p in patterns):
                continue
            sample = validate_identifier(sample, f"{modality} sample name in {filename}")
            fqid = validate_identifier(
                row["Unique ID / Lane"].strip(), f"{modality} FASTQ ID in {filename}"
            )
            if fqid in fqid_to_sample and fqid_to_sample[fqid] != sample:
                raise ValueError(
                    f"{modality}: FASTQ ID {fqid!r} is assigned to both "
                    f"{fqid_to_sample[fqid]!r} and {sample!r}"
                )
            if fqid not in fqid_to_reads:
                fqid_to_reads[fqid] = find_fastq_pair(fqid, fastqdirs, modality)
                fqid_to_sample[fqid] = sample
            if fqid not in sample_to_fqid[sample]:
                sample_to_fqid[sample].append(fqid)
            cell = cells.setdefault(sample, {"fqids": [], "values": {}, "read_counts": {}})
            if fqid not in cell["fqids"]:
                cell["fqids"].append(fqid)
            record_facility_values(cell, row, fqid)
    if not sample_to_fqid:
        raise ValueError(
            f"{modality}: no samples with FASTQ IDs were selected. Check metadata "
            "and samples filters; omit samples or set samples: [] to include all samples."
        )
    minimum = config.get("min_fastq_reads_gDNA", 0)
    if modality == "gDNA" and minimum > 0:
        retained_reads = {}
        for fqid, reads in fqid_to_reads.items():
            if all(fastq_has_min_reads(path, minimum) for path in reads.values()):
                retained_reads[fqid] = reads
            else:
                logging.getLogger(__name__).warning(
                    "gDNA: skipping FASTQ pair %s: at least one mate has fewer "
                    "than min_fastq_reads_gDNA=%d reads", fqid, minimum,
                )
        sample_to_fqid = {
            sample: [fqid for fqid in fqids if fqid in retained_reads]
            for sample, fqids in sample_to_fqid.items()
        }
        sample_to_fqid = {
            sample: fqids for sample, fqids in sample_to_fqid.items() if fqids
        }
        fqid_to_reads = retained_reads
        if not sample_to_fqid:
            raise ValueError(
                f"gDNA: no FASTQ pairs passed min_fastq_reads_gDNA={minimum}; "
                "both mates of each pair must meet the threshold"
            )
    layer_config["sample_to_fqid"] = dict(sample_to_fqid)
    layer_config["fqid_to_reads"] = fqid_to_reads
    if modality == "gDNA":
        layer_config["cell_inventory"] = cell_inventory(cells, set(fqid_to_reads))
    if layer_config.get("star_index_generated"):
        layer_config["star_sjdb_overhang"] = detect_sjdb_overhang(fqid_to_reads, modality)
    return layer_config
