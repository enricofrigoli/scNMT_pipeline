"""Summarize UMI extraction per cell and check the configured UMI length.

For each cell this reports the share of reads umiextract gave a UMI (from its
logs) and, from the first raw read-1 records, which UMI length puts the
trailing sequence (GGG) right after the anchor. A configured --umilen that most
cells do not fit is reported as a warning on stderr: with a wrong length,
UMITE still assigns truncated UMIs to part of the reads, so counts look normal.
"""

import argparse
from collections import Counter, defaultdict
import csv
import gzip
from pathlib import Path
import re
import statistics
import sys


LOG_PATTERN = re.compile(r"\[INFO\]\s+\S+:\s+(?P<reads>\d+) reads,\s+(?P<umi>\d+) with UMI")
LENGTHS = range(4, 17)
# Cells with fewer reads starting with the anchor give no length estimate.
MIN_ANCHORED_READS = 100
COLUMNS = (
    "sample", "umiextract_reads", "umiextract_umi_reads", "umiextract_umi_pct",
    "tso_start_pct", "trailing_at_umilen_pct", "best_umilen",
)


def parse_log(path: Path) -> tuple[int, int]:
    """Sum the per-file summary lines of one umiextract log."""
    reads = umi = 0
    found = False
    with path.open(encoding="utf-8", errors="replace") as handle:
        for line in handle:
            match = LOG_PATTERN.search(line)
            if match:
                reads += int(match["reads"])
                umi += int(match["umi"])
                found = True
    if not found:
        raise ValueError(f"{path}: no umiextract summary line")
    return reads, umi


def trailing_offsets(
    path: Path, anchor: str, trailing: str, max_reads: int
) -> tuple[int, int, Counter]:
    """Count anchor-starting reads with the trailing sequence after each UMI length."""
    sampled = anchored = 0
    hits = Counter()
    with gzip.open(path, "rt", encoding="ascii", errors="replace") as handle:
        for index, line in enumerate(handle):
            if index % 4 != 1:
                continue
            sampled += 1
            if line.startswith(anchor):
                anchored += 1
                for length in LENGTHS:
                    start = len(anchor) + length
                    if line[start:start + len(trailing)] == trailing:
                        hits[length] += 1
            if sampled >= max_reads:
                break
    return sampled, anchored, hits


def summarize(rows: list[dict], umilen: int, anchor: str, trailing: str, max_reads: int) -> list[dict]:
    by_sample = defaultdict(list)
    for row in rows:
        by_sample[row["sample"]].append(row)
    records = []
    for sample, files in sorted(by_sample.items()):
        reads = umi = sampled = anchored = 0
        hits = Counter()
        for row in files:
            file_reads, file_umi = parse_log(Path(row["log"]))
            reads += file_reads
            umi += file_umi
            if sampled < max_reads:
                counts = trailing_offsets(Path(row["read1"]), anchor, trailing, max_reads - sampled)
                sampled += counts[0]
                anchored += counts[1]
                hits += counts[2]
        record = {
            "sample": sample,
            "umiextract_reads": reads,
            "umiextract_umi_reads": umi,
            "umiextract_umi_pct": round(100 * umi / reads, 2) if reads else "",
            "tso_start_pct": round(100 * anchored / sampled, 2) if sampled else "",
            "trailing_at_umilen_pct": "",
            "best_umilen": "",
        }
        if anchored >= MIN_ANCHORED_READS:
            record["trailing_at_umilen_pct"] = round(100 * hits[umilen] / anchored, 2)
            # Ties keep the configured length.
            best = max(LENGTHS, key=lambda length: (hits[length], length == umilen))
            record["best_umilen"] = best
        records.append(record)
    return records


def report(records: list[dict], umilen: int) -> None:
    """Write the batch-level verdict to stderr, which the rule logs."""
    shares = [r["umiextract_umi_pct"] for r in records if r["umiextract_umi_pct"] != ""]
    fits = Counter(r["best_umilen"] for r in records if r["best_umilen"] != "")
    median = f"{statistics.median(shares):.1f}%" if shares else "n/a"
    print(
        f"configured --umilen {umilen}; median share of reads with a UMI {median}; "
        f"best-fitting UMI length per cell: {dict(sorted(fits.items()))}",
        file=sys.stderr,
    )
    fitting = sum(count for length, count in fits.items() if length == umilen)
    if fits and fitting * 2 < sum(fits.values()):
        best = fits.most_common(1)[0][0]
        print(
            f"WARNING: most cells fit a {best}-nt UMI, not the configured {umilen} nt; "
            "check --umilen in umiextract_args",
            file=sys.stderr,
        )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path, help="TSV with sample, fqid, log and read1 columns")
    parser.add_argument("--umilen", type=int, required=True)
    parser.add_argument("--anchor", required=True)
    parser.add_argument("--trailing", required=True)
    parser.add_argument("--max-reads", type=int, default=10000,
                        help="Raw read-1 records sampled per cell for the length check")
    parser.add_argument("-o", "--output", type=Path, required=True, help="Output TSV")
    args = parser.parse_args()

    with args.manifest.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    records = summarize(rows, args.umilen, args.anchor, args.trailing, args.max_reads)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=COLUMNS, delimiter="\t")
        writer.writeheader()
        writer.writerows(records)
    report(records, args.umilen)


if __name__ == "__main__":
    main()
