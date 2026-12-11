"""Join a gDNA batch's cell inventory with its per-cell metrics and Methscan stats.

Every cell the batch was meant to process keeps its row, including cells whose
FASTQ pairs all fell below min_fastq_reads_gDNA and cells Methscan filtered
out; their missing measurements stay empty. The status column says how far
each cell got:

    below_min_fastq_reads    every FASTQ pair was below the read threshold,
                             so the cell was never processed
    no_methscan_data         processed, but absent from methscan prepare
    failed_methscan_filter   in methscan prepare, removed by methscan filter
    in_matrix                passed the filter; a row of the H5AD
"""

import argparse
from pathlib import Path

import pandas as pd


KEY = "SAMPLE_NAME"
METHSCAN_COLUMNS = {
    "n_obs": "methscan_n_obs",
    "n_meth": "methscan_n_meth",
    "global_meth_frac": "methscan_global_meth_frac",
}


def read_cells(path: Path, key: str, **options) -> pd.DataFrame:
    """Read a per-cell table whose cell names stay text, whatever they look like."""
    table = pd.read_csv(path, dtype={key: str}, **options)
    if key not in table.columns:
        raise ValueError(f"{path} has no {key!r} column; found {list(table.columns)}")
    if table[key].duplicated().any():
        raise ValueError(f"{path} lists a cell more than once")
    return table


def check_known(cells: pd.Series, known: set, source: str) -> None:
    """A table naming cells the inventory did not process means stale inputs."""
    unknown = sorted(set(cells) - known)
    if unknown:
        raise ValueError(
            f"{source} has cells that were not processed in this batch: "
            f"{', '.join(unknown[:5])}{' ...' if len(unknown) > 5 else ''}"
        )


def build_cell_metadata(
    inventory: pd.DataFrame,
    metrics: pd.DataFrame,
    prepared: pd.DataFrame,
    filtered: pd.DataFrame,
) -> pd.DataFrame:
    """Left-join onto the inventory so that no inventory cell is ever dropped."""
    processed = set(inventory.loc[inventory["status"].eq("processed"), KEY])
    metrics = metrics.rename(columns={"sample": KEY})
    prepared = prepared.rename(columns={"cell_name": KEY, **METHSCAN_COLUMNS})
    prepared = prepared[[KEY, *METHSCAN_COLUMNS.values()]]
    check_known(metrics[KEY], processed, "The per-cell metrics table")
    check_known(prepared[KEY], processed, "methscan prepare")
    check_known(filtered["cell_name"], set(prepared[KEY]), "methscan filter")

    table = inventory.merge(metrics, on=KEY, how="left", validate="one_to_one")
    table = table.merge(prepared, on=KEY, how="left", validate="one_to_one")
    # The left join turns integer columns with gaps into floats; keep them whole.
    for source in (metrics, prepared):
        for column in source.columns:
            if column != KEY and pd.api.types.is_integer_dtype(source[column]):
                table[column] = table[column].astype("Int64")

    in_prepared = table[KEY].isin(prepared[KEY])
    in_filtered = table[KEY].isin(filtered["cell_name"])
    is_processed = table["status"].eq("processed")
    table.loc[is_processed, "status"] = "no_methscan_data"
    table.loc[is_processed & in_prepared, "status"] = "failed_methscan_filter"
    table.loc[is_processed & in_filtered, "status"] = "in_matrix"
    return table


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inventory", type=Path, help="Cell inventory TSV")
    parser.add_argument("--metrics", type=Path, required=True, help="Per-cell metrics TSV")
    parser.add_argument(
        "--prepared-stats", type=Path, required=True,
        help="cell_stats.csv of the unfiltered Methscan data",
    )
    parser.add_argument(
        "--filtered-stats", type=Path, required=True,
        help="cell_stats.csv of the filtered Methscan data",
    )
    parser.add_argument("-o", "--output", type=Path, required=True, help="Output TSV")
    args = parser.parse_args()

    table = build_cell_metadata(
        read_cells(args.inventory, KEY, sep="\t"),
        # The MultiQC custom-content header is commented with '#'.
        read_cells(args.metrics, "sample", sep="\t", comment="#"),
        read_cells(args.prepared_stats, "cell_name"),
        read_cells(args.filtered_stats, "cell_name"),
    )
    args.output.parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(args.output, sep="\t", index=False)


if __name__ == "__main__":
    main()
