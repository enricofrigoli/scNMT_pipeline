"""Write a Methscan VMR matrix as an AnnData file, with optional per-cell metadata."""

import argparse

import anndata as ad
import pandas as pd


def h5ad_safe(obs: pd.DataFrame) -> pd.DataFrame:
    """Make metadata columns storable: h5py cannot mix text with missing values.

    Text gaps become empty strings. Count columns that pandas read as float only
    because some cell outside the matrix had no value become integers again.
    """
    obs = obs.copy()
    for column in obs.columns:
        values = obs[column]
        if pd.api.types.is_object_dtype(values) or pd.api.types.is_string_dtype(values):
            obs[column] = values.fillna("").astype(str)
        elif (
            pd.api.types.is_float_dtype(values)
            and values.notna().all()
            and (values % 1 == 0).all()
        ):
            obs[column] = values.astype("int64")
    return obs


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mean_shrunken_residuals_csv")
    parser.add_argument(
        "--obs",
        help="TSV keyed by SAMPLE_NAME; its row for each matrix cell becomes obs",
    )
    parser.add_argument("-o", "--output", required=True)
    args = parser.parse_args()

    # Read cell names as text, so a name such as 007 is not turned into 7.
    first_column = pd.read_csv(args.mean_shrunken_residuals_csv, nrows=0).columns[0]
    matrix = pd.read_csv(
        args.mean_shrunken_residuals_csv, index_col=0, dtype={first_column: str}
    )
    adata = ad.AnnData(matrix)
    if args.obs:
        metadata = pd.read_csv(
            args.obs, sep="\t", dtype={"SAMPLE_NAME": str}, index_col="SAMPLE_NAME"
        )
        missing = adata.obs_names.difference(metadata.index)
        if len(missing):
            raise ValueError(
                f"{args.obs} has no row for {len(missing)} matrix cells, "
                f"e.g. {', '.join(missing[:5])}"
            )
        obs = h5ad_safe(metadata.loc[adata.obs_names])
        obs.index.name = None
        adata.obs = obs
    adata.write_h5ad(args.output)


if __name__ == "__main__":
    main()
