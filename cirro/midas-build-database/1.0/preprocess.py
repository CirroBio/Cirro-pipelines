#!/usr/bin/env python3

import pandas as pd


def require_rows(table, message: str) -> None:
    """Cirro writes an empty file for a table with no rows, and no param for one never opened."""

    if table:
        try:
            if not pd.read_csv(table, dtype=str).empty:
                return
        except pd.errors.EmptyDataError:
            pass
    raise ValueError(message)


if __name__ == "__main__":
    from cirro.helpers.preprocess_dataset import PreprocessDataset

    ds = PreprocessDataset.from_running()
    require_rows(ds.params.get("genomes"), "The Genomes table is empty: add at least one genome")
