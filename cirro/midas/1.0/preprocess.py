#!/usr/bin/env python3

import pandas as pd

# Folders of the shared databases, relative to the shared_databases_base mapped in
# process-input.json
SHARED_DATABASES = {"gtdb_r202": "gtdb-r202"}

FORM_ONLY_PARAMS = ["database_source", "shared_database", "custom_database", "shared_databases_base"]


def database_folder(params: dict) -> str:
    """The database the form's choice stands for, with exactly one trailing slash."""

    if params["database_source"] == "custom":
        folder = params.get("custom_database")
        if not folder:
            raise ValueError("Select a Database Folder, or use a database hosted by Cirro")
    else:
        folder = params["shared_databases_base"].rstrip("/") + "/" + SHARED_DATABASES[params["shared_database"]]
    return folder.rstrip("/") + "/"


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
    require_rows(ds.params.get("input"), "The Samples table is empty: add at least one row of reads")
    ds.add_param("db", database_folder(ds.params))
    for param in FORM_ONLY_PARAMS:
        if param in ds.params:
            ds.remove_param(param)
    ds.logger.info(f"Database: {ds.params['db']}")
