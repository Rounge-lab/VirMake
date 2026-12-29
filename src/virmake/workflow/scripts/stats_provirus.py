"""Shared provirus interpretation for sample and vOTU statistics."""

import pandas as pd


def assignment_is_true(value):
    """Missing assignment means no positive identification evidence."""
    if pd.isna(value):
        return False

    text = str(value).strip().casefold()
    if text == "true":
        return True
    if text in {"false", ""}:
        return False

    raise ValueError(f"unexpected provirus assignment: {value!r}")


def provirus_mask(table):
    return (
        table["provirus"].eq("Yes")
        | table["vir_id_provirus_assignment"].map(assignment_is_true)
    )
