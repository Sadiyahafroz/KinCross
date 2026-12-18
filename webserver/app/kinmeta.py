"""Kinase table loading helper (display metadata only; never touches scores)."""
import pandas as pd

UNASSIGNED = "Unassigned"


def normalise_kinase_table(df: pd.DataFrame) -> pd.DataFrame:
    """Give kinases without a family/group label (for example SBK3 and RIOK2) an explicit
    'Unassigned' label, so that API responses never contain NaN (invalid in strict JSON)."""
    df = df.copy()
    for col in ("family", "group"):
        df[col] = df[col].where(df[col].notna() & (df[col].astype(str).str.strip() != ""), UNASSIGNED)
    return df
