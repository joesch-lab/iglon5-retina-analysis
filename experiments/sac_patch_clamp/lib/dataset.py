"""Save/load the experiment dataset as one MATLAB .mat file (readable in MATLAB and Python).

Tables are stored as structs of equal-length columns; text columns become cell arrays.
"""
import numpy as np
import pandas as pd
import scipy.io


def table_to_struct(df):
    out = {}
    for col in df.columns:
        values = df[col]
        if values.dtype == bool:
            out[col] = values.to_numpy(dtype=np.uint8)
        elif pd.api.types.is_numeric_dtype(values):
            out[col] = values.to_numpy(dtype=float)
        else:
            out[col] = np.array(values.astype(str).tolist(), dtype=object)
    return out


def struct_to_table(struct, columns=None):
    columns = columns or list(struct.keys())
    return pd.DataFrame({c: np.atleast_1d(struct[c]) for c in columns})


def save(path, data):
    scipy.io.savemat(path, data, do_compression=True, long_field_names=True, oned_as="column")


def load(path):
    """Load the dataset as nested dicts (MATLAB structs -> dict, cell arrays -> arrays)."""
    return scipy.io.loadmat(path, simplify_cells=True)
