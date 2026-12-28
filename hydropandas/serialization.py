import json
import pathlib
from datetime import date, datetime
from io import StringIO

import numpy as np
import pyproj
from pandas import DataFrame, Timestamp, read_json


class HydropandasEncoder(json.JSONEncoder):
    def default(self, o):
        if isinstance(o, np.integer):
            return int(o)
        elif isinstance(o, np.floating):
            return float(o)
        elif isinstance(o, (pathlib.Path, pathlib.PurePath)):
            return str(o)
        elif isinstance(o, (datetime, date, Timestamp)):
            return o.isoformat()
        elif isinstance(o, pyproj.CRS):
            return o.to_string()
        elif isinstance(o, type):
            return f"class : {o.__name__}"

        # Add other conversions here
        return super().default(o)


def dataframe_to_json(df):
    """Convert a DataFrame to a JSON string that `dataframe_from_json` can read.

    Parameters
    ----------
    df : pandas.DataFrame
        DataFrame to convert, the index can contain duplicates.

    Returns
    -------
    str
    """
    # orient="columns" is the pandas default but does not support duplicates
    orient = "columns" if df.index.is_unique else "split"
    return DataFrame.to_json(df, orient=orient, date_format="iso")


def dataframe_from_json(json_str, **kwargs):
    """Create a DataFrame from a JSON string created with `dataframe_to_json`.

    Parameters
    ----------
    json_str : str
        DataFrame as a JSON string.
    **kwargs
        keyword arguments passed to pd.read_json.

    Returns
    -------
    pandas.DataFrame
    """
    # "columns" is only a list with orient="split", otherwise it is a column name
    if isinstance(json.loads(json_str).get("columns"), list):
        kwargs.setdefault("orient", "split")
    return read_json(StringIO(json_str), **kwargs)
