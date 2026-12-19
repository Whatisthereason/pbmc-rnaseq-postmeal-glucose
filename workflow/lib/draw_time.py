import pandas as pd


def local_time(values, tz):
    """Blood-draw time as local clock time, as the earlier analysis got it from parquet.
    In CSV an aware timestamp keeps its UTC offset (+02:00 in winter, +03:00 in summer);
    a column with mixed offsets can only be parsed through UTC."""
    aware = values.astype(str).str.contains(r"(?:[+-]\d\d:?\d\d|Z)$").any()
    ts = pd.to_datetime(values, utc=aware)
    return ts.dt.tz_convert(tz) if aware else ts
