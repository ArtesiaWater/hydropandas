import geopandas as gpd
import numpy as np
import pandas as pd
import pytest

import hydropandas as hpd
from hydropandas.io import ghcn


@pytest.mark.slow
def test_read_ghcn_extent_prcp_rd():
    oc = hpd.read_ghcn(
        extent=[100000, 120000, 450000, 470000],
        crs=28992,
        elements="PRCP",
        tmin="2020",
        tmax="2021",
    )
    assert isinstance(oc, hpd.ObsCollection)

    # test if data from the knmi returns the same stations and data
    oc_knmi = hpd.read_knmi(
        xy=list(zip(oc.x, oc.y)), meteo_vars=("RD",), starts="2020", ends="2021"
    )
    assert len(oc) == len(oc_knmi)
    for name, name_knmi in zip(oc.index, oc_knmi.index):
        o = oc.loc[name]
        o_knmi = oc_knmi.loc[name_knmi]
        # calculate the distance between the two stations, they should be close to each other (within 2 km)
        d = np.sqrt((o.x - o_knmi.x) ** 2 + (o.y - o_knmi.y) ** 2)
        assert d < 2000, f"distance between GHCN and KNMI station is too large: {d}"

        s_knmi = o_knmi.obs["RD"]
        s_knmi.index = s_knmi.index.normalize()
        # check if data is the same (allowing for small differences)
        df = pd.DataFrame({"ghcn": o.obs["PRCP"], "knmi": s_knmi})
        df = df.dropna()
        if not df.empty:
            corr = df.corr().iloc[0, 1]
            assert corr > 0.99, (
                f"correlation between GHCN and KNMI data is too low: {corr}"
            )


def test_read_ghcn_units(tmp_path, monkeypatch):
    # January 2016 in Central Park, New York. PRCP is reported in 0.1 mm, SNOW and
    # SNWD in mm. Only the 23rd is filled, the blizzard with 27.3 inch of snowfall.
    station_id = "USW00094728"
    raw = {"PRCP": 587, "SNOW": 693, "SNWD": 150}
    lines = []
    for element, value in raw.items():
        values = [-9999] * 31
        values[22] = value
        data = "".join(f"{v:5d}   " for v in values)
        lines.append(f"{station_id}201601{element}{data}\n")
    (tmp_path / f"{station_id}.dly").write_text("".join(lines))

    stations = gpd.GeoDataFrame(
        {"name": ["NEW YORK CNTRL PK TWR"], "elevation": [42.7]},
        index=[station_id],
        geometry=gpd.points_from_xy([-73.9692], [40.7789]),
        crs=4326,
    )
    monkeypatch.setattr(ghcn, "get_stations", lambda extent=None: stations)
    monkeypatch.setattr(ghcn, "GHCN_DAILY_URL", str(tmp_path / "{station_id}.dly"))

    oc = hpd.read_ghcn(extent=[-74, -73.9, 40.7, 40.8])

    # the index is the end of the day
    expected = {"PRCP": 0.0587, "SNOW": 0.693, "SNWD": 0.150}
    for element, value in expected.items():
        o = oc.loc[f"{station_id}_{element}", "obs"]
        assert o.unit == "m"
        assert o.loc["2016-01-24", element] == pytest.approx(value)
