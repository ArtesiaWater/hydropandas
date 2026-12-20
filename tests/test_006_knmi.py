# %%
import logging
from pathlib import Path

import pandas as pd
import pytest

import hydropandas as hpd
from hydropandas.io import knmi

logging.basicConfig(level=logging.DEBUG)

knmidir = Path(__file__).parent / "data" / "2023-KNMI-test"


# compare api calls with pre-downloaded files
def test_knmi_meteo_station_hourly_api_values():
    stn = 260
    start = pd.Timestamp("2000-01-01")
    end = pd.Timestamp("2001-01-01")
    df, meta = knmi.get_hourly_meteo_api(stn=stn, meteo_var="RH", start=start, end=end)

    df2, _ = knmi.interpret_knmi_file(
        df,
        meta=meta,
        meteo_var="RH",
        start=start,
        end=end,
        add_day=False,
        add_hour=True,
    )
    truth, _ = knmi.parse_data(knmidir / "uurgeg_260_1991-2000.txt")

    # check raw data
    pd.testing.assert_series_equal(
        df["RH"].loc["2000-01-01 01:00:00":"2001-01-01 00:00:00"], truth["RH"]
    )
    # check after interpretation, since interpretation converts to UTC+1,
    # values have shifted 1h
    assert (
        df2.loc["2000-01-01 06:00:00", "RH"] * 1e4
        == truth.loc["2000-01-01 05:00:00", "RH"]
    )


def test_knmi_meteo_station_daily_api_values():
    stn = 260
    start = pd.Timestamp("2000-01-01")
    end = pd.Timestamp("2001-01-01")
    df, meta = knmi.get_daily_meteo_api(stn=stn, meteo_var="RH", start=start, end=end)
    df3, _ = knmi.interpret_knmi_file(
        df,
        meta,
        meteo_var="RH",
        start=start,
        end=end,
        add_day=True,
        add_hour=True,
    )
    truth, _ = knmi.parse_data(knmidir / "etmgeg_260.txt")
    # check raw data
    pd.testing.assert_series_equal(
        df["RH"].loc["2000"], truth["RH"].loc["2000"], check_dtype=False
    )
    # check after interpretation, registration moved to end of day
    assert df3.loc["2000-01-02 01:00:00", "RH"] * 1e4 == truth.loc["2000-01-01", "RH"]


def test_knmi_meteo_station_daily_url_values():
    stn = 260
    start = pd.Timestamp("2000-01-01")
    end = pd.Timestamp("2001-01-01")
    # daily data from meteorological stations
    df, meta = knmi.get_daily_meteo_url(stn=stn)
    df2, _ = knmi.interpret_knmi_file(
        df,
        meta,
        meteo_var="RH",
        start=start,
        end=end,
        add_day=True,
        add_hour=True,
    )
    truth, _ = knmi.parse_data(knmidir / "etmgeg_260.txt")
    # check raw data
    pd.testing.assert_series_equal(
        df["RH"].loc["2000"], truth["RH"].loc["2000"], check_dtype=False
    )
    # check after interpretation, registration moved to end of day
    assert df2.loc["2000-01-02 01:00:00", "RH"] * 1e4 == truth.loc["2000-01-01", "RH"]

    # also check if equal to api result
    df_api, meta_api = knmi.get_daily_meteo_api(
        stn=stn, meteo_var="RH", start=start, end=end
    )
    df_api, _ = knmi.interpret_knmi_file(
        df_api,
        meta_api,
        meteo_var="RH",
        start=start,
        end=end,
        add_day=True,
        add_hour=True,
    )
    pd.testing.assert_frame_equal(df2, df_api)


def test_knmi_daily_rainfall_api_values():
    stn = 550
    start = pd.Timestamp("2000-01-01")
    end = pd.Timestamp("2000-12-31")
    df, meta = knmi.get_daily_rainfall_api(stn=stn, start=start, end=end)
    df2, _ = knmi.interpret_knmi_file(
        df,
        meta,
        meteo_var="RD",
        start=start,
        end=end,
        add_day=False,
        add_hour=True,
    )
    truth, _ = knmi.parse_data(knmidir / "neerslaggeg_DE-BILT_550.txt")
    # check raw data
    pd.testing.assert_series_equal(df.loc[start:end, "RD"], truth["RD"])
    # check after interpretation
    pd.testing.assert_series_equal(
        df2["RD"] * 1e4,
        truth["RD"],
        check_index=False,
        check_dtype=False,
        atol=1e-8,
        rtol=1e-8,
    )


def test_knmi_daily_rainfall_api_values_edge_case():
    # https://github.com/ArtesiaWater/hydropandas/issues/359
    stn = 550
    start = pd.Timestamp("2000-01-01 01:30")
    end = pd.Timestamp("2000-01-04 01:30")
    df, meta = knmi.get_daily_rainfall_api(stn=stn, start=start, end=end)
    df2, _ = knmi.interpret_knmi_file(
        df,
        meta,
        meteo_var="RD",
        start=start,
        end=end,
        add_day=False,
        add_hour=True,
    )
    assert df2.index[0].date() == start.date()


def test_knmi_daily_rainfall_url_values():
    stn = 550
    stn_name = knmi.get_station_name(stn=stn)
    start = pd.Timestamp("2000-01-01")
    end = pd.Timestamp("2000-12-31")
    # daily data from rainfall-stations
    df, meta = knmi.get_daily_rainfall_url(stn, stn_name)

    df2, _ = knmi.interpret_knmi_file(
        df,
        meta,
        meteo_var="RD",
        start=start,
        end=end,
        add_day=False,
        add_hour=True,
    )

    truth, _ = knmi.parse_data(knmidir / "neerslaggeg_DE-BILT_550.txt")
    # check raw data
    pd.testing.assert_series_equal(
        df.loc[start:end, "RD"], truth["RD"], check_dtype=False
    )
    # check after interpretation
    pd.testing.assert_series_equal(
        df2["RD"] * 1e4,
        truth["RD"],
        check_index=False,
        check_dtype=False,
        atol=1e-8,
        rtol=1e-8,
    )


# test reading other files
def test_read_daily_rainfall():
    # neerslagstation
    knmi.get_knmi_obs(
        fname=knmidir / "neerslaggeg_ESBEEK_831.txt",
        start="2010-1-1",
        end="2010-1-10",
    )


def test_read_daily_rainfall2():
    # neerslagstation
    knmi.get_knmi_obs(fname=knmidir / "neerslaggeg_VILSTEREN_342.txt")


def test_read_daily_rainfall3():
    # neerslagstation
    knmi.get_knmi_obs(fname=knmidir / "precipitation_st_anthonis.txt")


def test_read_hourly_meteo():
    # neerslagstation
    knmi.get_knmi_obs(
        fname=knmidir / "uurgeg_260_2001-2010.txt",
        meteo_var="RH",
        interval="hourly",
    )


def test_xy():
    # get only results from 1951-7-1
    _, meta1 = knmi.get_knmi_obs(
        xy=(150000, 330000),
        meteo_var="RD",
        start=pd.Timestamp("1951-1-1"),
        end=pd.Timestamp("1952-1-1"),
    )

    assert meta1["station"] == 976

    # fill results before 1951-7-1 with nearest station
    _ = knmi.get_knmi_obs(
        xy=(150000, 330000),
        meteo_var="RD",
        start=pd.Timestamp("1951-1-1"),
        end=pd.Timestamp("1952-1-1"),
        fill_missing_obs=True,
    )


def test_calculate_evaporation():
    knmi.get_knmi_obs(
        stn=260,
        meteo_var="makkink",
        start=pd.Timestamp("2010-1-1"),
        end=pd.Timestamp("2010-1-10"),
    )

    knmi.get_knmi_obs(
        stn=260,
        meteo_var="penman",
        start=pd.Timestamp("2010-1-1"),
        end=pd.Timestamp("2010-1-10"),
    )

    knmi.get_knmi_obs(
        stn=260,
        meteo_var="hargreaves",
        start=pd.Timestamp("2010-1-1"),
        end=pd.Timestamp("2010-1-10"),
    )


def test_download_without_data():
    dfrd, _ = knmi.get_knmi_obs(
        324, meteo_var="RD", start=pd.Timestamp("2018"), end=pd.Timestamp("2020")
    )
    assert dfrd.empty, "expected empty DataFrame"

    dfev, _ = knmi.get_knmi_obs(
        265, meteo_var="EV24", start=pd.Timestamp("1959"), end=pd.Timestamp("1963")
    )
    assert dfev.empty, "expected empty DataFrame"


def test_fill_missing_measurements():
    settings = knmi._get_default_settings({"fill_missing_obs": True})

    # nothing is missing
    knmi.get_timeseries_stn(
        260,
        "RH",
        settings=settings,
        start=pd.Timestamp("2010-1-1"),
        end=pd.Timestamp("2010-1-10"),
    )

    # missing all data
    df, meta = knmi.get_timeseries_stn(
        265,
        meteo_var="EV24",
        settings=settings,
        start=pd.Timestamp("1959-1-1"),
        end=pd.Timestamp("1959-1-10"),
    )

    assert meta["station"] == 265, "expected metadata from different station"
    assert (df["station"] == "260").all(), "expected metadata from different station"

    # missing some data
    _, meta = knmi.get_timeseries_stn(
        273,
        meteo_var="RH",
        settings=settings,
        start=pd.Timestamp("1998-9-8"),
        end=pd.Timestamp("1998-9-10"),
    )

    # no data at all (test is disabled because of too many requests)
    # df, meta = knmi.get_timeseries_stn(
    #     260,
    #     meteo_var="EV24",
    #     settings=settings,
    #     start=pd.Timestamp("1951-1-1"),
    #     end=pd.Timestamp("1951-1-10"),
    # )
    # assert df.empty, "expected empty dataframe"

    # # maximum fill meteostation den Bosch
    # # loops through almost all meteo stations because there is no data in part of 1945
    # df, meta = knmi.get_timeseries_stn(
    #     265,
    #     meteo_var="RH",
    #     settings=settings,
    #     start=pd.Timestamp("1895-1-1"),
    #     end=pd.Timestamp.now(),
    # )
    # assert not df.empty, "expected filled df"


def test_fill_missing_measurements_neerslag():
    settings = knmi._get_default_settings({"fill_missing_obs": True})

    # nothing is missing RD neerslagstation De Bilt
    knmi.get_timeseries_stn(
        550,
        "RD",
        settings=settings,
        start=pd.Timestamp("2010-1-1"),
        end=pd.Timestamp("2010-1-10"),
    )

    # missing all data RD neerslagstation De Bilt
    knmi.get_timeseries_stn(
        550,
        meteo_var="RD",
        settings=settings,
        start=pd.Timestamp("1853-1-1"),
        end=pd.Timestamp("1853-1-10"),
    )

    # missing some data at the start RD meteostation 72
    df, meta = knmi.get_timeseries_stn(
        72,
        meteo_var="RD",
        settings=settings,
        start=pd.Timestamp("1986-03-25"),
        end=pd.Timestamp("1986-03-29"),
    )
    assert df["station"].astype(int).isin([72, 78]).all(), (
        "expected data from these two stations"
    )

    # missing some data at the end RD meteostation 57
    df, meta = knmi.get_timeseries_stn(
        57,
        meteo_var="RD",
        settings=settings,
        start=pd.Timestamp("1942-11-29"),
        end=pd.Timestamp("1942-12-3"),
    )
    assert df["station"].astype(int).isin([57, 79]).all(), (
        "expected data from these two stations"
    )

    # no historical data at any neerslagstation for this time period
    df, meta = knmi.get_timeseries_stn(
        550,
        meteo_var="RD",
        settings=settings,
        start=pd.Timestamp("1800-1-1"),
        end=pd.Timestamp("1800-1-10"),
    )
    assert df.empty, "expected empty dataframe"

    # no recent data at any neerslagstation for this time period
    df, meta = knmi.get_timeseries_stn(
        550,
        meteo_var="RD",
        settings=settings,
        start=pd.Timestamp.now(),
        end=pd.Timestamp.now() + pd.Timedelta(days=2),
    )
    assert df.empty, "expected empty dataframe"

    # no data for neerslagstation de Bilt for this time period
    df, meta = knmi.get_timeseries_stn(
        550,
        meteo_var="RD",
        settings=settings,
        start=pd.Timestamp("1896-1-1"),
        end=pd.Timestamp("1896-1-10"),
    )
    assert not df.empty, "expected filled df"
    assert meta["station"] == 550

    # # maximum fill neerslagstation den Bosch
    # # loops through all neerslagstations because there is not measurement at 29-10-1885
    # df, meta = knmi.get_timeseries_stn(
    #     872,
    #     meteo_var="RD",
    #     settings=settings,
    #     start=pd.Timestamp("1800-1-1"),
    #     end=pd.Timestamp.now(),
    # )
    # assert not df.empty, "expected filled df"


def test_fill_missing_obs_with_factor_enables_fill_missing_obs():
    settings = knmi._get_default_settings({"fill_missing_obs_with_factor": True})

    assert settings["fill_missing_obs_with_factor"] is True
    assert settings["fill_missing_obs"] is True
    assert settings["raise_exceptions"] is False


def test_fill_missing_measurements_with_overlap_factor():
    # Use a real-data period where station 72 (RD) is partially filled by station 78.
    stn = 72
    meteo_var = "RD"
    start = pd.Timestamp("1986-03-25")
    end = pd.Timestamp("1986-03-29")
    stn_name = knmi.get_station_name(
        stn, stations=knmi.get_stations(meteo_var=meteo_var)
    )

    settings_no_factor = knmi._get_default_settings(
        {"fill_missing_obs": True, "fill_missing_obs_with_factor": False}
    )
    settings_factor = knmi._get_default_settings(
        {"fill_missing_obs": True, "fill_missing_obs_with_factor": True}
    )

    df_no_factor, _ = knmi.fill_missing_measurements(
        stn=stn,
        meteo_var=meteo_var,
        start=start,
        end=end,
        settings=settings_no_factor,
        stn_name=stn_name,
    )
    df_factor, _ = knmi.fill_missing_measurements(
        stn=stn,
        meteo_var=meteo_var,
        start=start,
        end=end,
        settings=settings_factor,
        stn_name=stn_name,
    )

    common_idx = df_no_factor.index.intersection(df_factor.index)
    donor_idx = common_idx[
        (df_no_factor.loc[common_idx, "station"].astype(str) != str(stn))
        & (df_factor.loc[common_idx, "station"].astype(str) != str(stn))
    ]
    changed_idx = donor_idx[
        (
            df_no_factor.loc[donor_idx, meteo_var] - df_factor.loc[donor_idx, meteo_var]
        ).abs()
        > 1e-12
    ]

    assert donor_idx.size > 0, "expected filled values from nearby station(s)"
    assert changed_idx.size > 0, (
        "expected overlap-factor scaling to alter filled values"
    )


def test_obslist_from_grid():
    xy = [[x, y] for x in [104150.0, 104550.0] for y in [510150.0, 510550.0]]

    knmi.get_knmi_obslist(
        xy=xy,
        meteo_vars=["RH", "EV24"],
        starts=["2010", "2010"],
        ObsClasses=[hpd.PrecipitationObs, hpd.EvaporationObs],
    )


def test_obslist_from_locations():
    locations = pd.DataFrame(data={"x": [100000], "y": [350000]})
    knmi.get_knmi_obslist(
        locations, meteo_vars=["EV24"], ObsClasses=[hpd.EvaporationObs]
    )


def test_obslist_from_stns():
    stns = [344, 260]  # Rotterdam en de Bilt
    knmi.get_knmi_obslist(
        stns=stns,
        meteo_vars=["RH", "EV24"],
        starts=["2010", "2010"],
        ends=["2015", "2015"],
        ObsClasses=[hpd.PrecipitationObs, hpd.EvaporationObs],
    )


def test_obslist_from_stns_single_startdate():
    stns = [344, 260]  # Rotterdam en de Bilt
    knmi.get_knmi_obslist(
        stns=stns,
        meteo_vars=["RH", "EV24"],
        starts="2010",
        ends="2015",
        ObsClasses=[hpd.PrecipitationObs, hpd.EvaporationObs],
    )


def test_obslist_progress_callback():
    stns = [344, 260]  # Rotterdam en de Bilt
    calls = []

    def cb(i, total):
        calls.append((i, total))

    knmi.get_knmi_obslist(
        stns=stns,
        meteo_vars=["RH"],
        starts="2010",
        ends="2010",
        ObsClasses=[hpd.PrecipitationObs],
        progress_callback=cb,
    )

    assert len(calls) == len(stns)
    assert calls[0] == (0, len(stns))
    assert calls[-1] == (len(stns) - 1, len(stns))


def test_knmi_scenarios_obs_collection_and_filter():
    # download a small subset of scenario data for a single station
    oc = hpd.ObsCollection.from_knmi_scenarios(
        stn=550,
        years=["2033"],
        scenarios=["Mn"],
    )
    assert isinstance(oc, hpd.ObsCollection)
    assert len(oc) > 0

    # every observation should carry station and meteo_var metadata
    for o in oc.obs:
        assert o.station == 550
        assert hasattr(o, "meteo_var")

    # apply filtering using meteo_vars argument
    oc2 = hpd.ObsCollection.from_knmi_scenarios(
        stn=550,
        years=["2033"],
        scenarios=["Mn"],
        meteo_vars=["RD"],
    )
    assert len(oc2) > 0
    assert all(o.meteo_var == "RD" for o in oc2.obs)


def test_knmi_daily_rainfall():
    stn = 550
    meteo_var = "RD"
    stn_name = knmi.get_station_name(stn=stn)
    start = pd.Timestamp("2000-01-01")
    end = pd.Timestamp("2000-12-31")

    # daily data from rainfall-stations
    df, meta = knmi.get_daily_rainfall_url(stn, stn_name)

    df2, _ = knmi.interpret_knmi_file(
        df,
        meta,
        meteo_var=meteo_var,
        start=start,
        end=end,
        add_day=False,
        add_hour=True,
    )

    truth, _ = knmi.parse_data(knmidir / "neerslaggeg_DE-BILT_550.txt")

    # check raw data
    pd.testing.assert_series_equal(
        df.loc[start:end, "RD"], truth["RD"], check_dtype=False
    )
    # check after interpretation
    pd.testing.assert_series_equal(
        df2["RD"] * 1e4,
        truth["RD"],
        check_index=False,
        check_dtype=False,
        atol=1e-8,
        rtol=1e-8,
    )


def test_meteo_station_methods():
    """Test if 3 different ways (api, non-api and .txt file) of obtaining data from a meteo
    station yield the same results"""

    start = pd.Timestamp("2000-1-1")
    end = pd.Timestamp("2000-1-10")

    # daily meteo station (default)
    precip1 = hpd.PrecipitationObs.from_knmi(stn=260, start=start, end=end)

    # daily meteo station without api
    precip2 = hpd.PrecipitationObs.from_knmi(
        stn=260,
        start=start,
        end=end,
        use_api=False,
    )

    # daily meteo station from file
    precip3 = hpd.PrecipitationObs.from_knmi(
        fname=knmidir / "etmgeg_260.txt",
        start=start,
        end=end,
    )

    assert precip1.equals(precip2)
    assert precip1.equals(precip3)


def test_rainfall_station_methods():
    """Test if 3 different ways (api, non-api and .txt file) of obtaining data from a rainfall
    station yield the same results"""

    start = pd.Timestamp("2000-1-1")
    end = pd.Timestamp("2000-1-10")

    # daily rainfall station
    precip1 = hpd.PrecipitationObs.from_knmi(
        stn=550, meteo_var="RD", start=start, end=end
    )

    # daily rainfall station without api
    precip2 = hpd.PrecipitationObs.from_knmi(
        meteo_var="RD",
        stn=550,
        start=start,
        end=end,
        use_api=False,
    )

    # daily rainfall station from file
    precip3 = hpd.PrecipitationObs.from_knmi(
        fname=knmidir / "neerslaggeg_DE-BILT_550.txt",
        start=start,
        end=end,
    )

    assert precip1.equals(precip2)
    assert precip1.equals(precip3)


def test_station_967_precipitation_api_edge_case(caplog):
    """Test edge case: station 967 with RD (precipitation) via API.

    Station 967 does not have precipitation data available via the API.
    This test verifies that when requesting this combination, the function
    logs a warning and automatically switches use_api to False.

    Reference: https://github.com/ArtesiaWater/hydropandas/issues/103
    """
    start = pd.Timestamp("2010-01-01")
    end = pd.Timestamp("2010-01-10")

    # Create settings with use_api=True explicitly
    settings = knmi._get_default_settings({"use_api": True})
    assert settings["use_api"] is True, "Initial setting should be use_api=True"

    # Capture the warning log
    with caplog.at_level(logging.WARNING):
        _ = knmi.get_knmi_obs(
            stn=967,
            meteo_var="RD",
            start=start,
            end=end,
            use_api=True,
        )

    # Verify that a warning was logged about unavailable data via API
    assert any(
        "precipitation data not available for station 967 via the API" in record.message
        for record in caplog.records
        if record.levelname == "WARNING"
    ), "Expected warning about precipitation data not available via API"

    # Verify that the issue reference is in the log message
    assert any(
        "github.com/ArtesiaWater/hydropandas/issues/103" in record.message
        for record in caplog.records
        if record.levelname == "WARNING"
    ), "Expected reference to GitHub issue #103 in warning message"


def test_transform_variables_t10n_maps_to_t10():
    df = pd.DataFrame(
        {"T10": [120.0, 150.0]},
        index=pd.date_range("2020-01-01", periods=2, freq="h"),
    )
    variables = {"T10N": "Minimum temperatuur (in 0.1 graden Celsius)"}

    out_df, out_vars = knmi._transform_variables(df, variables)

    assert "T10N" not in out_vars
    assert out_vars["T10"] == "Minimum temperatuur (in graden Celsius)"
    assert out_df["T10"].tolist() == [12.0, 15.0]
    assert "T10N" in variables


def test_transform_variables_t10n_and_t10_aliases_convert_once():
    df = pd.DataFrame(
        {"T10": [20.0, 30.0]},
        index=pd.date_range("2020-01-01", periods=2, freq="h"),
    )
    for variables in (
        {
            "T10N": "Minimum temperatuur (in 0.1 graden Celsius)",
            "T10": "Temperatuur (in 0.1 graden Celsius)",
        },
        {
            "T10": "Temperatuur (in 0.1 graden Celsius)",
            "T10N": "Minimum temperatuur (in 0.1 graden Celsius)",
        },
    ):
        out_df, out_vars = knmi._transform_variables(df, variables)

        assert "T10N" not in out_vars
        assert out_vars["T10"] == "Temperatuur (in graden Celsius)"
        assert out_df["T10"].tolist() == [2.0, 3.0]


def test_transform_variables_t10n_precedence_over_t10():
    df = pd.DataFrame(
        {"T10N": [120.0, 150.0], "T10": [200.0, 250.0]},
        index=pd.date_range("2020-01-01", periods=2, freq="h"),
    )
    variables = {"T10N": "Minimum temperatuur (in 0.1 graden Celsius)"}

    out_df, out_vars = knmi._transform_variables(df, variables)

    assert out_vars["T10N"] == "Minimum temperatuur (in graden Celsius)"
    assert "T10" not in out_vars
    assert out_df["T10N"].tolist() == [12.0, 15.0]
    assert out_df["T10"].tolist() == [200.0, 250.0]


def test_transform_variables_t10n_missing_raises_keyerror():
    df = pd.DataFrame(
        {"RH": [10.0, 20.0]},
        index=pd.date_range("2020-01-01", periods=2, freq="h"),
    )
    variables = {"T10N": "Minimum temperatuur"}

    with pytest.raises(KeyError, match="T10N does not exist in data"):
        knmi._transform_variables(df, variables)


def test_interpret_knmi_file_t10n_selects_t10_column():
    df = pd.DataFrame(
        {
            "STN": [260, 260],
            "EV24": [999.0, 888.0],
            "T10": [120.0, 150.0],
            "RH": [50.0, 60.0],
        },
        index=pd.date_range("2020-01-01", periods=2, freq="D"),
    )
    meta = {"T10N": "Minimum temperatuur (in 0.1 graden Celsius)"}

    meteo_df, out_vars = knmi.interpret_knmi_file(
        df,
        meta=meta,
        meteo_var="T10N",
        add_day=False,
        add_hour=False,
    )

    assert list(meteo_df.columns) == ["T10N"]
    assert meteo_df["T10N"].tolist() == [12.0, 15.0]
    assert "T10N" not in out_vars
    assert out_vars["T10"] == "Minimum temperatuur (in graden Celsius)"
