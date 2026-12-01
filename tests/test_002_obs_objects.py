import numpy as np
import pandas as pd
import pyproj
import pytest

import hydropandas as hpd


def _get_groundwater_obs(name="groundwaterobs_001", tube_nr=2):
    df = pd.DataFrame(
        index=pd.date_range("2020-1-1", "2020-1-10"),
        data={"values": np.random.rand(10)},
    )
    ground_level = np.random.random()
    x = np.random.randint(0, 10000)
    y = np.random.randint(10000, 20000)
    o = hpd.GroundwaterObs(
        df,
        name=name,
        location=name.split("_")[0],
        x=x,
        y=y,
        source="generated",
        unit="m NAP",
        ground_level=ground_level,
        tube_top=ground_level - 0.2,
        screen_bottom=ground_level - 10.0,
        screen_top=ground_level - 9.0,
        tube_nr=tube_nr,
        filename="",
        crs=28992,
        meta={"info": "you can store additional information in this dictionary"},
    )
    return o


def _get_waterlvl_obs():
    df = pd.DataFrame(
        index=pd.date_range("2020-1-1", "2020-1-10"),
        data={"values": np.random.rand(10)},
    )
    x = np.random.randint(0, 10000)
    y = np.random.randint(10000, 20000)
    o = hpd.WaterlvlObs(
        df,
        name="waterlvl_obs1",
        location="obs1",
        x=x,
        y=y,
        filename="",
        meta={"info": "you can store additional information in this dictionary"},
    )
    return o


def _obscollection_from_list():

    o_list = [
        _get_groundwater_obs(name=f"groundwaterobs_00{i}", tube_nr=i) for i in range(10)
    ]

    oc = hpd.ObsCollection.from_list(o_list)

    return oc


def test_groundwater_quality_obs():
    df = pd.DataFrame(
        index=pd.date_range("2020-1-1", "2020-1-10"), data={"pH": np.random.rand(10)}
    )
    hpd.WaterlvlObs(
        df,
        name="waterquality_obs1",
        location="waterquality",
        x=3,
        y=4,
        filename="",
        meta={"info": "you can store additional information in this dictionary"},
    )


def test_add_meta_to_df():
    oc = _obscollection_from_list()
    oc = oc.add_meta_to_df(key="all")

    assert "info" in oc.columns, "unexpected result for add_meta_to_df"


def test_copy_obs():
    o = _get_groundwater_obs(name="groundwaterobs_001", tube_nr=2)
    o2 = o.copy()

    o.meta["hello"] = "world"

    # check deep copy attributes
    assert "hello" not in o2.meta, "copy method failed"

    o3 = o.copy(deep=False)

    # check shallow copy attributes
    o.meta["answer"] = 42
    assert "answer" in o3.meta, "copy method failed"


def test_returns():
    # check if a DataFrame is returned when an ObsCollection is sliced without the
    # 'obs' column
    oc = _obscollection_from_list()

    assert isinstance(oc.loc[:, ["x", "y"]], pd.DataFrame)
    assert not isinstance(oc.loc[:, ["x", "y"]], hpd.ObsCollection)

    assert isinstance(oc.loc[:, ["x", "y", "obs"]], hpd.ObsCollection)


def test_convert_waterlvl_groundwater_obs():
    # create WaterlvlObs
    df = pd.DataFrame(
        {"measurements": np.random.randint(0, 10, 5)},
        index=pd.date_range("2020-1-1", "2020-1-5"),
    )
    o_wl = hpd.WaterlvlObs(
        df,
        name="obs",
        x=54.37326,
        y=-5.57900,
        source="my fantasy",
        location="Weirwood tree",
        meta={"place": "Winterfell"},
    )

    # This is what I want to do, but now I will lose all metadata
    o_gw = hpd.GroundwaterObs(o_wl, ground_level=200)

    assert o_wl.location == o_gw.location, "conversion failed"
    assert o_gw.ground_level == 200, "conversion failed"


def test_merge_observations_same_timeseries():
    # base
    o = _get_groundwater_obs(name="groundwaterobs_010", tube_nr=10)

    # observation with different metadata, same time series
    o2 = _get_groundwater_obs(name="groundwaterobs_010", tube_nr=10)
    o2.iloc[:, 0] = o.iloc[:, 0]

    omerged = o.merge_observation(o2, merge_metadata=False)
    # check if merged object is identical to first observation
    assert omerged.to_collection_dict() == o.to_collection_dict()


def test_merge_observations_different_timeseries():
    # base
    o = _get_groundwater_obs(name="groundwaterobs_010", tube_nr=10)

    # observation with different time series
    o2 = o.copy()
    o2.index = pd.date_range("2020-1-11", "2020-1-20")
    o2["values"] = np.random.rand(10)

    omerged = o.merge_observation(o2)

    assert omerged.shape == (
        20,
        1,
    ), "merged observation should have one column with 20 values"


def test_merge_overlapping():
    # base
    o = _get_groundwater_obs(name="groundwaterobs_010", tube_nr=10)

    # observation with partially overlapping time series and extra columns
    o2 = o.copy()
    o2.index = pd.date_range("2020-1-6", "2020-1-15")
    o2.loc[o2.index[:5], "values"] = o.loc[o.index[-5:], "values"]
    o2["valid"] = np.random.randint(0, 2, 10)
    o2["qualifier"] = "test"

    omerged = o.merge_observation(o2)

    assert omerged.shape == (
        15,
        3,
    ), "merged observation should have one column with 20 values"


def test_merge_errors():
    # base
    o = _get_groundwater_obs(name="groundwaterobs_010", tube_nr=10)

    # observation with partially overlapping time series and extra columns
    o2 = _get_waterlvl_obs()

    with pytest.raises(TypeError):
        o.merge_observation(o2)


def test_add_observation_to_oc():
    oc = _obscollection_from_list()

    name = "groundwaterobs_010"
    o = _get_groundwater_obs(name=name, tube_nr=10)

    oc_new = oc.add_observation(o)

    assert name in oc_new.index, "observation not added to collection"


def test_interpolate_obscollection():
    oc = _obscollection_from_list()

    xy = [[500, 11000], [9000, 18000]]
    oc.interpolate(xy)


def test_interpolate_kernel_selection():
    from scipy.interpolate import RBFInterpolator

    from hydropandas import util

    obsloc = pd.DataFrame(
        {"x": [0.0, 10.0, 0.0, 10.0, 5.0], "y": [0.0, 0.0, 10.0, 10.0, 5.0]},
        index=["s1", "s2", "s3", "s4", "s5"],
    )
    obsdf = pd.DataFrame(
        {
            "s1": [1.0, 1.0],
            "s2": [2.0, 2.0],
            "s3": [np.nan, 4.0],
            "s4": [np.nan, 8.0],
            "s5": [np.nan, 16.0],
        },
        index=pd.date_range("2020-01-01", periods=2),
    )
    xy = [[2.5, 2.5]]

    # First timestep falls back to kernel2; second timestep should still use kernel
    res = util.interpolate(
        xy, obsdf, obsloc, kernel="thin_plate_spline", kernel2="linear"
    )
    expected_t0 = RBFInterpolator(
        obsloc.iloc[:2].to_numpy(), obsdf.iloc[0, :2].to_numpy(), kernel="linear"
    )(xy)[0]
    expected_t1 = RBFInterpolator(
        obsloc.to_numpy(), obsdf.iloc[1].to_numpy(), kernel="thin_plate_spline"
    )(xy)[0]
    assert np.isclose(res.iloc[0, 0], expected_t0)
    assert np.isclose(res.iloc[1, 0], expected_t1)

    # Non-spline kernel with more timesteps than stations should not fall back
    obsdf_gauss = pd.DataFrame(
        {col: [val] * 10 for col, val in zip(obsloc.index, [1.0, 2.0, 4.0, 8.0, 16.0])},
        index=pd.date_range("2020-01-01", periods=10),
    )
    res_gauss = util.interpolate(
        xy, obsdf_gauss, obsloc, kernel="gaussian", kernel2="linear", epsilon=0.1
    )
    expected_gauss = RBFInterpolator(
        obsloc.to_numpy(),
        obsdf_gauss.iloc[0].to_numpy(),
        kernel="gaussian",
        epsilon=0.1,
    )(xy)[0]
    assert np.allclose(res_gauss.iloc[:, 0], expected_gauss)


def test_get_obs():
    oc = _obscollection_from_list()

    # by name
    o = oc.get_obs(name="groundwaterobs_001")
    assert isinstance(o, hpd.GroundwaterObs)
    assert o.name == "groundwaterobs_001"

    # by attributes
    o = oc.get_obs(location="groundwaterobs", tube_nr=2)
    assert isinstance(o, hpd.GroundwaterObs)
    assert o.tube_nr == 2

    # multiple observations
    with pytest.raises(ValueError):
        oc.get_obs(location="groundwaterobs")

    # no observations
    with pytest.raises(ValueError):
        oc.get_obs(location="I do not exist")


def test_crs_obs():
    o = _get_groundwater_obs(name="groundwaterobs_010", tube_nr=10)
    crs = pyproj.CRS(4326)
    o.set_crs(crs, "ignore")
    assert o.crs == crs, "CRS not set correctly"

    o.x, o.y = 12.34, 56.78  # lon, lat
    o2 = o.to_crs(28992)
    assert o2.crs == pyproj.CRS(28992), "CRS not transformed correctly"
    assert (o2.x > o.x) and (o2.y > o.y), "Coordinates not transformed correctly"


def test_crs_oc():

    o_list = [
        _get_groundwater_obs(name=f"groundwaterobs_00{i}", tube_nr=i) for i in range(10)
    ]

    # when all observations have the same CRS, the ObsCollection should adopt that CRS
    oc = hpd.ObsCollection.from_list(o_list)
    assert oc.obs.values[0].crs == oc.crs, (
        "CRS of observation does not match CRS of collection"
    )

    # converting the ObsCollection to a different CRS
    oc_new = oc.to_crs(4326)
    assert oc_new.crs == pyproj.CRS(4326), "CRS of collection not transformed correctly"
    for o in oc_new.obs:
        assert o.crs == pyproj.CRS(4326), "CRS of observation not transformed correctly"

    # when the observations have different CRS, creating an ObsCollection should raise a ValueError
    crs2 = pyproj.CRS(4326)
    o_list[1].crs = crs2
    with pytest.raises(ValueError):
        hpd.ObsCollection.from_list(o_list)

    # setting a CRS for the ObsCollection should raise an error if there is already a crs defined
    with pytest.raises(ValueError):
        oc.set_crs(pyproj.CRS(4326))
