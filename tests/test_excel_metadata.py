import numpy as np
import pandas as pd
import pytest

import hydropandas as hpd


@pytest.mark.parametrize(
    "metadata",
    [
        pd.DataFrame(),
        pd.DataFrame(columns=["obs"]),
        pd.DataFrame(columns=["obs", "location", "x"]),
    ],
    ids=["blank", "minimal_headers", "metadata_headers"],
)
def test_excel_empty_metadata(tmp_path, metadata):
    path = tmp_path / "observations.xlsx"
    metadata.to_excel(path, sheet_name="metadata")

    restored = hpd.read_excel(path)

    assert restored.empty
    assert "obs" in restored


def test_excel_native_metadata_types(tmp_path):
    collection = hpd.ObsCollection(
        [
            hpd.PrecipitationObs(
                {"value": [1.5]},
                name="rain",
                meteo_var=1.5,
                source=False,
                location="archive",
                filename="archive.csv",
                unit="m",
                x=1.5,
                y=2.5,
                station=260,
            )
        ]
    )
    path = tmp_path / "observations.xlsx"
    collection.to_excel(path)

    restored = hpd.read_excel(path)

    pd.testing.assert_frame_equal(
        pd.DataFrame(restored.drop(columns="obs")),
        pd.DataFrame(collection.drop(columns="obs")),
    )


@pytest.mark.parametrize("text", ["", "NA", "N/A", "null", "001", "False"])
def test_excel_text_metadata(tmp_path, text):
    original = hpd.Obs(
        {"value": [1.0, np.nan]},
        index=pd.date_range("2020-01-01", periods=2),
        name="observation",
        location=text,
        filename=text,
        source=text,
        unit=text,
    )
    path = tmp_path / "observations.xlsx"
    hpd.ObsCollection([original]).to_excel(path)

    restored = hpd.read_excel(path)

    for attribute in ["location", "filename", "source", "unit"]:
        assert getattr(restored.obs.iloc[0], attribute) == text
        assert restored.loc[original.name, attribute] == text
    assert restored._is_consistent()
    pd.testing.assert_frame_equal(
        pd.DataFrame(restored.obs.iloc[0]), pd.DataFrame(original), check_freq=False
    )


@pytest.mark.parametrize("name", ["001", "NA", "False"])
def test_excel_observation_names(tmp_path, name):
    original = hpd.Obs({"value": [1.0]}, name=name)
    path = tmp_path / "observations.xlsx"
    hpd.ObsCollection([original]).to_excel(path)

    restored = hpd.read_excel(path)

    assert restored.index.tolist() == [name]
    assert restored.obs.iloc[0].name == name


@pytest.mark.parametrize("index_name", [None, "name"])
def test_excel_distinct_names_and_index_header(tmp_path, index_name):
    collection = hpd.ObsCollection(
        [hpd.Obs({"value": [1.0]}, name="01"), hpd.Obs({"value": [2.0]}, name="1")]
    )
    collection.index.name = index_name
    path = tmp_path / "observations.xlsx"
    collection.to_excel(path)

    restored = hpd.read_excel(path)

    assert restored.index.tolist() == ["01", "1"]
    assert restored.index.name == index_name
    assert restored.loc["01", "obs"].iloc[0, 0] == 1.0
    assert restored.loc["1", "obs"].iloc[0, 0] == 2.0


def test_excel_mixed_observations_and_missing_values(tmp_path):
    observations = [
        hpd.PrecipitationObs(
            {"rain": [0.001, np.nan]}, name="rain", meteo_var="001", x=np.nan
        ),
        hpd.WaterlvlObs(
            {"level": [np.nan, 2.0]}, name="water", location="False", x=1.5
        ),
    ]
    collection = hpd.ObsCollection(observations)
    # Additional columns retain the normal pandas interpretation of missing data.
    collection["custom_flag"] = [True, False]
    collection["custom_number"] = [3.5, None]
    collection["custom_label"] = ["NA", "001"]
    path = tmp_path / "observations.xlsx"
    collection.to_excel(path)

    restored = hpd.read_excel(path)

    assert isinstance(restored.loc["rain", "obs"], hpd.PrecipitationObs)
    assert isinstance(restored.loc["water", "obs"], hpd.WaterlvlObs)
    assert restored.loc["rain", "meteo_var"] == "001"
    assert restored.loc["rain", "obs"].meteo_var == "001"
    assert pd.isna(restored.loc["rain", "x"])
    assert pd.isna(restored.loc["rain", "obs"].x)
    assert restored.loc["water", "x"] == 1.5
    assert restored["custom_flag"].tolist() == [True, False]
    assert restored.loc["water", "obs"].meta["custom_flag"] is False
    assert pd.isna(restored.loc["water", "custom_number"])
    assert pd.isna(restored.loc["rain", "custom_label"])
    assert restored.loc["water", "custom_label"] == 1.0
    for original, result in zip(observations, restored.obs):
        pd.testing.assert_frame_equal(
            pd.DataFrame(result), pd.DataFrame(original), check_freq=False
        )
    assert restored._is_consistent()


def test_excel_meteo_var_is_not_assumed_for_other_observations(tmp_path):
    collection = hpd.ObsCollection(
        [hpd.PrecipitationObs(name="rain"), hpd.Obs(name="other")]
    )
    collection.loc["other", "meteo_var"] = "NA"
    path = tmp_path / "observations.xlsx"
    collection.to_excel(path)

    restored = hpd.read_excel(path)

    assert restored.loc["rain", "obs"].meteo_var == ""
    assert pd.isna(restored.loc["other", "meteo_var"])
    assert pd.isna(restored.loc["other", "obs"].meta["meteo_var"])
