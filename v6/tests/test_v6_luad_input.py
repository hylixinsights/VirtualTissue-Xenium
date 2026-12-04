"""Regression checks for the explicitly chosen lung annotation and ROI membership."""
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

import pytest

ad = pytest.importorskip("anndata")
import numpy as np
import pandas as pd

path = Path(__file__).resolve().parents[1] / "examples/v6/luad/build_inputs.py"
spec = spec_from_file_location("luad_v6_input", path)
luad = module_from_spec(spec)
spec.loader.exec_module(luad)


def test_lineage_source_and_cell_type_are_independent():
    obs = pd.DataFrame({"cell_type": ["Tumor_proliferating", "CAF"], "first_type": ["T_CD4", "T_CD8"]})
    labels, lineages, provenance = luad.identities(obs)
    assert list(labels) == ["Tumor_proliferating", "CAF"]
    assert list(lineages) == ["malignant", "fibroblast"]
    assert provenance["source"] == "explicit_cell_type_map"
    obs["lineages"] = ["unknown", "endothelial"]
    assert list(luad.identities(obs)[1]) == ["unknown", "endothelial"]
    obs["lineage"] = ["malignant", "endothelial"]
    with pytest.raises(ValueError, match="disagree"):
        luad.identities(obs)


def test_contiguous_windows_include_background_and_named_tls_candidates():
    obs = pd.DataFrame({"geodesic_candidate_id": [2, -1, 2, -2]}, index=["c", "b", "a", "d"])
    xy = np.array([[0., 10.], [1., 10.], [2., 10.], [10., 10.]])
    sample = ad.AnnData(np.zeros((4, 1)), obs=obs, obsm={"spatial": xy})
    rois = luad.regions(sample, 10)
    assert rois["B2"].tolist() == [0, 2]
    assert rois["W0_1"].tolist() == [0, 1, 2]
    assert rois["W1_1"].tolist() == [3]
    assert luad.nearest_rows(rois["W0_1"], xy, obs.index.to_numpy(), 2).tolist() == [1, 2]
