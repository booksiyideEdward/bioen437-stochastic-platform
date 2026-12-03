from io import BytesIO
import json

import numpy as np
import pytest

from stochsim.export import to_antimony
from stochsim.validation import (REFERENCE, _bootstrap_curves, _model, _read_reference,
                                 _z_scores, _z_summary, reference_info)


def test_whole_run_bootstrap_matches_manual_replacement_draws():
    samples = np.array([[[0, 3], [1, 5]], [[14, 8], [10, 2]], [[1, 0], [8, 4]]])
    rng = np.random.default_rng(123)
    expected = np.stack([samples[rng.integers(3, size=3)] for _ in range(10)])
    means, sds = _bootstrap_curves(samples, np.random.default_rng(123), 10)
    np.testing.assert_allclose(means, expected.mean(axis=1))
    np.testing.assert_allclose(sds, expected.std(axis=1, ddof=1))


def test_z_scores_exclude_time_zero_and_detect_bias_and_undefined_points():
    differences = np.array([[0.0, 0.0], [6.0, 0.0], [-2.0, 3.0]])
    se = np.array([[0.0, 0.0], [3.0, 0.0], [2.0, 2.0]])
    values = _z_scores(differences, se)
    np.testing.assert_equal(values, [[2.0, np.nan], [-1.0, 1.5]])
    assert not _z_summary(values[:, 0])["passed"]  # |mean z| exactly 0.5
    assert not _z_summary(values[:, 1])["passed"]
    assert _z_summary(np.array([2.0, -2.0] + [0.0] * 7 + [3.0]))["passed"]


@pytest.mark.parametrize(("name", "filename"), [("v2", "v2_chain"), ("v2b", "section2_example")])
def test_reference_bundle_and_sidecar_agree(name, filename):
    folder = REFERENCE / "exploratory"
    model = _model(filename)
    assert (folder / f"{name}.ant").read_bytes() == to_antimony(model).encode("utf-8")
    content = (folder / f"{name}.npz").read_bytes()
    metadata, samples = _read_reference(name, BytesIO(content), model, load_samples=True)
    assert metadata == json.loads((folder / f"{name}.json").read_text())
    assert samples.shape[0] == len(set(metadata["seeds"])) == 500
    grid_csv = np.genfromtxt(folder / f"{name}.csv", names=True, delimiter=",")
    for col, species in enumerate(metadata["species"]):
        np.testing.assert_allclose(grid_csv[species + "_mean"], samples[:, :, col].mean(axis=0))
        np.testing.assert_allclose(grid_csv[species + "_sd"], samples[:, :, col].std(axis=0, ddof=1))


def test_reference_upload_checks_model_and_rewinds_stream():
    upload = BytesIO((REFERENCE / "exploratory" / "v2.npz").read_bytes())
    assert reference_info("v2", upload) == reference_info("v2", upload)
    with pytest.raises(ValueError, match="differ from this check"):
        reference_info("v2b", upload)
    with pytest.raises(ValueError, match="Choose the NPZ"):
        reference_info("v2", BytesIO(b"not a reference"))
