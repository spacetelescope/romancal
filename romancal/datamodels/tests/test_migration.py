import numpy as np
import pytest
import roman_datamodels.datamodels as rdm

from romancal.datamodels.migration import MigrationWarning, update_model_version


@pytest.fixture
def latest_model():
    return rdm.ImageModel.create_fake_data()


@pytest.fixture
def latest_L3_model():
    return rdm.MosaicModel.create_fake_data()


@pytest.fixture
def old_model():
    yield rdm.ImageModel.create_fake_data(
        tag="asdf://stsci.edu/datamodels/roman/tags/wfi_image-1.4.0"
    )


@pytest.fixture
def old_L3_model():
    yield rdm.MosaicModel.create_fake_data(
        tag="asdf://stsci.edu/datamodels/roman/tags/wfi_mosaic-1.4.0"
    )


@pytest.mark.parametrize("close_on_update", [True, False])
def test_old_open_model(old_model, close_on_update, monkeypatch):
    """Purpose: close_on_update closes the original model only when requested."""
    close_called = False

    def close_watcher():
        nonlocal close_called
        close_called = True

    # check to see if model.close is called
    # patch the backing _asdf since we can't patch the DataModel
    monkeypatch.setattr(old_model._asdf, "close", close_watcher)
    with pytest.warns(MigrationWarning, match="hga_move"):
        update_model_version(old_model, close_on_update=close_on_update)
    assert close_on_update == close_called


@pytest.mark.parametrize(
    "vfs_value, wp_bool",
    [
        (1, False),
        (2, True),
    ],
)
def test_update(old_model, latest_model, vfs_value, wp_bool):
    """Purpose: ImageModel migration upgrades tag/fields and yields a valid model."""
    old_model.meta.observation.visit_file_sequence = vfs_value
    with pytest.warns(MigrationWarning, match="hga_move"):
        new_model = update_model_version(old_model)
    assert new_model is not old_model
    assert new_model.tag != old_model.tag
    assert new_model.tag == latest_model.tag
    assert new_model.meta.observation.wfi_parallel == wp_bool
    assert not new_model.meta.exposure.hga_move
    assert new_model.dq2.shape == old_model.dq.shape
    assert not new_model.dq2.any()
    assert new_model.meta.visit.wfi_acm_z_defocus_size is None
    for ref_file in [
        "darkdecaysignal",
        "integralnonlinearity",
        "inverselinearity",
        "bam",
    ]:
        assert ref_file in new_model.meta.ref_file
    # float16 schema change + required chisq/dumo arrays
    assert new_model.err.dtype == np.float16
    assert new_model.var_poisson.dtype == np.float16
    assert new_model.chisq.shape == old_model.data.shape
    assert new_model.chisq.dtype == np.float16
    assert not new_model.chisq.any()
    assert new_model.dumo.shape == old_model.data.shape
    assert new_model.dumo.dtype == np.float16
    assert not new_model.dumo.any()
    new_model.validate()


def test_ramp_update():
    """Purpose: RampModel migration fills new required fields and validates."""
    old_ramp = rdm.RampModel.create_fake_data(
        tag="asdf://stsci.edu/datamodels/roman/tags/ramp-1.4.0"
    )
    with pytest.warns(MigrationWarning, match="pixeldq2"):
        new_ramp = update_model_version(old_ramp)
    assert new_ramp.pixeldq2.shape == old_ramp.pixeldq.shape
    assert not new_ramp.pixeldq2.any()
    assert new_ramp.meta.exposure.hga_move is False
    assert new_ramp.meta.visit.wfi_acm_z_defocus_size is None
    assert "cal_step" in new_ramp.meta
    new_ramp.validate()


def test_L3_update(old_L3_model, latest_L3_model):
    """Purpose: MosaicModel migration uppercases filter and validates."""
    old_L3_model.meta.psf_match_reference_filter = "f158"
    new_L3_model = update_model_version(old_L3_model)
    assert new_L3_model is not old_L3_model
    assert new_L3_model.tag != old_L3_model.tag
    assert new_L3_model.tag == latest_L3_model.tag
    assert new_L3_model.meta.psf_match_reference_filter == "F158"
    new_L3_model.validate()


def test_no_update(latest_model):
    """Purpose: already-current models are returned unchanged."""
    new_model = update_model_version(latest_model)
    assert new_model is latest_model
