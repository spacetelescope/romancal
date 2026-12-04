"""Unit tests for regtest MAST L1 manifest and fetch helpers.

Purpose: validate manifest loading, role filtering, and resolve/download
orchestration without requiring live MAST access or multi-hundred-MB downloads.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from romancal.regtest import mast_l1_fetch as m


def test_load_packaged_manifest_has_expected_roles():
    """Purpose: packaged default manifest loads and includes core roles."""
    manifest = m.load_manifest()
    assert manifest.schema_version == 1
    assert manifest.artifactory_policy == "migrated"
    assert "primary_imaging" in manifest.roles
    assert "tweakreg_truth_parent" in manifest.roles
    assert manifest.get("tweakreg_truth_parent").source == "simulated"
    assert manifest.get("primary_imaging").is_fetchable


def test_load_manifest_from_path(tmp_path):
    """Purpose: custom manifest path is parsed into L1Role objects."""
    path = tmp_path / "manifest.json"
    path.write_text(
        json.dumps(
            {
                "schema_version": 1,
                "artifactory_policy": "migrated",
                "roles": {
                    "demo": {
                        "description": "demo role",
                        "source": "mast",
                        "status": "candidate",
                        "mast": {
                            "obs_id": "r_demo",
                            "product_filename": "r_demo_uncal.asdf",
                        },
                    }
                },
            }
        ),
        encoding="utf-8",
    )
    manifest = m.load_manifest(path)
    assert list(manifest.roles) == ["demo"]
    role = manifest.get("demo")
    assert role.mast_obs_id == "r_demo"
    assert role.mast_product_filename == "r_demo_uncal.asdf"


def test_load_manifest_rejects_empty_roles(tmp_path):
    """Purpose: empty roles mapping is a hard error."""
    path = tmp_path / "bad.json"
    path.write_text(json.dumps({"roles": {}}), encoding="utf-8")
    with pytest.raises(ValueError, match="non-empty"):
        m.load_manifest(path)


def test_mast_and_simulated_role_filters():
    """Purpose: helpers split fetchable MAST roles from keep-simulated set."""
    manifest = m.load_manifest()
    mast_names = {role.name for role in manifest.mast_roles(fetchable_only=True)}
    simulated = {role.name for role in manifest.simulated_roles()}
    assert "primary_imaging" in mast_names
    assert "primary_grism" in mast_names
    assert "tweakreg_truth_parent" in simulated
    assert "truncated_ramp_imaging" in simulated
    assert "tweakreg_truth_parent" not in mast_names


def test_get_unknown_role_lists_known_names():
    """Purpose: unknown role errors include known role names."""
    manifest = m.load_manifest()
    with pytest.raises(KeyError, match="primary_imaging"):
        manifest.get("not_a_real_role")


def test_resolve_mast_product_rejects_non_mast_role():
    """Purpose: resolve_mast_product only accepts MAST-sourced roles."""
    role = m.load_manifest().get("tweakreg_truth_parent")
    with pytest.raises(ValueError, match="not a MAST role"):
        m.resolve_mast_product(role)


def test_fetch_roles_dry_run_uses_resolver(monkeypatch, tmp_path):
    """Purpose: dry-run resolves products via resolve_mast_product and skips I/O."""
    manifest = m.load_manifest()
    role = manifest.get("primary_imaging")
    calls: list[str] = []

    def fake_resolve(role_arg, **kwargs):
        calls.append(role_arg.name)
        return {
            "obs_id": role.mast_obs_id,
            "product_filename": role.mast_product_filename,
            "dataURI": "mast:ROMAN/product/fake.asdf",
            "size": 1,
        }

    monkeypatch.setattr(m, "resolve_mast_product", fake_resolve)
    monkeypatch.setattr(
        m,
        "download_role",
        lambda *args, **kwargs: (_ for _ in ()).throw(
            AssertionError("download called")
        ),
    )
    monkeypatch.setattr(
        m,
        "migrate_uncal",
        lambda *args, **kwargs: (_ for _ in ()).throw(AssertionError("migrate called")),
    )

    results = m.fetch_roles(
        [role],
        manifest=manifest,
        destination=tmp_path,
        dry_run=True,
        migrate=True,
    )
    assert calls == ["primary_imaging"]
    assert results == [
        {
            "role": "primary_imaging",
            "product": {
                "obs_id": role.mast_obs_id,
                "product_filename": role.mast_product_filename,
                "dataURI": "mast:ROMAN/product/fake.asdf",
                "size": 1,
            },
            "path": str(tmp_path / role.mast_product_filename),
            "status": "resolved",
        }
    ]


def test_fetch_roles_skips_non_fetchable(tmp_path):
    """Purpose: simulated roles are reported as skipped, not errors."""
    role = m.load_manifest().get("tweakreg_truth_parent")
    results = m.fetch_roles([role], destination=tmp_path, dry_run=True)
    assert results[0]["status"] == "skipped"
    assert "simulated" in results[0]["reason"]


def test_fetch_roles_download_and_migrate(monkeypatch, tmp_path):
    """Purpose: non-dry-run path downloads then migrates when requested."""
    role = m.load_manifest().get("primary_imaging")
    out = tmp_path / role.mast_product_filename
    events: list[str] = []

    monkeypatch.setattr(
        m,
        "resolve_mast_product",
        lambda *a, **k: {
            "obs_id": role.mast_obs_id,
            "product_filename": role.mast_product_filename,
            "dataURI": "mast:ROMAN/product/fake.asdf",
            "size": 1,
        },
    )

    def fake_download(role_arg, destination, **kwargs):
        events.append("download")
        path = Path(destination)
        path.write_bytes(b"fake")
        return path

    def fake_migrate(path, **kwargs):
        events.append("migrate")
        return Path(path)

    monkeypatch.setattr(m, "download_role", fake_download)
    monkeypatch.setattr(m, "migrate_uncal", fake_migrate)

    results = m.fetch_roles([role], destination=tmp_path, migrate=True, overwrite=True)
    assert events == ["download", "migrate"]
    assert results[0]["status"] == "ok"
    assert results[0]["path"] == str(out)


def test_cli_list_roles_exits_zero(capsys):
    """Purpose: CLI --list-roles prints manifest roles and succeeds."""
    from romancal.scripts.fetch_regtest_l1s_from_mast import main

    rc = main(["--list-roles"])
    captured = capsys.readouterr()
    assert rc == 0
    assert "primary_imaging" in captured.out
    assert "tweakreg_truth_parent" in captured.out
