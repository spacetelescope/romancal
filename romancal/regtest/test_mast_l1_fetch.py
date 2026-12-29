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


class _FakeProductTable:
    """Minimal table stand-in for astroquery product lists."""

    def __init__(self, rows: list[dict]):
        self._rows = list(rows)

    def __iter__(self):
        return iter(self._rows)

    def __len__(self):
        return len(self._rows)

    def __getitem__(self, key):
        if isinstance(key, list):
            return _FakeProductTable(
                [row for row, keep in zip(self._rows, key, strict=True) if keep]
            )
        if isinstance(key, str):
            return [row[key] for row in self._rows]
        return self._rows[key]


class _FakeObsRow(dict):
    @property
    def colnames(self):
        return list(self.keys())


def _make_fake_observations(
    *,
    obs_id: str = "r_demo",
    products: list[dict] | None = None,
    download_paths: list[str] | None = None,
):
    """Build a fake astroquery.mast.Observations module for unit tests."""
    product_rows = products or [
        {
            "productSubGroupDescription": "UNCAL",
            "productFilename": "r_demo_uncal.asdf",
            "dataURI": "mast:ROMAN/product/r_demo_uncal.asdf",
            "size": 10,
            "obsID": "1",
        }
    ]
    local_paths = download_paths or ["/tmp/r_demo_uncal.asdf"]

    class FakeObservations:
        @staticmethod
        def query_criteria(**kwargs):
            return [_FakeObsRow(obs_id=obs_id)]

        @staticmethod
        def get_product_list(_obs_row):
            return _FakeProductTable([_FakeObsRow(**row) for row in product_rows])

        @staticmethod
        def download_products(products, download_dir=None, cache=False):
            return {"Local Path": list(local_paths)}

    return FakeObservations


def test_require_astroquery_missing(monkeypatch):
    """Purpose: missing astroquery raises MastDependencyError with install hint."""
    import builtins

    real_import = builtins.__import__

    def fake_import(name, *args, **kwargs):
        if name == "astroquery" or name.startswith("astroquery."):
            raise ImportError("no astroquery")
        return real_import(name, *args, **kwargs)

    monkeypatch.setattr(builtins, "__import__", fake_import)
    with pytest.raises(m.MastDependencyError, match="astroquery is required"):
        m._require_astroquery()


def test_load_manifest_rejects_non_object(tmp_path):
    """Purpose: non-object JSON root is rejected."""
    path = tmp_path / "bad.json"
    path.write_text(json.dumps([1, 2, 3]), encoding="utf-8")
    with pytest.raises(ValueError, match="JSON object"):
        m.load_manifest(path)


def test_resolve_mast_product_success(monkeypatch):
    """Purpose: resolve_mast_product returns the matching UNCAL product metadata."""
    role = m.load_manifest().get("primary_imaging")
    FakeObservations = _make_fake_observations(
        obs_id=role.mast_obs_id,
        products=[
            {
                "productSubGroupDescription": "UNCAL",
                "productFilename": role.mast_product_filename,
                "dataURI": "mast:ROMAN/product/x.asdf",
                "size": 42,
                "obsID": "99",
            },
            {
                "productSubGroupDescription": "CAL",
                "productFilename": "other.asdf",
                "dataURI": "mast:ROMAN/product/other.asdf",
                "size": 1,
                "obsID": "99",
            },
        ],
    )
    monkeypatch.setattr(m, "_require_astroquery", lambda: FakeObservations)
    product = m.resolve_mast_product(role)
    assert product["obs_id"] == role.mast_obs_id
    assert product["product_filename"] == role.mast_product_filename
    assert product["dataURI"] == "mast:ROMAN/product/x.asdf"
    assert product["size"] == 42


def test_resolve_mast_product_requires_ids():
    """Purpose: MAST roles without obs_id/product_filename cannot resolve."""
    role = m.L1Role(
        name="empty_mast",
        description="",
        source="mast",
        status="candidate",
    )
    with pytest.raises(ValueError, match="obs_id and/or mast.product_filename"):
        m.resolve_mast_product(role)


def test_resolve_mast_product_no_observation(monkeypatch):
    """Purpose: empty MAST observation query is a LookupError."""
    role = m.load_manifest().get("primary_imaging")

    class EmptyObs:
        @staticmethod
        def query_criteria(**kwargs):
            return []

    monkeypatch.setattr(m, "_require_astroquery", lambda: EmptyObs)
    with pytest.raises(LookupError, match="No MAST observation"):
        m.resolve_mast_product(role)


def test_resolve_mast_product_no_uncal_match(monkeypatch):
    """Purpose: missing UNCAL product subgroup is a LookupError."""
    role = m.load_manifest().get("primary_imaging")
    FakeObservations = _make_fake_observations(
        obs_id=role.mast_obs_id,
        products=[
            {
                "productSubGroupDescription": "CAL",
                "productFilename": "cal_only.asdf",
                "dataURI": "mast:ROMAN/product/cal_only.asdf",
                "size": 1,
                "obsID": "1",
            }
        ],
    )
    monkeypatch.setattr(m, "_require_astroquery", lambda: FakeObservations)
    with pytest.raises(LookupError, match="No UNCAL product"):
        m.resolve_mast_product(role)


def test_resolve_mast_product_multiple_uncal_without_filename(monkeypatch):
    """Purpose: ambiguous UNCAL products require mast.product_filename."""
    role = m.L1Role(
        name="multi",
        description="",
        source="mast",
        status="candidate",
        mast_obs_id="r_multi",
        mast_product_filename=None,
    )
    FakeObservations = _make_fake_observations(
        obs_id="r_multi",
        products=[
            {
                "productSubGroupDescription": "UNCAL",
                "productFilename": "a_uncal.asdf",
                "dataURI": "mast:ROMAN/product/a.asdf",
                "size": 1,
                "obsID": "1",
            },
            {
                "productSubGroupDescription": "UNCAL",
                "productFilename": "b_uncal.asdf",
                "dataURI": "mast:ROMAN/product/b.asdf",
                "size": 1,
                "obsID": "1",
            },
        ],
    )
    monkeypatch.setattr(m, "_require_astroquery", lambda: FakeObservations)
    with pytest.raises(LookupError, match="Multiple UNCAL products"):
        m.resolve_mast_product(role)


def test_resolve_mast_product_filename_stem_fallback(monkeypatch):
    """Purpose: obs_id can be derived from product_filename stem when unset."""
    role = m.L1Role(
        name="stem",
        description="",
        source="mast",
        status="candidate",
        mast_obs_id=None,
        mast_product_filename="r00001_uncal.asdf",
    )
    seen = {}

    class FakeObservations:
        @staticmethod
        def query_criteria(**kwargs):
            seen.update(kwargs)
            return [_FakeObsRow(obs_id="r00001")]

        @staticmethod
        def get_product_list(_obs_row):
            return _FakeProductTable(
                [
                    _FakeObsRow(
                        productSubGroupDescription="UNCAL",
                        productFilename="r00001_uncal.asdf",
                        dataURI="mast:ROMAN/product/r00001_uncal.asdf",
                        size=3,
                        obsID="7",
                    )
                ]
            )

    monkeypatch.setattr(m, "_require_astroquery", lambda: FakeObservations)
    product = m.resolve_mast_product(role)
    assert seen["obs_id"] == "r00001"
    assert product["product_filename"] == "r00001_uncal.asdf"


def test_download_role_writes_product(monkeypatch, tmp_path):
    """Purpose: download_role stages MAST output and moves it to destination."""
    role = m.load_manifest().get("primary_imaging")
    out = tmp_path / role.mast_product_filename

    def fake_resolve(role_arg, **kwargs):
        return {
            "obs_id": role.mast_obs_id,
            "product_filename": role.mast_product_filename,
            "dataURI": "mast:ROMAN/product/x.asdf",
            "size": 1,
        }

    class FakeObservations:
        @staticmethod
        def query_criteria(**kwargs):
            return [_FakeObsRow(obs_id=role.mast_obs_id)]

        @staticmethod
        def get_product_list(_obs_row):
            return _FakeProductTable(
                [
                    _FakeObsRow(
                        productSubGroupDescription="UNCAL",
                        productFilename=role.mast_product_filename,
                        dataURI="mast:ROMAN/product/x.asdf",
                        size=1,
                        obsID="1",
                    )
                ]
            )

        @staticmethod
        def download_products(products, download_dir=None, cache=False):
            staging = Path(download_dir)
            staged = staging / role.mast_product_filename
            staged.write_bytes(b"payload")
            return {"Local Path": [str(staged)]}

    monkeypatch.setattr(m, "resolve_mast_product", fake_resolve)
    monkeypatch.setattr(m, "_require_astroquery", lambda: FakeObservations)

    path = m.download_role(role, out, overwrite=True)
    assert path == out
    assert out.read_bytes() == b"payload"


def test_download_role_skips_existing(monkeypatch, tmp_path):
    """Purpose: existing destination is reused when overwrite is false."""
    role = m.load_manifest().get("primary_imaging")
    out = tmp_path / role.mast_product_filename
    out.write_bytes(b"keep-me")

    class NoDownloadObs:
        @staticmethod
        def query_criteria(**kwargs):
            raise AssertionError("should not query after skip path")

        @staticmethod
        def get_product_list(_obs_row):
            raise AssertionError("should not list products after skip path")

        @staticmethod
        def download_products(*args, **kwargs):
            raise AssertionError("should not download")

    monkeypatch.setattr(m, "_require_astroquery", lambda: NoDownloadObs)
    monkeypatch.setattr(
        m,
        "resolve_mast_product",
        lambda *a, **k: {
            "obs_id": role.mast_obs_id,
            "product_filename": role.mast_product_filename,
            "dataURI": "mast:ROMAN/product/x.asdf",
            "size": 1,
        },
    )

    path = m.download_role(role, out, overwrite=False)
    assert path == out
    assert out.read_bytes() == b"keep-me"


def test_migrate_uncal_uses_save(monkeypatch, tmp_path):
    """Purpose: migrate_uncal opens, migrates, and saves via DataModel helpers."""
    src = tmp_path / "in_uncal.asdf"
    src.write_bytes(b"raw")
    out = tmp_path / "out_uncal.asdf"
    events: list[str] = []

    class FakeModel:
        def close(self):
            events.append("close-input")

    class FakeUpdated:
        def save(self, path):
            events.append(f"save:{path}")
            Path(path).write_bytes(b"migrated")

        def close(self):
            events.append("close-updated")

    class FakeRdm:
        @staticmethod
        def open(path, lazy_load=False):
            events.append(f"open:{path}")
            return FakeModel()

    import sys

    import romancal.datamodels.migration as migration

    monkeypatch.setitem(sys.modules, "roman_datamodels", FakeRdm)
    monkeypatch.setattr(
        migration, "update_model_version", lambda model, **k: FakeUpdated()
    )

    result = m.migrate_uncal(src, output=out)
    assert result == out
    assert out.read_bytes() == b"migrated"
    assert events[0].startswith("open:")
    assert any(e.startswith("save:") for e in events)


def test_fetch_roles_records_errors(monkeypatch, tmp_path):
    """Purpose: per-role failures become error records instead of aborting."""
    role = m.load_manifest().get("primary_imaging")

    def boom(*args, **kwargs):
        raise RuntimeError("resolver failed")

    monkeypatch.setattr(m, "resolve_mast_product", boom)
    results = m.fetch_roles([role], destination=tmp_path, dry_run=False)
    assert results[0]["status"] == "error"
    assert "RuntimeError" in results[0]["error"]


def test_fetch_roles_by_role_names(monkeypatch, tmp_path):
    """Purpose: role_names selects roles from the manifest."""
    called: list[str] = []

    def fake_resolve(role, **kwargs):
        called.append(role.name)
        return {
            "obs_id": "x",
            "product_filename": f"{role.name}.asdf",
            "dataURI": "mast:x",
            "size": 1,
        }

    monkeypatch.setattr(m, "resolve_mast_product", fake_resolve)
    results = m.fetch_roles(
        destination=tmp_path,
        role_names=["primary_imaging"],
        dry_run=True,
    )
    assert called == ["primary_imaging"]
    assert results[0]["status"] == "resolved"


def test_cli_fetch_dry_run_json(monkeypatch, tmp_path, capsys):
    """Purpose: CLI dry-run prints JSON results and exits 0."""
    from romancal.scripts.fetch_regtest_l1s_from_mast import main

    monkeypatch.setattr(
        m,
        "fetch_roles",
        lambda **kwargs: [
            {
                "role": "primary_imaging",
                "status": "resolved",
                "path": str(tmp_path / "x.asdf"),
            }
        ],
    )
    # CLI imports fetch_roles at module level; patch there too.
    import romancal.scripts.fetch_regtest_l1s_from_mast as cli

    monkeypatch.setattr(
        cli,
        "fetch_roles",
        lambda **kwargs: [
            {
                "role": "primary_imaging",
                "status": "resolved",
                "path": str(tmp_path / "x.asdf"),
            }
        ],
    )

    rc = main(["--dry-run", "-o", str(tmp_path)])
    captured = capsys.readouterr()
    assert rc == 0
    assert "primary_imaging" in captured.out
    assert "resolved" in captured.out


def test_cli_fetch_errors_exit_nonzero(monkeypatch, tmp_path):
    """Purpose: CLI returns 1 when any role status is error."""
    import romancal.scripts.fetch_regtest_l1s_from_mast as cli

    monkeypatch.setattr(
        cli,
        "fetch_roles",
        lambda **kwargs: [{"role": "primary_imaging", "status": "error", "error": "x"}],
    )
    rc = cli.main(["-o", str(tmp_path), "--dry-run"])
    assert rc == 1
