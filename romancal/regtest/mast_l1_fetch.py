"""Fetch and optionally migrate regression-test L1s from MAST.

This module supports the flight-data regtest plan (GitHub #2519 / RCAL-1468).
It is intentionally Roman-specific and separate from JWST MAST refresh tooling.

``astroquery`` is an optional dependency used only when resolving or downloading
products from MAST.
"""

from __future__ import annotations

import json
import logging
import shutil
from collections.abc import Iterable, Mapping, MutableMapping, Sequence
from dataclasses import dataclass
from importlib import resources
from pathlib import Path

__all__ = [
    "DEFAULT_MANIFEST_RESOURCE",
    "L1Role",
    "Manifest",
    "download_role",
    "fetch_roles",
    "load_manifest",
    "migrate_uncal",
    "resolve_mast_product",
]

log = logging.getLogger(__name__)

DEFAULT_MANIFEST_RESOURCE = "romancal.regtest.data/regtest_l1_manifest.json"


class MastDependencyError(ModuleNotFoundError):
    """Raised when astroquery.mast is required but not installed."""


def _require_astroquery():
    try:
        from astroquery.mast import Observations
    except ImportError as err:  # pragma: no cover - exercised via explicit raise path
        raise MastDependencyError(
            "astroquery is required for MAST download/resolve operations. "
            "Install it in the environment used to refresh regtest L1s "
            "(e.g. `uv pip install astroquery`)."
        ) from err
    return Observations


@dataclass(frozen=True)
class L1Role:
    """One logical L1 input role in the regtest suite."""

    name: str
    description: str
    source: str
    status: str
    legacy_simulated_basename: str | None = None
    mast_obs_id: str | None = None
    mast_product_filename: str | None = None
    existing_artifactory_path: str | None = None
    notes: str | None = None

    @property
    def is_mast(self) -> bool:
        return self.source == "mast"

    @property
    def is_fetchable(self) -> bool:
        return self.is_mast and self.status in {"candidate", "active"}

    @classmethod
    def from_mapping(cls, name: str, data: Mapping) -> L1Role:
        mast = data.get("mast") or {}
        return cls(
            name=name,
            description=str(data.get("description", "")),
            source=str(data["source"]),
            status=str(data["status"]),
            legacy_simulated_basename=data.get("legacy_simulated_basename"),
            mast_obs_id=mast.get("obs_id"),
            mast_product_filename=mast.get("product_filename"),
            existing_artifactory_path=data.get("existing_artifactory_path"),
            notes=data.get("notes"),
        )


@dataclass(frozen=True)
class Manifest:
    """Parsed regtest L1 role manifest."""

    schema_version: int
    description: str
    artifactory_policy: str
    mast_defaults: Mapping[str, object]
    roles: Mapping[str, L1Role]
    raw: Mapping[str, object]

    def mast_roles(self, *, fetchable_only: bool = True) -> list[L1Role]:
        roles = [role for role in self.roles.values() if role.is_mast]
        if fetchable_only:
            roles = [role for role in roles if role.is_fetchable]
        return sorted(roles, key=lambda role: role.name)

    def simulated_roles(self) -> list[L1Role]:
        return sorted(
            (role for role in self.roles.values() if role.source == "simulated"),
            key=lambda role: role.name,
        )

    def get(self, name: str) -> L1Role:
        try:
            return self.roles[name]
        except KeyError as err:
            known = ", ".join(sorted(self.roles))
            raise KeyError(f"Unknown L1 role {name!r}. Known roles: {known}") from err


def load_manifest(path: str | Path | None = None) -> Manifest:
    """Load a regtest L1 manifest from ``path`` or the packaged default."""
    if path is None:
        ref = resources.files("romancal.regtest").joinpath(
            "data/regtest_l1_manifest.json"
        )
        text = ref.read_text(encoding="utf-8")
        source = DEFAULT_MANIFEST_RESOURCE
    else:
        manifest_path = Path(path)
        text = manifest_path.read_text(encoding="utf-8")
        source = str(manifest_path)

    data = json.loads(text)
    if not isinstance(data, MutableMapping):
        raise ValueError(f"Manifest root must be a JSON object ({source})")

    roles_data = data.get("roles")
    if not isinstance(roles_data, Mapping) or not roles_data:
        raise ValueError(f"Manifest must define a non-empty 'roles' object ({source})")

    roles = {
        name: L1Role.from_mapping(name, role_data)
        for name, role_data in roles_data.items()
    }
    return Manifest(
        schema_version=int(data.get("schema_version", 1)),
        description=str(data.get("description", "")),
        artifactory_policy=str(data.get("artifactory_policy", "migrated")),
        mast_defaults=dict(data.get("mast") or {}),
        roles=roles,
        raw=dict(data),
    )


def resolve_mast_product(
    role: L1Role,
    *,
    obs_collection: str = "ROMAN",
    product_subgroup: str = "UNCAL",
) -> dict[str, object]:
    """Resolve a MAST UNCAL product for ``role``.

    Returns a dict with at least ``obs_id``, ``product_filename``, and
    ``dataURI``. Prefer the manifest ``product_filename`` when set.
    """
    if not role.is_mast:
        raise ValueError(
            f"Role {role.name!r} is not a MAST role (source={role.source})"
        )
    if not role.mast_obs_id and not role.mast_product_filename:
        raise ValueError(
            f"Role {role.name!r} needs mast.obs_id and/or mast.product_filename"
        )

    Observations = _require_astroquery()

    if role.mast_obs_id:
        table = Observations.query_criteria(
            obs_collection=obs_collection, obs_id=role.mast_obs_id
        )
    else:
        # Fall back to filename stem as obs_id convention for Roman UNCAL.
        stem = Path(role.mast_product_filename).name
        if stem.endswith("_uncal.asdf"):
            stem = stem[: -len("_uncal.asdf")]
        table = Observations.query_criteria(obs_collection=obs_collection, obs_id=stem)

    if len(table) == 0:
        raise LookupError(
            f"No MAST observation found for role {role.name!r} "
            f"(obs_id={role.mast_obs_id!r}, product={role.mast_product_filename!r})"
        )

    products = Observations.get_product_list(table[0])
    matches = []
    for row in products:
        subgroup = str(row["productSubGroupDescription"])
        filename = str(row["productFilename"])
        if subgroup != product_subgroup:
            continue
        if role.mast_product_filename and filename != role.mast_product_filename:
            continue
        matches.append(row)

    if not matches:
        available = [
            f"{row['productFilename']} ({row['productSubGroupDescription']})"
            for row in products
        ]
        raise LookupError(
            f"No {product_subgroup} product for role {role.name!r}. "
            f"Available: {available}"
        )
    if len(matches) > 1 and role.mast_product_filename is None:
        names = [str(row["productFilename"]) for row in matches]
        raise LookupError(
            f"Multiple {product_subgroup} products for role {role.name!r}: {names}. "
            "Set mast.product_filename in the manifest."
        )

    row = matches[0]
    return {
        "obs_id": str(table[0]["obs_id"]),
        "product_filename": str(row["productFilename"]),
        "dataURI": str(row["dataURI"]),
        "size": int(row["size"]) if "size" in row.colnames else None,
        "obsID": str(row["obsID"]) if "obsID" in row.colnames else None,
    }


def download_role(
    role: L1Role,
    destination: str | Path,
    *,
    obs_collection: str = "ROMAN",
    product_subgroup: str = "UNCAL",
    overwrite: bool = False,
) -> Path:
    """Download the MAST product for ``role`` into ``destination``.

    ``destination`` may be a directory (filename taken from the product) or a
    full file path. Returns the path to the downloaded file.
    """
    Observations = _require_astroquery()
    product = resolve_mast_product(
        role, obs_collection=obs_collection, product_subgroup=product_subgroup
    )
    dest = Path(destination)
    if dest.exists() and dest.is_dir():
        out_path = dest / str(product["product_filename"])
    elif dest.suffix:
        out_path = dest
        out_path.parent.mkdir(parents=True, exist_ok=True)
    else:
        dest.mkdir(parents=True, exist_ok=True)
        out_path = dest / str(product["product_filename"])

    if out_path.exists() and not overwrite:
        log.info("Skipping existing file %s", out_path)
        return out_path

    # Download into a staging directory then move/rename to the requested path.
    staging_dir = out_path.parent / f".mast_download_{role.name}"
    if staging_dir.exists():
        shutil.rmtree(staging_dir)
    staging_dir.mkdir(parents=True, exist_ok=True)

    try:
        if role.mast_obs_id:
            table = Observations.query_criteria(
                obs_collection=obs_collection, obs_id=role.mast_obs_id
            )
        else:
            table = Observations.query_criteria(
                obs_collection=obs_collection, obs_id=str(product["obs_id"])
            )
        products = Observations.get_product_list(table[0])
        # Filter to the exact product row.
        curl = products[
            [
                str(name) == product["product_filename"]
                for name in products["productFilename"]
            ]
        ]
        if len(curl) == 0:
            raise LookupError(
                f"Product {product['product_filename']!r} disappeared during download"
            )
        manifest = Observations.download_products(
            curl, download_dir=str(staging_dir), cache=False
        )
        # astroquery returns a table with Local Path column.
        local_paths = [
            Path(str(p))
            for p in manifest["Local Path"]
            if str(p).endswith(str(product["product_filename"]))
        ]
        if not local_paths:
            # Fall back to first downloaded path.
            local_paths = [Path(str(p)) for p in manifest["Local Path"]]
        if not local_paths:
            raise RuntimeError(
                f"MAST download produced no files for role {role.name!r}"
            )
        downloaded = local_paths[0]
        if out_path.exists():
            out_path.unlink()
        shutil.move(str(downloaded), str(out_path))
    finally:
        shutil.rmtree(staging_dir, ignore_errors=True)

    log.info("Downloaded %s -> %s", product["product_filename"], out_path)
    return out_path


def migrate_uncal(path: str | Path, *, output: str | Path | None = None) -> Path:
    """Open an uncal ASDF, migrate to the current datamodel, and write it back.

    Parameters
    ----------
    path
        Input uncal path.
    output
        Optional output path. Defaults to overwriting ``path``.
    """
    import roman_datamodels as rdm

    from romancal.datamodels.migration import update_model_version

    in_path = Path(path)
    out_path = Path(output) if output is not None else in_path

    model = rdm.open(in_path, lazy_load=False)
    try:
        updated = update_model_version(model, close_on_update=True)
        try:
            # Prefer DataModel save helpers when available.
            if hasattr(updated, "to_asdf"):
                updated.to_asdf(out_path)
            elif hasattr(updated, "save"):
                updated.save(out_path)
            else:  # pragma: no cover - defensive
                raise TypeError(
                    f"Do not know how to serialize migrated model type {type(updated)}"
                )
        finally:
            if hasattr(updated, "close"):
                updated.close()
    finally:
        if hasattr(model, "close"):
            try:
                model.close()
            except Exception as exc:
                log.debug("Could not close migrated input model %s: %s", in_path, exc)

    log.info("Migrated %s -> %s", in_path, out_path)
    return out_path


def fetch_roles(
    roles: Sequence[L1Role] | None = None,
    *,
    manifest: Manifest | None = None,
    destination: str | Path,
    role_names: Iterable[str] | None = None,
    migrate: bool = True,
    overwrite: bool = False,
    dry_run: bool = False,
) -> list[dict[str, object]]:
    """Fetch (and optionally migrate) MAST roles into ``destination``.

    Returns a list of result dicts with keys ``role``, ``status``, ``path``,
    and optional ``product`` / ``error``.
    """
    manifest = manifest or load_manifest()
    dest = Path(destination)
    dest.mkdir(parents=True, exist_ok=True)

    if roles is None:
        if role_names is not None:
            roles = [manifest.get(name) for name in role_names]
        else:
            roles = manifest.mast_roles(fetchable_only=True)

    results: list[dict[str, object]] = []
    mast_defaults = manifest.mast_defaults
    obs_collection = str(mast_defaults.get("obs_collection", "ROMAN"))
    product_subgroup = str(mast_defaults.get("product_subgroup", "UNCAL"))

    for role in roles:
        record: dict[str, object] = {"role": role.name}
        if not role.is_fetchable:
            record["status"] = "skipped"
            record["reason"] = f"source={role.source} status={role.status}"
            results.append(record)
            continue
        try:
            product = resolve_mast_product(
                role,
                obs_collection=obs_collection,
                product_subgroup=product_subgroup,
            )
            record["product"] = product
            out_path = dest / str(product["product_filename"])
            record["path"] = str(out_path)
            if dry_run:
                record["status"] = "resolved"
                results.append(record)
                continue
            downloaded = download_role(
                role,
                out_path,
                obs_collection=obs_collection,
                product_subgroup=product_subgroup,
                overwrite=overwrite,
            )
            record["path"] = str(downloaded)
            if migrate:
                migrate_uncal(downloaded)
            record["status"] = "ok"
        except Exception as err:
            log.exception("Failed role %s", role.name)
            record["status"] = "error"
            record["error"] = f"{type(err).__name__}: {err}"
        results.append(record)
    return results
