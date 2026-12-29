Regression tests and flight data
================================

Roman regression tests (``romancal/regtest``, ``pytest --bigdata``) historically
used **romanisim-simulated** L1 ``*_uncal.asdf`` files packaged into Artifactory
by :file:`romancal/scripts/make_regtestdata.sh`. Public WFI L1 products on MAST
enable shifting most of those inputs to **flight-derived** data while keeping a
small simulated residual set for specialty behavior.

This page documents the maintainer workflow for that transition
(GitHub `#2519 <https://github.com/spacetelescope/romancal/issues/2519>`_ /
RCAL-1468). It does **not** change how CI downloads Artifactory trees today;
bigdata tests still use ``ci_watson`` / ``RegtestData.get_data``.

Design summary
--------------

* **Primary inputs**: public MAST ``UNCAL`` ASDF L1s, selected by role in the
  packaged manifest
  :file:`romancal/regtest/data/regtest_l1_manifest.json`.
* **Artifactory policy**: store **migrated** L1 copies used by
  ``make_regtestdata.sh`` and the suite. Record original MAST ``obs_id`` /
  ``product_filename`` in the manifest for provenance. Raw MAST bytes need not
  be retained.
* **Intermediate step inputs/truths**: still produced and tracked (no
  L1-only restructure). Early-step isolation remains intentional.
* **Roman-specific tooling**: do not depend on JWST MAST refresh utilities.
* **Optional dependency**: ``astroquery`` is required only to resolve/download
  from MAST (install in the maintainer environment; not a core pipeline
  dependency).

Role map (manifest)
-------------------

Each logical L1 has a **role** (for example ``primary_imaging``,
``primary_grism``, ``tweakreg_truth_parent``). Roles are either:

* ``source: mast`` with ``status: candidate`` or ``active`` — fetchable from
  MAST using fixed ``obs_id`` / ``product_filename``;
* ``source: simulated`` with ``status: keep_simulated`` — still produced by
  ``romanisim`` (see ``romanisim`` script ``romancal_make_regtest_l1s.sh``);
* ``source: tvac`` — existing ground/TVAC Artifactory products.

Keep-simulated roles (initial inventory)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

* **tweakreg_truth_parent** — ``test_tweakreg.py`` compares the aligned WCS to
  ``asdf["romanisim"]["wcs"]`` on the parent uncal (DMS checks). Flight L1s do
  not carry that truth WCS.
* **truncated_ramp_*** — specialty short ramps (``romanisim --truncate``).
* **sixteen_resultant_*** — MA-table / 16-resultant specialty coverage until a
  verified flight analogue is curated.

TVAC roles stay on their existing Artifactory paths.

Candidate MAST roles (initial inventory)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Concrete public products were verified reachable on MAST (calib_level 1,
``productSubGroupDescription=UNCAL``) when the manifest was authored. They are
starting points and may be replaced as commissioning/ops products stabilize:

* ``primary_imaging`` / ``second_exposure_imaging`` / ``second_exposure_other_sca``
  — multi-exposure F158 visit with WFI01 and WFI10.
* ``primary_grism`` — real GRISM UNCAL (prefer over pretend-spectral simulations).
* ``filter_f129`` / ``filter_f184`` — extra filters for multiband work. Legacy
  simulated F213 had **no** public F213 L1 at inventory time; F184 is the
  documented stand-in (multiband product names must be updated when wiring).

List roles anytime::

    roman_fetch_regtest_l1s_from_mast --list-roles

Refresh workflow
----------------

1. **Edit the manifest** if roles or MAST products change
   (:file:`romancal/regtest/data/regtest_l1_manifest.json`).
2. **Resolve** (no download)::

       roman_fetch_regtest_l1s_from_mast --dry-run

3. **Download + migrate** into a staging directory (files are large;
   ~0.5–0.6 GiB per UNCAL)::

       roman_fetch_regtest_l1s_from_mast -o /path/to/staging

   Use ``--role primary_imaging`` (repeatable) to limit the set, and
   ``--no-migrate`` only if you intend to migrate elsewhere. Migration uses
   :func:`romancal.datamodels.migration.update_model_version`.
4. **Keep simulated L1s** for keep-simulated roles via the romanisim L1 script.
5. **Run** :file:`romancal/scripts/make_regtestdata.sh` with the staged uncal
   set (flight names and residual simulated/TVAC names) to rebuild intermediate
   inputs and truths. Prefer ``--update_version=True`` on strun invocations that
   start from L1 when inputs may lag the installed datamodels.
6. **Upload** the resulting tree to Artifactory (``roman-pipeline`` / agreed
   env) using existing jf/upload practices.
7. **Wire tests** to new basenames when cutting over (separate change from
   introducing the fetch tooling). Leave tweakreg on the simulated parent.

Occasional full re-cuts from MAST are expected so migration continues to
exercise real work; it is not required every pipeline build.

CLI reference
-------------

Entry point: ``roman_fetch_regtest_l1s_from_mast``
(module :mod:`romancal.scripts.fetch_regtest_l1s_from_mast`).

Library helpers live in :mod:`romancal.regtest.mast_l1_fetch`
(``load_manifest``, ``resolve_mast_product``, ``download_role``,
``migrate_uncal``, ``fetch_roles``).

Out of scope (follow-ons)
-------------------------

* Removing intermediate step files from Artifactory.
* ``pytest --bigdata --frommast`` end-to-end runner.
* Shared JWST/Roman MAST refresh tooling.
* Making ``--update_version`` the default for all user pipeline runs.
* Structural parquet catalog comparisons
  (`#1994 <https://github.com/spacetelescope/romancal/issues/1994>`_) —
  orthogonal bonus when regenerating truths.
