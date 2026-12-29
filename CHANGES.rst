1.2.0 (2026-11-10)
==================

Breaking Changes
----------------

- Bump minimum Python version to 3.12. (`#2464
  <https://github.com/spacetelescope/romancal/issues/2464>`_)


Scripts
-------

- Add a ``--percentile`` option to ``roman_static_preview``, defaulting to a
  96%
  stretch for previews and 98% for thumbnails, and fix the script passing the
  builtin ``input`` instead of the input file. (`#2543
  <https://github.com/spacetelescope/romancal/issues/2543>`_)


``skycell``
-----------

- Improve skycell matching speed and correctness; skycells extending beyond
  their
  projection region's bounds are no longer missed, and each point on the sky
  belongs to exactly one skycell core. (`#2484
  <https://github.com/spacetelescope/romancal/issues/2484>`_)
- Reduce the memory and run time of ``SkyCells.from_names`` by searching only
  the
  named projection regions instead of every skycell name in the sky map. This
  lowers the peak memory of ``source_catalog`` on mosaics by about 1.7 GB.
  (`#2508 <https://github.com/spacetelescope/romancal/issues/2508>`_)
- Add ``SkyMap.close`` and context manager support so that the sky map
  reference
  file can be closed. (`#2509
  <https://github.com/spacetelescope/romancal/issues/2509>`_)
- Take the handedness of skycell WCSes from the skycells reference file's
  ``meta.vparity`` keyword, so that skycells adopt the standard orientation
  (right ascension increasing to the left) once a reference file with
  ``vparity = -1`` is delivered.  Deprecate ``SkyCells.from_asns``. (`#2469
  <https://github.com/spacetelescope/romancal/issues/2469>`_)


``dq_init`` (WFI-Image, WFI-Prism, WFI-Grism)
---------------------------------------------

- Skip adding the reference read and removing the data encoding offset in
  ``dq_init`` when the L1 metadata ``meta.instrument.l1_reference_read_added``
  or ``meta.instrument.l1_data_encoding_offset_removed`` indicate these were
  already done when the L1 file was made. (`#2506
  <https://github.com/spacetelescope/romancal/issues/2506>`_)
- Flag the last row and column of the guide window, treating the window stop
  values as inclusive. (`#2539
  <https://github.com/spacetelescope/romancal/issues/2539>`_)
- Flag the rows spanned by the guide window as ``GW_AFFECTED_DATA``, in
  addition to the columns. (`#2561
  <https://github.com/spacetelescope/romancal/issues/2561>`_)


``saturation`` (WFI-Image, WFI-Prism, WFI-Grism)
------------------------------------------------

- Changed the default behavior to mask pixels feeling charge migration after a
  central pixel saturates to True. (`#2532
  <https://github.com/spacetelescope/romancal/issues/2532>`_)


``refpix`` (WFI-Image, WFI-Prism, WFI-Grism)
--------------------------------------------

- Reduce peak memory usage of the reference pixel correction step dramatically
  by
  processing resultants individually. The step no longer writes its corrected
  reference pixels back to ``amp33`` or ``border_ref_pix_left`` / ``_right``,
  leaving all of them as ``dq_init`` extracted them. Also fix the arguments
  passed
  from ``RefPixStep`` to ``run_steps``, which were each shifted by one
  position. (`#2427 <https://github.com/spacetelescope/romancal/issues/2427>`_)
- Use sigma clipping in the reference pixel trend fit to reject outliers.
  (`#2496 <https://github.com/spacetelescope/romancal/issues/2496>`_)
- Fixed refpix crosstalk weighting and integrated uniform weights from ramp
  fitting. Implement dynamic row-by-row reference pixel correction for DR15
  voltage sags (`#2542
  <https://github.com/spacetelescope/romancal/issues/2542>`_)
- Check that each of the reference pixel corrections will be used by the IRRC
  before these corrections are computed in full. (`#2571
  <https://github.com/spacetelescope/romancal/issues/2571>`_)


``linearity`` (WFI-Image, WFI-Prism, WFI-Grism)
-----------------------------------------------

- Mask negative and NaN values arising from the linearity correction step.
  These should be very rare and result from reference file issues/pathological
  pixels but can propagate NaNs to Level 2. (`#2489
  <https://github.com/spacetelescope/romancal/issues/2489>`_)


``orientation``
---------------

- Implement new orientation algorithm (`#2557
  <https://github.com/spacetelescope/romancal/issues/2557>`_)


``ramp_fitting`` (WFI-Image, WFI-Prism, WFI-Grism)
--------------------------------------------------

- Reduce peak memory usage of ramp fitting by not materializing a ramp-sized
  temporary while computing the uniform-weighted slopes. (`#2430
  <https://github.com/spacetelescope/romancal/issues/2430>`_)
- Respect ``use_ramp_jump_detection`` in likelihood-based ramp fitting, and
  keep
  ``dumo`` finite where the slope is NaN. (`#2480
  <https://github.com/spacetelescope/romancal/issues/2480>`_)
- Integrated uniform weights from ramp fitting into refpix. (`#2542
  <https://github.com/spacetelescope/romancal/issues/2542>`_)


``tweakreg`` (WFI-Image)
------------------------

- Raise an informative error when an image has placeholder ``meta.wcsinfo``
  (``vparity`` = +1) left by a failed ``set_telescope_pointing``, instead of
  querying the reference catalog over an enormous area and timing out. (`#2523
  <https://github.com/spacetelescope/romancal/issues/2523>`_)
- Add a ``sigma_stat`` parameter to choose the statistic used for clipping in
  the relative and absolute fits, and make the default ``"mad"`` (previously
  ``"rmse"``), which is more robust to mismatched pairs in crowded fields.
  Raise the default ``nclip`` and ``abs_nclip`` from 3 to 10; clipping stops
  early once it converges. (`#2541
  <https://github.com/spacetelescope/romancal/issues/2541>`_)


``skymatch``
------------

- Reorder to not load all models into memory if ``on_disk=True``. (`#2497
  <https://github.com/spacetelescope/romancal/issues/2497>`_)


``resample``
------------

- Build the skycell WCS directly from the association's ``skycell_wcs_info``,
  which now records ``vparity``, instead of looking the skycell up by name.
  (`#2469 <https://github.com/spacetelescope/romancal/issues/2469>`_)
- Stop using deprecated (in python 3.15) os.path.commonprefix for determining
  output_filename based on a common prefix. (`#2512
  <https://github.com/spacetelescope/romancal/issues/2512>`_)
- Fix ``compute_var_sky`` for images with NaN data and for pixels near or below
  zero, where ``var_poisson`` is clipped. (`#2529
  <https://github.com/spacetelescope/romancal/issues/2529>`_)


``source_catalog``
------------------

- Added HEALPix-based sky summary arrays to L2 segmentation-map products from
  ``source_catalog``. The new ``skyvals`` extension stores per-healpixel
  ``healpix17``/``data``/``err``/``covfrac`` values, and ``healpix11_cov``
  stores coarse coverage indices for downstream sky-matching workflows. (`#2401
  <https://github.com/spacetelescope/romancal/issues/2401>`_)
- Convert fluxes, aperture radii, sizes, and position angles using the local
  pixel solid angle and local North direction from the WCS rather than single
  image-center values. (`#2426
  <https://github.com/spacetelescope/romancal/issues/2426>`_)
- Use photutils 3.1 to calculate the centroid error columns (replacing the
  zero-valued placeholders), ``orientation_sky``, and the standard error of the
  annulus background median. ``orientation_sky`` is now in the range (-90, 90]
  degrees instead of [0, 360).

  Pixels belonging to neighboring sources in the segmentation image are now
  excluded from the circular aperture photometry, using the same ``"mask"``
  aperture mask method as the segmentation catalog. Pixels belonging to any
  source, including the source being measured, are excluded from the annulus
  background.

  Constrain the PSF-fit positions to lie within 2.5 pixels of the source
  centroids, which stops the PSF model from drifting across extended
  sources without converging and speeds up the PSF photometry. A fit that
  ends at the limit has bit 32 set in ``psf_flags``. Like bit 8, it is set
  almost exclusively for extended sources. (`#2455
  <https://github.com/spacetelescope/romancal/issues/2455>`_)
- Record the unit of the detection image saved in the segmentation map file
  in a new ``detection_image_unit`` key. The saved image is converted to flux
  density units in place, and forced photometry previously applied the unit
  conversion to it a second time. A segmentation file from an earlier version
  of ``SourceCatalogStep`` lacks the key, so its detection image is assumed
  to be in nJy and a warning is logged. The ``detection_image`` array is no
  longer saved in the segmentation map file when no sources are detected.
  (`#2456 <https://github.com/spacetelescope/romancal/issues/2456>`_)
- Allow forced photometry on zero-source single-band prompt catalogs
  to return an empty forced catalog instead of failing when the
  forcing segmentation has no labels and no detection_image. (`#2462
  <https://github.com/spacetelescope/romancal/issues/2462>`_)
- Close epsf reference file after use. (`#2473
  <https://github.com/spacetelescope/romancal/issues/2473>`_)
- Reduced peak memory in ``source_catalog`` skyvals by converting image
  coordinates to HEALPix in row chunks instead of the full image at once.
  (`#2502 <https://github.com/spacetelescope/romancal/issues/2502>`_)
- Overhaul source detection in the SourceCatalogStep, broadly aiming to
  improve depth while not damaging purity.  The new approach blends
  matched filter detection using a range of different sized kernels
  and watershed deblending.

  The ``kernel_fwhm`` parameter is now given in arcseconds rather than
  pixels, with a new default of 0.2, and the larger detection templates are
  configurable angular sizes as well
  (``template_fwhm``, default 0.6).  The bank therefore searches the same
  physical
  scales whatever the pixel scale of the image.  ``bkg_boxsize`` is likewise
  now in arcseconds, with a default of 55 (1000 pixels at the L3 pixel scale).

  ``snr_threshold`` now applies to the matched-filter significance of the
  best-fitting template rather than to the per-pixel signal-to-noise ratio of
  the convolved image.

  New det_template, det_significance, kron_nomask_flux, kron_nomask_flux_err
  catalog columns.  The first two identify the template that led to the
  detection
  of each source and its corresponding SNR.  The second two give the
  Kron fluxes without masking regions contaminated by neighbors; kron_flux /
  kron_nomask_flux can be used as a blending estimate.

  The new ``max_sources`` option keeps only that many of the most significant
  detections; by default there is no limit. (`#2435
  <https://github.com/spacetelescope/romancal/issues/2435>`_)
- Raise the background ``exclude_percentile`` in crowded fields, where sigma
  clipping removes stars from every box, so that the background mesh is used
  instead of falling back to a single box. (`#2505
  <https://github.com/spacetelescope/romancal/issues/2505>`_)
- Drop the romanisim ``source_id`` column from the source injection catalog.
  (`#2518 <https://github.com/spacetelescope/romancal/issues/2518>`_)
- Populate ``ra_psf_err`` and ``dec_psf_err`` from the PSF fit position
  errors instead of zero-valued placeholders. (`#2525
  <https://github.com/spacetelescope/romancal/issues/2525>`_)
- Populate the ``image_flags`` column by combining the ``dq`` bits of every
  pixel
  in a source segment, and add the corresponding ``image_flags2`` column for
  ``dq2``. Columns without a schema definition no longer raise when the catalog
  is built. (`#2526 <https://github.com/spacetelescope/romancal/issues/2526>`_)
- Add ``roman_epsf_from_model``, which builds an empirical ePSF reference file
  from an L2 image and its source catalog. Add a ``psf_cfit`` column to the
  prompt source catalogs. ``get_gridded_psf_model`` now defaults to the only
  spectral type in reference files that have one. (`#2529
  <https://github.com/spacetelescope/romancal/issues/2529>`_)
- Factor shared image calibration into a module used by both the source catalog
  and time domain catalog steps. (`#2566
  <https://github.com/spacetelescope/romancal/issues/2566>`_)
- Add ``match_jitter`` parameter to allow skipping the ePSF jitter
  matching. (`#2586 <https://github.com/spacetelescope/romancal/issues/2586>`_)


``multiband_catalog``
---------------------

- Avoid reporting spurious recovered sources when source-injected
  image detection fails. (`#2641
  <https://github.com/spacetelescope/romancal/issues/2641>`_)

- Added support for injecting sources onto NaN pixels. (`#2368
  <https://github.com/spacetelescope/romancal/issues/2368>`_)
- Masked non-finite data, not just non-finite errors, when building the
  multiband detection image. (`#2443
  <https://github.com/spacetelescope/romancal/issues/2443>`_)
- Always persist ``detection_image`` on multiband segmentation maps so forced
  photometry can recompute shape parameters that match the deep catalog, and
  raise a clear error when ``forced_segmentation`` is missing
  ``detection_image``
  (`#2434 <https://github.com/spacetelescope/romancal/issues/2434>`_). (`#2444
  <https://github.com/spacetelescope/romancal/issues/2444>`_)
- Fixed L3→L3 metadata blending for multiband source catalogs so multi-filter
  products set top-level ``optical_element`` to ``None``, blend ``coadd_info``
  with min/mean/max rules (including ``max_exposure_time``), and record the
  association name in ``meta.image.filename``
  (`#2425 <https://github.com/spacetelescope/romancal/issues/2425>`_). (`#2446
  <https://github.com/spacetelescope/romancal/issues/2446>`_)
- Save the multiband detection image in the segmentation map file in flux
  density units with a ``detection_image_unit`` key, without holding a copy
  of the image. Fix the unit conversion of the multiband detection image,
  which was applied twice because the image was used as both the data and
  the convolved data. (`#2456
  <https://github.com/spacetelescope/romancal/issues/2456>`_)
- Close epsf reference file after use. (`#2473
  <https://github.com/spacetelescope/romancal/issues/2473>`_)
- Set the default value of Source Injection to true in Multiband Catalog and
  updates the related tests. (`#2531
  <https://github.com/spacetelescope/romancal/issues/2531>`_)
- Turns default setting of source injection in ``MultibandCatalogStep`` to
  false. (`#2574 <https://github.com/spacetelescope/romancal/issues/2574>`_)
- Do not copy L3 ``cal_logs`` into multiband catalog ``image_metas``. (`#2577
  <https://github.com/spacetelescope/romancal/issues/2577>`_)


``time_domain_catalog``
-----------------------

- Add TimeDomainCatalogStep, which measures PSF and forced aperture photometry
  on L2 images at the positions of sources in one or more input catalogs.
  (`#2566 <https://github.com/spacetelescope/romancal/issues/2566>`_)
- Add ``match_jitter`` parameter to allow skipping the ePSF jitter
  matching. (`#2586 <https://github.com/spacetelescope/romancal/issues/2586>`_)


Other Changes
-------------

- Bump the minimum Python version to 3.12, the minimum astropy version to 7.0,
  and the minimum scipy version to 1.15, as required by photutils 3.1. (`#2455
  <https://github.com/spacetelescope/romancal/issues/2455>`_)
- Add a second pixel data quality array ``dq2`` (``pixeldq2`` on ramps)
  alongside the existing ``dq``, carrying extra data quality flags. A new
  ``update_dq`` helper combines reference file ``dq`` and ``dq2`` into the
  science model, inferring reference pixel border trimming from the array
  shapes. The array is created empty by ``dq_init`` and carried through ramp
  fitting. Reference files that supply no ``dq2`` array leave ``dq2`` zero,
  so this does not by itself change how any data are processed. Files that
  predate ``dq2`` gain an empty array, either through ``update_version``
  (with a ``MigrationWarning``) or when a step first propagates reference
  file flags into them (with a log message). (`#2475
  <https://github.com/spacetelescope/romancal/issues/2475>`_)
- Added migration support for the ACM keyword and BAM reference file entry.
  (`#2498 <https://github.com/spacetelescope/romancal/issues/2498>`_)
- Pin scipy to not allow version 2. (`#2563
  <https://github.com/spacetelescope/romancal/issues/2563>`_)
- Allow asdf 6.x versions. (`#2564
  <https://github.com/spacetelescope/romancal/issues/2564>`_)


1.1.0 (2026-08-10)
==================

Associations
------------

- Make some of the association modules private (`#2355
  <https://github.com/spacetelescope/romancal/issues/2355>`_)
- Remove unused associations code.
  Deprecate arguments to asn_from_list: rule, ruledefs, id (none of these were
  functional)
  Deprecate arguments to skycell_asn: format, rule, id (none of these were
  functional) (`#2382
  <https://github.com/spacetelescope/romancal/issues/2382>`_)
- Add a provisional ``asn_from_list`` option that records source catalog names
  in
  association members, so that tweakreg can be run on already calibrated
  images. (`#2408 <https://github.com/spacetelescope/romancal/issues/2408>`_)


``exposure_pipeline``
---------------------

- Fix issue where ``ExposurePipeline`` always saved results. Running
  ``ExposurePipeline.call`` now returns a model, catalog and segmentation map.
  (`#2352 <https://github.com/spacetelescope/romancal/issues/2352>`_)
- Fix output file suffix when exposure pipeline is run with an association or
  ``ModelLibrary``. (`#2384
  <https://github.com/spacetelescope/romancal/issues/2384>`_)


``mosaic_pipeline``
-------------------

- Fix issue where ``MosaicPipeline`` always saved results. Running
  ``MosaicPipeline.call`` now returns a model, catalog and segmentation map.
  (`#2352 <https://github.com/spacetelescope/romancal/issues/2352>`_)


``orientation``
---------------

- Implement ability to choose local pysiaf xml folder

  Add the option `--siaf` to `roman_set_telescope_pointing` cli. (`#2367
  <https://github.com/spacetelescope/romancal/issues/2367>`_)


``ramp_fitting`` (WFI-Image, WFI-Prism, WFI-Grism)
--------------------------------------------------

- Fix read noise factor of sqrt(2) in likely ramp fitting: the Roman readnoise
  reference stores per-read noise, but stcal's likely algorithm expects CDS
  read noise (sqrt(2) times larger). (`#2360
  <https://github.com/spacetelescope/romancal/issues/2360>`_)
- Record which resultant each jump was flagged in during likelihood ramp
  fitting as a ``jump_indices`` extension on the output image, controlled by
  the
  new ``record_jumps`` step option. (`#2376
  <https://github.com/spacetelescope/romancal/issues/2376>`_)


``assign_wcs`` (WFI-Image, WFI-Prism, WFI-Grism)
------------------------------------------------

- Label GWCS transform inputs/outputs to match coordinate frame axes names.
  (`#2351 <https://github.com/spacetelescope/romancal/issues/2351>`_)


``flatfield`` (WFI-Image)
-------------------------

- Apply flat field correction to the ``dumo`` (uniform minus optimal slope)
  field. (`#2360 <https://github.com/spacetelescope/romancal/issues/2360>`_)


``flux``
--------

- Seed the flux test RNG and set comparison tolerances appropriate to float16,
  fixing an intermittent failure when scaled-down variances underflow to
  subnormal. (`#2406
  <https://github.com/spacetelescope/romancal/issues/2406>`_)


``tweakreg`` (WFI-Image)
------------------------

- Replace "JWST" with "Roman" in the name of the WCS transform produced by
  ``tweakwcs``. (`#2219
  <https://github.com/spacetelescope/romancal/issues/2219>`_)
- Updated ``tweakreg`` step status handling so exposures that were attempted
  but
  did not produce a successful WCS solution are marked ``FAILED`` (instead of
  ``COMPLETE``/implicit ``INCOMPLETE``).

  ``meta.wcs_fit_results`` is now always populated for attempted ``tweakreg``
  runs, including failed fits, and includes a new ``n_detector`` field
  recording
  the number of detectors used in the solve. (`#2342
  <https://github.com/spacetelescope/romancal/issues/2342>`_)


``resample``
------------

- Corrected the "level" and "subtracted" keys in the output resampled model to
  show correct values for the resampled image. (`#2324
  <https://github.com/spacetelescope/romancal/issues/2324>`_)


``source_catalog``
------------------

- Added a random pixel shift to injected sources. (`#2339
  <https://github.com/spacetelescope/romancal/issues/2339>`_)
- Fix issue where ``SourceCatalogStep`` always saved results. Running
  ``SourceCatalogStep.call`` now returns a catalog and segmentation map.
  (`#2352 <https://github.com/spacetelescope/romancal/issues/2352>`_)


``multiband_catalog``
---------------------

- Fix issue where ``MultibandCatalogStep`` always saved results. Running
  ``MultibandCatalogStep.call`` now returns a catalog and segmentation map.
  (`#2352 <https://github.com/spacetelescope/romancal/issues/2352>`_)


General
-------

- Allow passing association dictionaries to steps that support associations.
  (`#2393 <https://github.com/spacetelescope/romancal/issues/2393>`_)
- Depend on ``pytest-cov`` and ``pytest-doctestplus`` directly;
  ``pytest-astropy``
  0.12.0 pulls in a ``--slow`` option that collides with ``ci-watson``. (`#2405
  <https://github.com/spacetelescope/romancal/issues/2405>`_)


1.0.3 (2026-10-19)
==================

``wfi18_transient`` (WFI-Image, WFI-Prism, WFI-Grism)
-----------------------------------------------------

- Fit the WFI18 first-read transient with 4 resultants, using the last pair of
  resultants to find weakly illuminated pixels; previously 4-resultant
  exposures
  fell back on masking. Also fix the selection of weakly illuminated pixels,
  which compared each pixel against the median of its column rather than its
  row. (`#2504 <https://github.com/spacetelescope/romancal/issues/2504>`_)


1.0.2 (2026-09-08)
==================

``orientation``
---------------

- Add crds reference read for BAM to set_telescope_pointing (`#2428
  <https://github.com/spacetelescope/romancal/issues/2428>`_)


1.0.1 (2026-06-29)
==================

``orientation``
---------------

- Implement ability to choose local pysiaf xml folder

  Add the option `--siaf` to `roman_set_telescope_pointing` cli. (`#2367
  <https://github.com/spacetelescope/romancal/issues/2367>`_)


``ramp_fitting`` (WFI-Image, WFI-Prism, WFI-Grism)
--------------------------------------------------

- Fix read noise factor of sqrt(2) in likely ramp fitting: the Roman readnoise
  reference stores per-read noise, but stcal's likely algorithm expects CDS
  read noise (sqrt(2) times larger). (`#2360
  <https://github.com/spacetelescope/romancal/issues/2360>`_)


``flatfield`` (WFI-Image)
-------------------------

- Apply flat field correction to the ``dumo`` (uniform minus optimal slope)
  field. (`#2360 <https://github.com/spacetelescope/romancal/issues/2360>`_)


1.0.0 (2026-05-15)
==================

``stpipe``
----------

- Add "CRDS" to list of loggers configured by pipeline runs. (`#2310
  <https://github.com/spacetelescope/romancal/issues/2310>`_)


``exposure_pipeline``
---------------------

- Improve support for associations and add ``on_disk`` option. (`#2243
  <https://github.com/spacetelescope/romancal/issues/2243>`_)
- Centralize exposure-type routing in ``ExposurePipeline``; photom now runs for
  all types, flatfield and source_catalog are skipped for non-imaging types.
  (`#2327 <https://github.com/spacetelescope/romancal/issues/2327>`_)


``skycell``
-----------

- offload footprint construction to ``SphericalPolygon.from_wcs()`` (`#2195
  <https://github.com/spacetelescope/romancal/issues/2195>`_)


``dq_init`` (WFI-Image, WFI-Prism, WFI-Grism)
---------------------------------------------

- Added support for the data encoding offset with a unit test. (`#2250
  <https://github.com/spacetelescope/romancal/issues/2250>`_)
- Added migration support for HGA metadata. (`#2261
  <https://github.com/spacetelescope/romancal/issues/2261>`_)
- Apply hga_move migration to old L1 files and change migration to a warning.
  (`#2274 <https://github.com/spacetelescope/romancal/issues/2274>`_)
- Moved DQ init logic into dq_initialization.py and added expand_gw_flagging
  step parameter. (`#2282
  <https://github.com/spacetelescope/romancal/issues/2282>`_)
- Fix application of data encoding offset to also subtract from the amp33
  array. (`#2307 <https://github.com/spacetelescope/romancal/issues/2307>`_)


``saturation`` (WFI-Image, WFI-Prism, WFI-Grism)
------------------------------------------------

- Added n_pix_grow_sat and backup parameters to flag_saturation and the
  saturation step. (`#2286
  <https://github.com/spacetelescope/romancal/issues/2286>`_)


``refpix`` (WFI-Image, WFI-Prism, WFI-Grism)
--------------------------------------------

- Update refpix.py - bad reference pixel masking (`#2294
  <https://github.com/spacetelescope/romancal/issues/2294>`_)
- Rename ``data.py`` to ``_data.py`` to mark it as a private module. (`#2303
  <https://github.com/spacetelescope/romancal/issues/2303>`_)


``dark_current`` (WFI-Image, WFI-Prism, WFI-Grism)
--------------------------------------------------

- Moved dark current subtraction logic into standalone subtract_dark_current
  function. (`#2286 <https://github.com/spacetelescope/romancal/issues/2286>`_)


``orientation``
---------------

- Use quaternion and guide star position from header if engineering is
  unavailable (`#2230
  <https://github.com/spacetelescope/romancal/issues/2230>`_)
- Remove errant transposition and better define default FGS matrix (`#2236
  <https://github.com/spacetelescope/romancal/issues/2236>`_)
- Allow the engineering database api interface to be user-specified and allow
  usage of RSDP-specific authentication (`#2273
  <https://github.com/spacetelescope/romancal/issues/2273>`_)
- Refactor the orientation and engineering database code to make the public vs.
  private interface clear. (`#2314
  <https://github.com/spacetelescope/romancal/issues/2314>`_)


``ramp_fitting`` (WFI-Image, WFI-Prism, WFI-Grism)
--------------------------------------------------

- Update documentation to make the Likelihood Fitting algorithm the primary
  ramp fittting algorithm. Added new argument `rejections_threshold`. (`#2196
  <https://github.com/spacetelescope/romancal/issues/2196>`_)
- Fix pixmap_stepsize type from float to integer (`#2201
  <https://github.com/spacetelescope/romancal/issues/2201>`_)
- Move ``ols_cas22`` and ``likely`` from instance methods on ``RampFitStep`` to
  module-level functions to reduce the public API. (`#2303
  <https://github.com/spacetelescope/romancal/issues/2303>`_)


``assign_wcs`` (WFI-Image, WFI-Prism, WFI-Grism)
------------------------------------------------

- Consolidated ``assign_wcs`` step internals into a new ``assign_wcs.py``
  module;
  functions previously spread across ``assign_wcs_step``, ``pointing``, and
  ``utils`` are now in ``romancal.assign_wcs.assign_wcs``. ``wfi_distortion``,
  ``dva_corr_model``, and ``create_footprint`` have been made private
  (``_wfi_distortion``, ``_dva_corr_model``, ``_create_footprint``). (`#2308
  <https://github.com/spacetelescope/romancal/issues/2308>`_)


``flatfield`` (WFI-Image)
-------------------------

- Update exposure type so exclude WFI_SPECTRAL from the flat field correction
  (`#2202 <https://github.com/spacetelescope/romancal/issues/2202>`_)
- Remove the ``do_correction`` wrapper function and rename ``apply_flat_field``
  to ``_apply_flat_field`` to reduce the public API. (`#2303
  <https://github.com/spacetelescope/romancal/issues/2303>`_)
- Remove exposure-type gating from ``FlatFieldStep``; routing is now handled by
  ``ExposurePipeline``. (`#2327
  <https://github.com/spacetelescope/romancal/issues/2327>`_)


``photom`` (WFI-Image)
----------------------

- Rename ``photom_io`` and ``save_area_info`` to ``_photom_io`` and
  ``_save_area_info`` to reduce the public API. (`#2303
  <https://github.com/spacetelescope/romancal/issues/2303>`_)
- Remove exposure-type gating from ``PhotomStep``; routing is now handled by
  ``ExposurePipeline``. (`#2327
  <https://github.com/spacetelescope/romancal/issues/2327>`_)


``tweakreg`` (WFI-Image)
------------------------

- Change default fit geometry from `rshift` to `general`. (`#2260
  <https://github.com/spacetelescope/romancal/issues/2260>`_)
- Drop support for catfiles in TweakReg and remove use_custom_catalog spec
  parameter. (`#2269
  <https://github.com/spacetelescope/romancal/issues/2269>`_)
- Updated default value for the numbers of matched gaia sources to determine if
  a local detector solution is appropriate or not. (`#2302
  <https://github.com/spacetelescope/romancal/issues/2302>`_)
- Remove exposure-type gating from ``TweakRegStep``; models without a source
  catalog are skipped individually rather than skipping the whole association.
  (`#2327 <https://github.com/spacetelescope/romancal/issues/2327>`_)


``outlier_detection``
---------------------

- Remove exposure-type gating from ``OutlierDetectionStep``. (`#2327
  <https://github.com/spacetelescope/romancal/issues/2327>`_)


``source_catalog``
------------------

- Adds support for seed numbers within the source injection workflow. (`#2192
  <https://github.com/spacetelescope/romancal/issues/2192>`_)
- Changed PSF fitting region from (15, 15) to (5, 5) and removed PSF local
  background subtraction. (`#2281
  <https://github.com/spacetelescope/romancal/issues/2281>`_)
- Updated some romanisim includes to match changes in that package. (`#2289
  <https://github.com/spacetelescope/romancal/issues/2289>`_)
- Support pixel-convolved ePSF reference files. (`#2293
  <https://github.com/spacetelescope/romancal/issues/2293>`_)
- Loosen is_extended cut and fix enclosed energy fraction computation. (`#2317
  <https://github.com/spacetelescope/romancal/issues/2317>`_)
- Added check to ensure no entries with zero flux in the J-Band are used to
  create the source injection catalog. (`#2318
  <https://github.com/spacetelescope/romancal/issues/2318>`_)
- Fix PSF model selection to correctly identify L3 coadd vs. L2 image data
  models. (`#2321 <https://github.com/spacetelescope/romancal/issues/2321>`_)
- Source catalog DQ masking now excludes only pixels with DO_NOT_USE set,
  rather than any set DQ bit. (`#2325
  <https://github.com/spacetelescope/romancal/issues/2325>`_)


``multiband_catalog``
---------------------

- Added PSF-matched photometry for multiband catalogs. (`#2051
  <https://github.com/spacetelescope/romancal/issues/2051>`_)
- Updated psf_match_reference_filter metadata assignment to be uppercase and
  added a default value. (`#2247
  <https://github.com/spacetelescope/romancal/issues/2247>`_)
- Changed default ``kernel_fwhms`` from ``[2.0, 5.0]`` to ``[2.0]``. (`#2323
  <https://github.com/spacetelescope/romancal/issues/2323>`_)


General
-------

- ensure ``wcsobj.array_shape`` is populated by inverse of
  ``wcsobj.pixel_shape`` (`#2195
  <https://github.com/spacetelescope/romancal/issues/2195>`_)
- Add support for python 3.14. (`#2280
  <https://github.com/spacetelescope/romancal/issues/2280>`_)
- Remove ``NON_SCIENCE`` from the default ``good_bits``/``dqbits`` parameter in
  the resample, skymatch, and outlier_detection steps. (`#2315
  <https://github.com/spacetelescope/romancal/issues/2315>`_)
- Update the pixel timing pattern in ``frame_read_times`` to account for gaps
  in the science pixel times due to reading out the guide window. (`#2316
  <https://github.com/spacetelescope/romancal/issues/2316>`_)


Documentation
-------------

- improve documentation flow and add better explanations for external
  collaborators (`#2229
  <https://github.com/spacetelescope/romancal/issues/2229>`_)
- Add versioning page to docs describing public vs private API and romancal
  versioning scheme. (`#2322
  <https://github.com/spacetelescope/romancal/issues/2322>`_)


0.22.0 (2026-02-13)
===================

Breaking Changes
----------------

- Removed `romancal.skycell.SkyCell`; use `romancal.skycell.SkyCells` instead
  (`#2089 <https://github.com/spacetelescope/romancal/issues/2089>`_)
- Change ramp fitting to expect dictionaries as output from stcal routines as
  per stcal PR #496 (`#2142
  <https://github.com/spacetelescope/romancal/issues/2142>`_)


Associations
------------

- Implemented MultibandAssociation class to create multiband catalog
  association files. (`#2077
  <https://github.com/spacetelescope/romancal/issues/2077>`_)


``skycell``
-----------

- add function to query if a pixel coordinate belongs to the exclusive region
  of a skycell, for tesselation flagging (`#1964
  <https://github.com/spacetelescope/romancal/issues/1964>`_)
- vectorize skycell selection and operations with `SkyCells` object (`#2071
  <https://github.com/spacetelescope/romancal/issues/2071>`_)
- Deprecate `SkyCell` object in favor of the vectorized `SkyCells` object
  (`#2089 <https://github.com/spacetelescope/romancal/issues/2089>`_)


``dark_decay`` (WFI-Image, WFI-Prism, WFI-Grism)
------------------------------------------------

- Add new dark_decay step to correct for decaying signal in early resultants.
  (`#2169 <https://github.com/spacetelescope/romancal/issues/2169>`_)


``wfi18_transient`` (WFI-Image, WFI-Prism, WFI-Grism)
-----------------------------------------------------

- Add the new ``wfi18_transient`` step to the exposure level pipeline to
  correct an anomalous first read signal in detector WFI18. (`#2096
  <https://github.com/spacetelescope/romancal/issues/2096>`_)
- Remove a reference to metadata not available in the schema. (`#2150
  <https://github.com/spacetelescope/romancal/issues/2150>`_)


``linearity`` (WFI-Image, WFI-Prism, WFI-Grism)
-----------------------------------------------

- Add support for integral nonlinearity correction. (`#2157
  <https://github.com/spacetelescope/romancal/issues/2157>`_)


``dark_current`` (WFI-Image, WFI-Prism, WFI-Grism)
--------------------------------------------------

- Do not include systematic uncertainty in dark reference file in total
  uncertainty. (`#2131
  <https://github.com/spacetelescope/romancal/issues/2131>`_)


``orientation``
---------------

- Implement velocity aberration correction (`#2134
  <https://github.com/spacetelescope/romancal/issues/2134>`_)


``ramp_fitting`` (WFI-Image, WFI-Prism, WFI-Grism)
--------------------------------------------------

- Update L2 schema support for B21: update err dtype, add new chisq and dumo
  fields. (`#2131 <https://github.com/spacetelescope/romancal/issues/2131>`_)
- Change ramp fitting to expect dictionaries as output from stcal routines as
  per stcal PR #496 (`#2142
  <https://github.com/spacetelescope/romancal/issues/2142>`_)
- Include correct chi squared in ramp fitting outputs when using
  likelihood-based ramp fitting, include the correct difference between slopes
  computed using uniform and optimal weights. (`#2158
  <https://github.com/spacetelescope/romancal/issues/2158>`_)
- Initialize snowball detection parameters to use in the maximum likelyhood
  ramp fitting algorithm (`#2160
  <https://github.com/spacetelescope/romancal/issues/2160>`_)


``tweakreg`` (WFI-Image)
------------------------

- Use S3 HATS partitioned GAIA DR3 catalog (GAIADR3_S3) as default reference
  catalog. (`#2088 <https://github.com/spacetelescope/romancal/issues/2088>`_)
- Allow user to update the source catalog coordinates with the WCS corrections
  determined by TweakRegStep. (`#2153
  <https://github.com/spacetelescope/romancal/issues/2153>`_)


``outlier_detection``
---------------------

- Add parameters ``pixmap_stepsize`` and ``pixmap_order`` to the
  ``outlier_detection`` step to support faster pixel map computations. (`#2136
  <https://github.com/spacetelescope/romancal/issues/2136>`_)


``resample``
------------

- Add parameters ``pixmap_stepsize`` and ``pixmap_order`` to the ``resample``
  step to support faster pixel map computations. (`#2136
  <https://github.com/spacetelescope/romancal/issues/2136>`_)
- Added support for propagating DQ flags in resampling. DQ flags are propagated
  by bitwise OR of all input DQ flags that contribute to a given output pixel.
  (`#2173 <https://github.com/spacetelescope/romancal/issues/2173>`_)


``source_catalog``
------------------

- Generate catalog column descriptions from schemas. (`#2122
  <https://github.com/spacetelescope/romancal/issues/2122>`_)
- Add flagged_spatial_id to source_catalog. (`#2164
  <https://github.com/spacetelescope/romancal/issues/2164>`_)


General
-------

- Add ``update_version`` option to all Steps. When enabled the pipeline will
  attempt to update old files to make them compatibile with the current
  pipeline. (`#2128 <https://github.com/spacetelescope/romancal/issues/2128>`_)
- Added WFI parallel keyword value assignment to the old file migration block.
  (`#2143 <https://github.com/spacetelescope/romancal/issues/2143>`_)


Documentation
-------------

- add `romancal.skycell.skymap` module to docs (`#2097
  <https://github.com/spacetelescope/romancal/issues/2097>`_)
- Update docs removing mention of non-existent JumpStep, exit status 64 and
  deprecated stpipe logcfg. (`#2120
  <https://github.com/spacetelescope/romancal/issues/2120>`_)
- Update docs for sphinx 9. (`#2147
  <https://github.com/spacetelescope/romancal/issues/2147>`_)


0.21.0 (2025-11-14)
===================

General
-------

- Only consider specific loggers for log message handling (including those from
  this package, stcal, roman_datamodels, stpipe and tweakwcs). (`#1898
  <https://github.com/spacetelescope/romancal/issues/1898>`_)
- Update RCAL to support removal of internal tags. (`#1982
  <https://github.com/spacetelescope/romancal/issues/1982>`_)
- Remove remaining tagged node usage. (`#2001
  <https://github.com/spacetelescope/romancal/issues/2001>`_)
- Add upper pin to  python version. 3.14 and above are not yet supported by
  required dependencies. (`#2030
  <https://github.com/spacetelescope/romancal/issues/2030>`_)
- Update required versions of dependencies. Remove unused tweakwcs dependency.
  (`#2039 <https://github.com/spacetelescope/romancal/issues/2039>`_)


``stpipe``
----------

- Log messages from "py.warnings" logger to log ``warnings.warn`` messages.
  (`#1975 <https://github.com/spacetelescope/romancal/issues/1975>`_)


Associations
------------

- Allow grouping by visit, pass, and full, and add data release ID to the
  metadata of the asn file. The CLI was updated accordingly, replacing the
  --release-product argument with --data-release-id (`#2014
  <https://github.com/spacetelescope/romancal/issues/2014>`_)


Scripts
-------

- Removed unused ``patch_name_to_skycell_name`` script. (`#1957
  <https://github.com/spacetelescope/romancal/issues/1957>`_)


``exposure_pipeline``
---------------------

- Remove ``save_l1_wcs`` parameter. WfiWCS files will be produced when
  ``save_results`` is enabled and tweakreg is not skipped. (`#1959
  <https://github.com/spacetelescope/romancal/issues/1959>`_)
- Make WfiWcs files even when tweakreg is skipped.  Add associated test.
  (`#2015 <https://github.com/spacetelescope/romancal/issues/2015>`_)


``dq_init`` (WFI-Image, WFI-Prism, WFI-Grism)
---------------------------------------------

- Add reference_read and reference_amp33 to data and amp33 in ramp construction
  from raw images. (`#2018
  <https://github.com/spacetelescope/romancal/issues/2018>`_)


``orientation``
---------------

- Add providing default orientation information to the api (`#2029
  <https://github.com/spacetelescope/romancal/issues/2029>`_)


``ramp_fitting`` (WFI-Image, WFI-Prism, WFI-Grism)
--------------------------------------------------

- Downstream fix for changes in ``roman_datamodels`` which prevent the deletion
  of
  the ``_read_tag`` attribute on tagged nodes. This changes that to be a
  ``None`` value,
  which results in the same behavior as before. (`#1852
  <https://github.com/spacetelescope/romancal/issues/1852>`_)


``tweakreg`` (WFI-Image)
------------------------

- Prevent TweakRegStep from crashing when source catalog is missing required
  columns. (`#1915 <https://github.com/spacetelescope/romancal/issues/1915>`_)
- Remove ``save_l1_wcs`` parameter. Production of WfiWCS files is now
  controlled by ``save_results``. (`#1959
  <https://github.com/spacetelescope/romancal/issues/1959>`_)
- Turn ``TweakregError`` errors from relative and absolute alignments into a
  warnings. (`#2052 <https://github.com/spacetelescope/romancal/issues/2052>`_)


``resample``
------------

- Add inverse sky variance ('ivm-sky') option for weight map in resample.
  (`#1691 <https://github.com/spacetelescope/romancal/issues/1691>`_)
- Switch to using a schema to determine the tables to be built when creating
  ``individual_image_meta`` tables. (`#1981
  <https://github.com/spacetelescope/romancal/issues/1981>`_)


``source_catalog``
------------------

- Added simple source injection method with tests. (`#1892
  <https://github.com/spacetelescope/romancal/issues/1892>`_)
- Update source catalog tables to use the `ee_fraction`` values from the
  ``apcorr_ref``
  reference file, using it for the ``is_extended`` flag decision. Also, the
  ``ee_fraction``
  values for each of the aperture radii are now stored in the table metadata.
  (`#1911 <https://github.com/spacetelescope/romancal/issues/1911>`_)
- Added ``make_cosmoslike_catalog`` method to generate cosmos galaxies and
  point sources for source injection. (`#1978
  <https://github.com/spacetelescope/romancal/issues/1978>`_)
- Propogate L2/L3 image metadata into L4 catalogs. (`#1992
  <https://github.com/spacetelescope/romancal/issues/1992>`_)
- Added capability to create grids for source injection. (`#2021
  <https://github.com/spacetelescope/romancal/issues/2021>`_)
- Account for jitter in PSF construction. (`#2023
  <https://github.com/spacetelescope/romancal/issues/2023>`_)
- Incorporates source injection into the MultibandSourceCatalog step. (`#2036
  <https://github.com/spacetelescope/romancal/issues/2036>`_)
- Add routines for performing PSF-matching, to be used in PSF-matched flux
  measuremnt. (`#2038
  <https://github.com/spacetelescope/romancal/issues/2038>`_)
- Added matching of injected sources, unit testing, and a regression testing.
  (`#2054 <https://github.com/spacetelescope/romancal/issues/2054>`_)
- Update psf_gof to use reduced chi2 calculation. (`#2061
  <https://github.com/spacetelescope/romancal/issues/2061>`_)
- Update Kron aperture photometry to mask pixels assigned to neighboring
  sources. (`#2062 <https://github.com/spacetelescope/romancal/issues/2062>`_)
- Fix bug where injected source x & y do not match the corresponding ra & dec.
  (`#2063 <https://github.com/spacetelescope/romancal/issues/2063>`_)


0.20.0 (2025-08-14)
===================

General
-------

- Replace uses of ``roman_datamodels.maker_utils`` with
  ``DataModel.create_fake_data``. (`#1760
  <https://github.com/spacetelescope/romancal/issues/1760>`_)
- Move the location of cal_logs setting for MosaicModel (`#1799
  <https://github.com/spacetelescope/romancal/issues/1799>`_)


Documentation
-------------

- Remove description of non-working step-specific log configuration. (`#1805
  <https://github.com/spacetelescope/romancal/issues/1805>`_)


``stpipe``
----------

- Remove uses of soon to be deprecated ``Step.log``. (`#1883
  <https://github.com/spacetelescope/romancal/issues/1883>`_)


Scripts
-------

- remove `typer` dependency from `roman_static_preview` script (use builtin
  `argparse` instead), and reorder CLI arguments (see docs) (`#1788
  <https://github.com/spacetelescope/romancal/issues/1788>`_)
- bump required ``stpreview`` version to ``0.6.0``, which includes breaking CLI
  changes (see `release notes
  <https://github.com/spacetelescope/stpreview/releases/tag/0.6.0>`_ for
  details) (`#1789 <https://github.com/spacetelescope/romancal/issues/1789>`_)
- add roman_set_velocity_aberration script (`#1891
  <https://github.com/spacetelescope/romancal/issues/1891>`_)


``mosaic_pipeline``
-------------------

- Updated source_catalog class alias in the mosaic pipeline. (`#1776
  <https://github.com/spacetelescope/romancal/issues/1776>`_)


``skycell``
-----------

- create extra vertices along the edges of the image footprint to account for
  image distortion (`#1772
  <https://github.com/spacetelescope/romancal/issues/1772>`_)
- Use new "skycells" reference file, with new names. (`#1861
  <https://github.com/spacetelescope/romancal/issues/1861>`_)


``dark_current`` (WFI-Image, WFI-Prism, WFI-Grism)
--------------------------------------------------

- Refactor dark current subtraction to match RTB algorithm (`#1829
  <https://github.com/spacetelescope/romancal/issues/1829>`_)
- Remove dark.data from tests and dark current step. (`#1897
  <https://github.com/spacetelescope/romancal/issues/1897>`_)


``orientation``
---------------

- Initial implementation of Roman orientation modules (`#1816
  <https://github.com/spacetelescope/romancal/issues/1816>`_)
- Fix missing/mistaken meta assignments (`#1874
  <https://github.com/spacetelescope/romancal/issues/1874>`_)


``ramp_fitting`` (WFI-Image, WFI-Prism, WFI-Grism)
--------------------------------------------------

- Use ``ImageModel.create_minimal`` to create output model. (`#1785
  <https://github.com/spacetelescope/romancal/issues/1785>`_)
- Add likelihood fitting as an option in the ramp fitting step (`#1812
  <https://github.com/spacetelescope/romancal/issues/1812>`_)


``assign_wcs`` (WFI-Image, WFI-Prism, WFI-Grism)
------------------------------------------------

- remove unused function ``wcs_from_footprints`` (`#1764
  <https://github.com/spacetelescope/romancal/issues/1764>`_)
- replace usages of `romancal.assign_wcs.utils.wcs_bbox_from_shape` with
  `stcal.alignment.util.wcs_bbox_from_shape` (`#1797
  <https://github.com/spacetelescope/romancal/issues/1797>`_)


``flatfield`` (WFI-Image)
-------------------------

- Make var_flat optional. (`#1438
  <https://github.com/spacetelescope/romancal/issues/1438>`_)


``tweakreg`` (WFI-Image)
------------------------

- Remove the dead module ``tweakreg.astrometric_utils`` from the docs and the
  tweakreg step.
  Remove some related dead code in the ``assign_wcs.utils`` module. (`#1835
  <https://github.com/spacetelescope/romancal/issues/1835>`_)
- Add parameter vo_timeout (`#1884
  <https://github.com/spacetelescope/romancal/issues/1884>`_)


``resample``
------------

- Use ``gwcs.FITSImagingWCSTransform`` in the WCS of Level3 files. (`#1807
  <https://github.com/spacetelescope/romancal/issues/1807>`_)
- Corrected the units for the ResampleStep pixel_scale parameter in the
  documentation. (`#1828
  <https://github.com/spacetelescope/romancal/issues/1828>`_)
- Update for new level 3 metadata structure. (`#1838
  <https://github.com/spacetelescope/romancal/issues/1838>`_)
- Improve orientation accuracy by increasing separation between points used for
  computing PA. (`#1843
  <https://github.com/spacetelescope/romancal/issues/1843>`_)
- Fixed the pixel_scale input units to be in arcseconds. (`#1853
  <https://github.com/spacetelescope/romancal/issues/1853>`_)


``source_catalog``
------------------

- Update the source catalog step to handle the case where there are no
  valid pixels in the input data. (`#1767
  <https://github.com/spacetelescope/romancal/issues/1767>`_)
- Enable using schemas to constrain the columns in source catalog tables.
  (`#1787 <https://github.com/spacetelescope/romancal/issues/1787>`_)
- Create an L3-appropriate PSF based on calculated L2 PSF (`#1800
  <https://github.com/spacetelescope/romancal/issues/1800>`_)
- Use CRDS ePSFs rather than generating them from STPSF. (`#1814
  <https://github.com/spacetelescope/romancal/issues/1814>`_)
- Retrieval of ePSF reference file is skipped if fit_psf is set to False.
  (`#1823 <https://github.com/spacetelescope/romancal/issues/1823>`_)
- Update for new level 3 metadata structure. (`#1838
  <https://github.com/spacetelescope/romancal/issues/1838>`_)
- Add the DMS identifier for the astrometry and ePSF tests as well as updating
  the tests (`#1862 <https://github.com/spacetelescope/romancal/issues/1862>`_)


``multiband_catalog``
---------------------

- Update the multiband catalog step to handle the cases where there are no
  valid pixels in the input data or there are no detections found. (`#1822
  <https://github.com/spacetelescope/romancal/issues/1822>`_)
- Update for new level 3 metadata structure. (`#1838
  <https://github.com/spacetelescope/romancal/issues/1838>`_)


0.19.0 (2025-05-14)
===================

General
-------

- Replace WebbPSF package with STPSF (`#1635
  <https://github.com/spacetelescope/romancal/issues/1635>`_)
- test with latest supported Python version (`#1640
  <https://github.com/spacetelescope/romancal/issues/1640>`_)
- Add resource tracking fixtures for regression tests. (`#1664
  <https://github.com/spacetelescope/romancal/issues/1664>`_)
- Remove meta.group_id and meta.exptype assignments in ModelLibrary. (`#1670
  <https://github.com/spacetelescope/romancal/issues/1670>`_)
- Updates for L1/L2 metadata. (`#1698
  <https://github.com/spacetelescope/romancal/issues/1698>`_)
- Replace root logger usage with module specific loggers. (`#1723
  <https://github.com/spacetelescope/romancal/issues/1723>`_)
- Bump the minimum required version of asdf to 4.1.0 and asdf-astropy to 0.6.0.
  (`#1749 <https://github.com/spacetelescope/romancal/issues/1749>`_)


Documentation
-------------

- Update HLP products for B17 (`#1652
  <https://github.com/spacetelescope/romancal/issues/1652>`_)


Associations
------------

- Adds the programs mk_patchlist and mk_skycellasn to generate level 3
  associations based on skycells in two steps. (`#1657
  <https://github.com/spacetelescope/romancal/issues/1657>`_)
- Update level 3 asn names & add naming utility (`#1753
  <https://github.com/spacetelescope/romancal/issues/1753>`_)


Scripts
-------

- Remove verify_install_requires script which was only for testing and not to
  be packaged. (`#1726
  <https://github.com/spacetelescope/romancal/issues/1726>`_)


``exposure_pipeline``
---------------------

- Write the WfiWcs models after ELP run (`#1680
  <https://github.com/spacetelescope/romancal/issues/1680>`_)


``mosaic_pipeline``
-------------------

- Add ``resample_on_skycell`` option to spec. (`#1642
  <https://github.com/spacetelescope/romancal/issues/1642>`_)


``skycell``
-----------

- match skycells in skymap reference file (`patch_match` -> `skycell.match`)
  (`#1694 <https://github.com/spacetelescope/romancal/issues/1694>`_)


``ramp_fitting`` (WFI-Image, WFI-Prism, WFI-Grism)
--------------------------------------------------

- Remove maker_utils usage. (`#1678
  <https://github.com/spacetelescope/romancal/issues/1678>`_)


``assign_wcs`` (WFI-Image, WFI-Prism, WFI-Grism)
------------------------------------------------

- Remove half pixel offset of s_region. (`#1646
  <https://github.com/spacetelescope/romancal/issues/1646>`_)


``flux``
--------

- Reduce memory usage by computing inplace. (`#1661
  <https://github.com/spacetelescope/romancal/issues/1661>`_)


``tweakreg`` (WFI-Image)
------------------------

- Update create_astrometric_catalog to support ModelLibrary. (`#1646
  <https://github.com/spacetelescope/romancal/issues/1646>`_)


``skymatch``
------------

- Update romancal to use the skymatch code from stcal, instead of having its
  own copy. (`#1465 <https://github.com/spacetelescope/romancal/issues/1465>`_)
- Remove maker_util usage. (`#1678
  <https://github.com/spacetelescope/romancal/issues/1678>`_)


``outlier_detection``
---------------------

- Use skycell wcs from association (if available). Add ``resample_on_skycell``
  option to spec. (`#1642
  <https://github.com/spacetelescope/romancal/issues/1642>`_)
- Change default fillval to nan. (`#1644
  <https://github.com/spacetelescope/romancal/issues/1644>`_)
- Save intermediate products as asdf files with data and wcs keys. (`#1715
  <https://github.com/spacetelescope/romancal/issues/1715>`_)


``resample``
------------

- Use resample code from stcal (`#1634
  <https://github.com/spacetelescope/romancal/issues/1634>`_)
- Use skycell wcs from association (if available). Add ``resample_on_skycell``
  option to spec. (`#1642
  <https://github.com/spacetelescope/romancal/issues/1642>`_)
- Change default fillval to nan. (`#1644
  <https://github.com/spacetelescope/romancal/issues/1644>`_)
- Compute combined wcs from input wcs footprints. (`#1646
  <https://github.com/spacetelescope/romancal/issues/1646>`_)
- Improve runtime by using ``add_model_hook`` from stcal resample. (`#1663
  <https://github.com/spacetelescope/romancal/issues/1663>`_)
- Allow resample to run on files with ``None`` and missing values in metadata.
  (`#1688 <https://github.com/spacetelescope/romancal/issues/1688>`_)


``source_catalog``
------------------

- Changed the flux units in the source catalog from uJy to nJy. (`#1671
  <https://github.com/spacetelescope/romancal/issues/1671>`_)
- Remove use of maker_utils within SourceCatalogStep. (`#1675
  <https://github.com/spacetelescope/romancal/issues/1675>`_)
- Updated column names in source catalog. (`#1686
  <https://github.com/spacetelescope/romancal/issues/1686>`_)
- The source catalogs are now saved in parquet format. (`#1690
  <https://github.com/spacetelescope/romancal/issues/1690>`_)
- Added many new columns to the source catalog. (`#1700
  <https://github.com/spacetelescope/romancal/issues/1700>`_)
- Local background is no longer subtracted from aperture fluxes. (`#1701
  <https://github.com/spacetelescope/romancal/issues/1701>`_)
- Updated column units and added placeholder columns. (`#1731
  <https://github.com/spacetelescope/romancal/issues/1731>`_)
- Update the source catalog documentation. (`#1738
  <https://github.com/spacetelescope/romancal/issues/1738>`_)
- Fix meta.filename in source catalog parquet files. (`#1757
  <https://github.com/spacetelescope/romancal/issues/1757>`_)


``multiband_catalog``
---------------------

- Remove maker_utils usage. (`#1678
  <https://github.com/spacetelescope/romancal/issues/1678>`_)


0.18.0 (2025-02-14)
===================

General
-------

- Remove units from reference file datamodels. (`#1474
  <https://github.com/spacetelescope/romancal/issues/1474>`_)
- remove ``okify_regtests`` script (move to ``ci_watson``) (`#1513
  <https://github.com/spacetelescope/romancal/issues/1513>`_)
- Perform bounding box assignment inline with the ordering that GWCS prefers.
  (`#1527 <https://github.com/spacetelescope/romancal/issues/1527>`_)
- Update romancal to use proper APE 14 API for GWCS interactions. (`#1528
  <https://github.com/spacetelescope/romancal/issues/1528>`_)
- Remove the jump code for the deprecated jump detection for even ramps and
  update the documentation (`#1534
  <https://github.com/spacetelescope/romancal/issues/1534>`_)
- Bump min Python version to 3.11 per SPEC 0. (`#1543
  <https://github.com/spacetelescope/romancal/issues/1543>`_)


Documentation
-------------

- Mention possible need to provide package name to strun when using aliases.
  (`#1476 <https://github.com/spacetelescope/romancal/issues/1476>`_)
- Remove assignment validation example from docs. (`#1504
  <https://github.com/spacetelescope/romancal/issues/1504>`_)


``stpipe``
----------

- Remove Step.__call__ usage (which will be deprecated in stpipe). (`#1499
  <https://github.com/spacetelescope/romancal/issues/1499>`_)


Associations
------------

- Switch association scripts from using ``Main`` class to ``_cli`` function to
  fix return code. (`#1538
  <https://github.com/spacetelescope/romancal/issues/1538>`_)
- This adds additional info to the asn header keyword skycell_wcs_info and
  updates the mosaic pipeline to use
  that information to construct the skycell data from the input exposures.
  (`#1583 <https://github.com/spacetelescope/romancal/issues/1583>`_)
- Fix bug where skycell_wcs_info was double json encoded (`#1592
  <https://github.com/spacetelescope/romancal/issues/1592>`_)


Scripts
-------

- Remove install of missing scripts "schema_editor" and "schemadoc". (`#1538
  <https://github.com/spacetelescope/romancal/issues/1538>`_)
- allow `MosaicModel` in `roman_static_preview` (`#1613
  <https://github.com/spacetelescope/romancal/issues/1613>`_)


``exposure_pipeline``
---------------------

- Fix exposure pipeline handling of all saturated inputs. (`#1525
  <https://github.com/spacetelescope/romancal/issues/1525>`_)
- Update exposure pipeline to use ModelLibrary. (`#1525
  <https://github.com/spacetelescope/romancal/issues/1525>`_)
- Fix description of arguments in docs and add description of fully saturated
  input processing. (`#1593
  <https://github.com/spacetelescope/romancal/issues/1593>`_)


``mosaic_pipeline``
-------------------

- Change the default suffix for mosaic products from _i2d to _coadd (`#1542
  <https://github.com/spacetelescope/romancal/issues/1542>`_)
- Convert calls to ``exit(0)`` within the pipeline into exceptions. (`#1545
  <https://github.com/spacetelescope/romancal/issues/1545>`_)
- Roundtrip L3 wcsinfo especially when skycell specifications are used (`#1585
  <https://github.com/spacetelescope/romancal/issues/1585>`_)


``dq_init`` (WFI-Image, WFI-Prism, WFI-Grism)
---------------------------------------------

- Invoke converter from_tvac_raw to enable processing of TVAC/FPS data (`#1596
  <https://github.com/spacetelescope/romancal/issues/1596>`_)


``saturation`` (WFI-Image, WFI-Prism, WFI-Grism)
------------------------------------------------

- Loosen saturation unit test to allow DO_NOT_USE (`#1571
  <https://github.com/spacetelescope/romancal/issues/1571>`_)
- Add saturation step docs to package index. (`#1593
  <https://github.com/spacetelescope/romancal/issues/1593>`_)


``assign_wcs`` (WFI-Image, WFI-Prism, WFI-Grism)
------------------------------------------------

- Apply velocity aberration correction to the WFI WCS (`#1354
  <https://github.com/spacetelescope/romancal/issues/1354>`_)
- `#1612 <https://github.com/spacetelescope/romancal/issues/1612>`_


``source_detection`` (WFI-Image)
--------------------------------

- Remove SourceDetectionStep (use SourceCatalogStep). (`#1533
  <https://github.com/spacetelescope/romancal/issues/1533>`_)


``tweakreg`` (WFI-Image)
------------------------

- Use PSF astrometry in tweakreg & fix regression test. (`#1578
  <https://github.com/spacetelescope/romancal/issues/1578>`_)


``resample``
------------

- Remove unused arguments from step specification. (`#1593
  <https://github.com/spacetelescope/romancal/issues/1593>`_)


``source_catalog``
------------------

- Use meta.source_catalog and meta.cal_step.source_catalog in source_catalog
  step. (`#1533 <https://github.com/spacetelescope/romancal/issues/1533>`_)
- Create a common mask array for both segmentation and PSF photometry. (`#1574
  <https://github.com/spacetelescope/romancal/issues/1574>`_)
- Add new forced source catalog mode. (`#1611
  <https://github.com/spacetelescope/romancal/issues/1611>`_)


0.17.0 (2024-11-15)
===================

General
-------

- Update source catalog file with the tweaked coordinates. (`#1373
  <https://github.com/spacetelescope/romancal/issues/1373>`_)
- move DMS requirement <-> test correlations from ``@metrics_logger()``
  decorators to ``romancal/tests/dms_requirement_tests.json`` (`#1399
  <https://github.com/spacetelescope/romancal/issues/1399>`_)
- Break up long regression tests to avoid needing to okify results twice.
  (`#1426 <https://github.com/spacetelescope/romancal/issues/1426>`_)
- Removed now unused lib.dms. (`#1433
  <https://github.com/spacetelescope/romancal/issues/1433>`_)
- Remove units from romancal. (`#1445
  <https://github.com/spacetelescope/romancal/issues/1445>`_)
- Have pytest clean up some files when it finishes running tests. (`#1446
  <https://github.com/spacetelescope/romancal/issues/1446>`_)
- Fix remaining numpy 2 issues and unpin numpy to allow numpy 2 usage. (`#1447
  <https://github.com/spacetelescope/romancal/issues/1447>`_)
- Give regtest okify results unique subdirectories. (`#1456
  <https://github.com/spacetelescope/romancal/issues/1456>`_)
- Updates to support L1/L2 schema changes. (`#1473
  <https://github.com/spacetelescope/romancal/issues/1473>`_)
- Use stcal to compute s_region keyword. (`#1493
  <https://github.com/spacetelescope/romancal/issues/1493>`_)


Documentation
-------------

- handle changelog entries with ``towncrier`` (`#1375
  <https://github.com/spacetelescope/romancal/issues/1375>`_)
- Update docs to not include default fake values. (`#1419
  <https://github.com/spacetelescope/romancal/issues/1419>`_)


``stpipe``
----------

- Add class_alias for all steps. (`#1509
  <https://github.com/spacetelescope/romancal/issues/1509>`_)


Associations
------------

- add target to asn_from_list command (`#1411
  <https://github.com/spacetelescope/romancal/issues/1411>`_)
- Added code to take an input list of calibrated WFI exposures and creates
  associations based on the
  skycells that they overlap (`#1437
  <https://github.com/spacetelescope/romancal/issues/1437>`_)
- Update skycell_asn docs and add skycell_asn as a script at install time
  (`#1471 <https://github.com/spacetelescope/romancal/issues/1471>`_)
- Updates to the file naming for the products and inputs and adds the
  orientation to the wcs keywords in the asn header (`#1505
  <https://github.com/spacetelescope/romancal/issues/1505>`_)


``mosaic_pipeline``
-------------------

- Allow asn product name to be the output product (`#1394
  <https://github.com/spacetelescope/romancal/issues/1394>`_)


``ramp_fitting`` (WFI-Image, WFI-Prism, WFI-Grism)
--------------------------------------------------

- Drop support for ``ols`` ramp fitting. (`#1398
  <https://github.com/spacetelescope/romancal/issues/1398>`_)


``source_detection`` (WFI-Image)
--------------------------------

- Don't restart loggers during create_gridded_psf_model. (`#1503
  <https://github.com/spacetelescope/romancal/issues/1503>`_)


``tweakreg`` (WFI-Image)
------------------------

- Group by obs_id (`#1448
  <https://github.com/spacetelescope/romancal/issues/1448>`_)
- Updates s_region after running TweakRegStep successfully. (`#1484
  <https://github.com/spacetelescope/romancal/issues/1484>`_)


``outlier_detection``
---------------------

- Update input handling to raise an exception on an invalid input instead of
  issuing a warning and skipping the step. (`#1357
  <https://github.com/spacetelescope/romancal/issues/1357>`_)
- Remove unused arguments to outlier detection. (`#1357
  <https://github.com/spacetelescope/romancal/issues/1357>`_)
- Use stcal common code in outlier detection. (`#1357
  <https://github.com/spacetelescope/romancal/issues/1357>`_)
- Fix bug where on_disk=True could fail due to Quantities not implementing
  tofile. (`#1436 <https://github.com/spacetelescope/romancal/issues/1436>`_)
- Group by obs_id (`#1448
  <https://github.com/spacetelescope/romancal/issues/1448>`_)


``resample``
------------

- Fixed an incompatibility with ``numpy 2.0`` in
  ``resample.resample_utils.build_mask()``. Switched code in
  ``build_driz_weight()`` to use ``astropy`` equivalent of ``build_mask()``.
  Deprecated ``resample.resample_utils.build_mask()``. (`#1383
  <https://github.com/spacetelescope/romancal/issues/1383>`_)
- Group by obs_id (`#1448
  <https://github.com/spacetelescope/romancal/issues/1448>`_)
- Update resample to populate location_name attribute and tests to check for it
  (`#1498 <https://github.com/spacetelescope/romancal/issues/1498>`_)


``source_catalog``
------------------

- The data and err array of the input datamodel to the source_catalog step
  are now copied so that they are left completely unchanged by the step.
  (`#1457 <https://github.com/spacetelescope/romancal/issues/1457>`_)
- Restored flux units in source catalog table. (`#1512
  <https://github.com/spacetelescope/romancal/issues/1512>`_)


``multiband_catalog``
---------------------

- Added a pipeline step to create a multiband catalog from L3 images. (`#1485
  <https://github.com/spacetelescope/romancal/issues/1485>`_)


0.16.3 (2024-08-29)
===================

mosaic_pipeline
---------------

- Only load patch table when needed. [#1367]

source_catalog
--------------

- Populate segmentation image metadata. [#1391]

resample
--------

- Use association product name for output meta.filename by default [#1391]

0.16.2 (2024-08-23)
===================

pipeline
--------

- Added ``suffix`` to the spec of ExposurePipeline with a
  default value of ``cal``. Removed explicit setting of ``suffix``
  so that it can be passed as an argument to ``strun``. [#1378]

0.16.1 (2024-08-13)
===================

- update ``stpipe`` to use ``ModelLibrary`` [#1364]
- update ``stcal`` to use outlier detection [#1364]

0.16.0 (2024-08-13)
===================

Documentation
-------------

- Update RTD to include mosaic data (i2d) description [#1262]

general
-------
- Add regression test for DMS400 and additional tests for ``SkyMatchStep``. [#1358]

- Add regression test for DMS373, mosaic pipeline [#1348]

- Update the exposure pipeline to accept a roman datamodel as input [#1296]

- Update okify script to use GA directory structure [#1282]

- pin numpy to <2 [#1275]

- refactor exposure level pipeline to use asn's and ModelContainer [#1271]

- Add catalog source step to the mosaic pipeline [#1266]

- Rename highlevelpipeline to mosaic pipeline [#1249]

- Replace ``SourceDetectionStep`` with ``SourceCatalogStep`` in ELP. [#1276]

- replace usages of ``copy_arrays`` with ``memmap`` [#1316]

- Replace ModelContainer with ModelLibrary [#1241]

- Updated sky background usage in code and tests to use maker utilities. [#1351]

- Refactor general step input handling to avoid early closing of
  input files to allow using more lazy loading [#1342]



source_catalog
--------------
- Add PSF photometry capability. [#1243]

dq_init
-------
-  Refactor DQInitStep to use the RampModel method of creating ramps. [#1258]

outlier_detection
-----------------

- Set ``single=True`` to use ``many_to_many`` when creating median image. [#1260]

stpipe
------

- Add ``ModelContainer`` support to ``Step._datamodels_open`` to allow
  loading ``pars-*`` files from CRDS. [#1270]


tweakreg
--------
- Integration with ``SourceCatalogStep``: allow usage of results from ``SourceCatalogStep``. [#1276]

resample
--------

- Fix incorrect number of starting planes for context image. [#1355]

mosaic_pipeline
---------------

- Fix construction of skycell WCS.  [#1297]

tweakreg
--------
- Remove unnecessary global variable ALIGN_TO_ABS_REFCAT. [#1314]

- Update default absolute separation for tweakreg.  [#1352]

skymatch
--------
- Populate valid metadata even when then are no overlapping images to
  match [#1360]


0.15.1 (2024-05-15)
===================

- updated `rad` and `roman_datamodels` to `0.20.0`

0.15.0 (2024-05-08)
===================

skymatch
--------
- Update step to always return a ``ModelContainer``. [#1208]

- Fix bug that prevented ``meta.background.subtracted`` from being set with the proper datatype. [#1233]

patch_match
-----------

- Code to determine which patches overlap a given image. [#1161]
- Plotting utility to show image spatial relationship to matched patches and
  candidate patches. [#1204]

tweakreg
--------

- Allow single open Roman datamodels to be used as input to be consistent with expected behavior in ELP. [#1089]

- Update tweakreg regression tests to test astrometric
  performance. Use "clip_accum" for better robustness.  [#1185]

general
-------

- Initial resample to a skycell in the hlp [#1214]

- Add preview files to HLP tests [#1199]

- Allow ``ModelContainer`` to work properly with context manager. [#1147]

- Update the ``dqflags`` to use the ones stored in
  ``roman_datamodels`` [#1099]
- Add script for creating regtest files; consolidate files used for
  some tests. [#1084]

- Update the high level pipeline to use updates in Outlier_detection and tweakreg [#1143]

documentation
-------------

- Fixed datamodels documentation to use correct API. [#1112]

- Improve PSF fitting configuration, background subtraction, grid
  point selection. [#1125]

dq_init
-------

- Copy reference pixels during ``dq_init`` to avoid larger files in later
  processing steps [#1121]

- Allow ``dq_init`` to pass through keys not defined in ``RampModel``
  schema [#1151]

flux
----

- Set flux step status for each input. [#1160]

stpipe
------

- Update ``meta.calibration_software_version`` for results of ``Step`` runs to
  record the version of romancal used to produce the result. [#1194]

- Update ``stpipe.core.finalize_results`` to record the CRDS information
  only if a step uses reference files. [#1201]

- Populate logs for L3 files in addition to L2 files [#1207]

resample
--------

- Update location of ``basic`` attributes. [#1131]

- Allow user to provide DQ flags to use/exclude when creating resampling mask. [#1166]

- Updated Level 3 ``cal_step`` attribute creation. [#1165]

- Fix bug that prevented properly update of the resampled output weight and context arrays. [#1181]

- Update Level 3 output ``basic`` attribute. [#1188]

- Populate the Level 3 wcsinfo [#1182]

- Make rotation matrix 2d for schema validation [#1205]

- Include logs of individual L2 products [#1207]

- Resample members should use actual file names from association file [#1209]

- Populate the l3 product individual_image_meta block [#1216]

outlier_detection
-----------------

- Allow `ModelContainer` as input. [#1092]

- Update location of ``basic`` attributes. [#1131]

- Set ``single=False`` in the call to resample to properly create a median image. [#1146]

ramp_fitting
------------

- Changed image units from e/s to DN/s (and added support for MJy/sr). Added gain reduction to convert to these units. [#1128]

flux
----

- Create FluxStep to apply the flux correction to Level 2 data. [#1120]

source_detection
----------------

- Make PSF fitting the default. [#1185]

source_catalog
--------------

- Added Source Catalog Step. [#1102]

0.14.0 (2024-02-12)
===================

general
-------

- Updated the ``compare_asdf`` diff reports to include descriptive information
  about what is being compared. [#1044]

dq_init
-------

- Add the ability to copy resultantdq from a SDF science raw model to the new rampmodel created by dq_init [#1085]

outlier_detection
-----------------

- Add outlier detection step documentation. [#1042]
- Add outlier detection unit tests. [#1058]
- Add additional documentation of the scale and snr parameters. [#1058]
- Updated information for the ``scale`` and ``snr`` parameters in the ``outlier_detection`` step docs. [#1062]

jump detection
--------------

- Added uneven ramp-jump detection docs. [#1035]

documentation
-------------

- Remove ``sphinx-asdf`` requirement, fix issue where menu does not scroll. [#1063]

- Update jump step docs [#1035]

- added user documentation for ``roman_static_preview`` script [#1046]

ramp_fitting
------------

- Add default WCS when constructing image model from ramp model [#1072]

- Account for Poisson noise from dark current when fitting ramps. [#1088]

resample
--------

- Update resample step to handle the L3 meta data [#1057]

general
-------

- Update elp steps to check for CRDS not returning a reference file [#1055]

- Fix bug where ``compare_asdf`` failed to detect ``DataModel`` type differences. [#1066]

0.13.0 (2023-11-28)
===================

outlier_detection
-----------------

- Implemented ``outlier-detection step``. [#981]

associations
------------

- Add FOV associations to the  code  [#931]

dark
----

- Removed ``err`` array from dark current tests. [#938]

general
-------

- Update elp pipeline code to capture a list from tweakreg [#985]

- Add code to run the steps needed for the high level processing (roman_hlp) [#980]

- Update pipeline code to correct cal_step and suffixes [#971]

- Update pipeline code to run through tweakreg with single files and associations [#960]

- Update regression tests with new data and update ramp fitting tests to use ols_cas22 [#911]

- Fix bug with ``ModelContainer.get_crds_parameters`` being a property not a method [#846]

- Fix random seed bug in PSF fitting methods [#862]

- Fix regression tests for PSF fitting methods [#872]

- Fix regression test ``compare_asdf`` function replacing use of
  ``asdf.commands.diff`` with ``deepdiff`` and add ``deepdiff`` as
  a test dependency [#868]

- Add ``astropy.table.Table`` support to ``compare_asdf`` [#915]

- Use tolerance for more comparisons in ``compare_asdf`` [#917]

- Use array comparison options (including ``nan`` equality) when
  comparing ``WCS`` objects during ``compare_asdf`` [#941]

- Fix dynamic importing issue with the ``ddtrace`` package. [#1024]

ramp_fitting
------------

- Inititial implementation of the Uneven Ramp fitting [#779]

- Fix opening mode for references to be read-only [#854]

- Make uneven ramp fitting the default [#877]

- Update Ramp fitting code to support the ``stcal`` changes to the ramp fitting
  interface which were necessary to support jump detection on uneven ramps [#933]

- Add uneven ramp fitting documentation [#944]

- Enable jump detection within the Cas22 ramp fitting be default, and add
  regression tests for it. [#991]

- Implement next round of SOC verification tests for uneven ramps [#970]

refpix
------

- Update cal_step, add suffix and add to the exposure pipeline [#890]

- Enable apodized FFT interpolation by default. [#1017]

resample
--------

- Implement resampling step. [#787]

- Use resampled exposure time images to compute image exposure times.  [#959]

scripts
-------

- added ``roman_static_preview`` script to generate static previews of ASDF images [#953]

- fixed ``asn_from_list`` script [#972]

source_detection
----------------

- Support for PSF fitting (optional) for accurate centroids. [#841, #984]

- Save source catalog to a structured array. [#987]

stpipe
------

- Remove checks on CI in production code [#955]

tweakreg
--------

- Fix a bug due to which source catalog may contain sources
  outside of the bounding box. [#947]

0.12.0 (2023-08-18)
===================

source_detection
----------------
- Skip the step if the data is not imaging mode. [#798]

tweakreg
--------
- Skip the step if the data is not imaging mode [#798]

- Add regression test for TweakReg. [#707]

- WCS fit results are now available in meta.wcs_fit_results. [#714]

documentation
-------------
- Update info strings in the pipeline to provide uniform syntax [#721]

- Updated wording about ELP and HLP in the Associations documentation for RTD

- Updated the primary branch referenced in CONTRIBUTING to be main

- Updated reference pixel correction documentation to include discretization bias discussion. [#716]

skymatch
--------
- Added SkyMatchStep to pipeline [#687]

- Registered SkyMatchStep in stpipe. [#770]

jump
----
- Accept and ignore additional return values from stcal detect_jumps [#723]

ramp_fitting
------------
- Update unit tests for stcal 1.4.0 [#725]

- Adjust ramp slopes and associated unceratinties for gain. [#804]

refpix
------

- Add initial reference pixel correction step implementation. [#704]

saturation
----------

- Add read_pattern argument to flag_saturated_pixels. [#836]

general
-------

- Add metrics_logger to the regression tests [#831]

- Update pipeline logic for saturation checks [#824]

- Update the pipeline code to process all the uncal files in an association [#802]

- `ModelContainer` supports slice and dice. [#710]

- Add `ModelContainer` to `romancal.datamodels`. [#710]

- Move ``is_assocation`` from ``roman_datamodels`` to ``romancal``. [#719]

- Update ``romancal`` to use altered API for ``maker_utils``. [#717]

- Require stcal >= 1.4 [#723]

- Fix search for docs. [#768]

- Remove ``aws`` install option. [#767]

- Bump minimum ``asdf`` version to ``2.15.0``. [#777]

- Remove unused extras (``ephem``, ``lint``) from build configuration and regression testing [#784]

- Make all random number generation for tests both seeded and use the same random
  number generation system. [#771]

- Make steps operate in place rather than copying.  [#774]

- Fix devdeps Jenkins job. [#795]

- Remove use of the deprecated ``pkg_resources`` module from ``setuptools``. [#829]

- Add ``dev`` install option. [#835]

- Add PSF photometry methods [#794]

0.11.0 (2023-05-31)
===================

tweakreg
--------

- Added tmpdir to the unit tests for test files [#702]

- Added logic to handle cases where an absolute catalog cannot be created. [#698]

associations
------------

- Initial association code for GBTDS observations [#661]

Documentation
-------------

- Update dq flags to include "GW_AFFECTED_DATA"  flag [#699]

general
-------
- Updated datamodel maker utility imports. [#654]

- Update non-VOunits to using ``astropy.units``. [#658]

- update minimum version of ``asdf`` to ``2.14.2`` and ``jsonschema`` to ``4.0.1`` and added minimum dependency checks to CI [#664]

- Remove use of ``pytest-openfiles`` [#666]

- Remove the ``codecov`` dependency [#677]

- Remove explicit dependence on ``stdatamodels``. [#676]

- Drop support for Python 3.8 [#694]

source_detection
----------------
- Bug fix to ensure that the returned result is a copy of the input datamodel. [#700]

- Added SourceDetection Step to pipeline [#608]

- Added option of fixed random seed for unit tests to avoid intermittent failures from randomness. [#668]

- Fix source detection object instantiation. [#669]

- Small bug fix to ensure that output catalogs are not attached to the file when save_catalogs=False [#684]

outlier_detection
-----------------
- Added an empty outlier detection step to the pipeline, as well as a simple test and documentation. [#689]

astrometric_utils
-----------------
- Added option to provide epoch so that the coordinates are corrected by proper motion. [#686]


0.10.0 (2023-02-21)
===================

general
-------
- Adds explicit test for PSF keywords are present in the  cal files. [#648]

- Add ``pre-commit`` configuration to repository. [#622]

- Use ``isort`` and ``black`` to format code, also upgrade all string
  formats using ``flynt``. [#645]

- Update the suffix for the stored filename to match the filename [#609]

- DQ step flags science data affected by guide window read [#599]

- Fix deprecation warnings introduced by ``pytest`` ``7.2`` ahead of ``8.0`` [#597]

- Implemented support for quantities in reference files. Updated unit tests for these changes. [#624]

associations
------------

- Initial association code with asn_from_list and some basic rules [#642]


jump
----

- Update jump units to roman_datamodels from astropy units [#646]

- Update default input CR thresholds to give reasonable results [#625]

- Added support for Quantities for data arrays. [#616]

tweakreg
--------
- First implementation of TweakRegStep into the pipeline [#643]


0.9.0 (2022-11-14)
==================

general
-------

- New Roman's RTD page layout [#596]

- pin ``numpy`` to ``>=1.20`` [#592]
- replace ``flake8`` with ``ruff`` [#570]


jump
----

- Changes for new keywords (currently unused by Roman) to control snowball and shower flagging in jump detection. [#593]

photom
------

- Updates so that the default suffix is used for spectroscopic data. [#594]

- Change photom step to forcibly set the photometric keywords to ``None`` for spectroscopic data. [#591]

tests
-----

- refactor `tox` environment factors and structure GitHub Actions into dependent workflow [#551]

0.8.1 (2022-08-23)
==================

- pin ``asdf`` above ``2.12.1`` to fix issue with `jsonschema` release [#562]

- pin `roman_datamodels` to newest feature version [#563]

0.8.0 (2022-08-12)
==================

assign_wcs
----------

- Add distortion transform to assign_wcs step. [#510]

Documentation
-------------

- include information about the distortion reference file used in the ``assign_wcs`` step [#542]

flat
----

- Removed try/except condition on Flat Reference file CRDS lookup. [#528]

general
-------

- Update pipeline steps to define the default suffix when saving the step results [#521]
- Simplified reference file name and model storage in dq and flat steps. [#514]

- Update CI workflows to cache test environments and depend upon style and security checks [#511]
- Release ``numpy`` version requirement [#544]
- Moved build configuration from ``setup.cfg`` to ``pyproject.toml`` to support PEP621 [#512]
- Added support for STCAL handing of fully saturated data in both the pipeline and rampfit step. Added a unit test for the rampfit changes and a regression test for the pipeline chages. [#541]

- Update `stpipe` requirement to `>=0.4.2` [#545]

- Fix input_filename when DataModel is input to ExposurePipeline [#553]

- Populate 'ref_file' section in meta after step is run. [#492]

- pin ``asdf`` above ``2.12.1`` to fix issues with unit and regression tests [#562]

photom
------

- Adds explicit test that photometric keywords are preserved for spectroscopic data. [#513]

- Changed optical element W146 to F146. [#552]


ramp_fitting
------------

- Added multiprocessing ramp test. Fixed ols ramp fit. Updated ramp_fit to add photometry to image file generation. [#523]

tests
-----

- Updated tests to account for the change in dimensionality of the err variable in ramp datamodel. [#520]
- Added SOC tests to check for information available in Level 2 images to correct for pixel geometric distortion. [#549]

0.7.1 (2022-05-19)
==================

general
-------

- Update regression tests with new data, remove skips for flat fielding tests, and code cleanup [#504]

jump
----

- Enable multiprocessing in jump detection step. [#503]

linearity
---------

- Account for possible zero frame in linearity [#506]

saturation
----------

- Updated the saturation step due to an update in STCAL. [#500]

0.7.0 (2022-05-13)
==================

Documentation
-------------

- Add documentation for error propagation in ramp fitting and flat field [#476]

- Add documentation for DNS build 0.5, e.g. reference array trimming [#457]

- Updated documentation for the photom step and removed the area reference
  documentation. [#488]

- Added documentation for Distortion reference files. [#493]

- Updated wording about ELP and HLP in the Associations documentation for RTD

- Updated the primary branch referenced in CONTRIBUTING to be main


linearity
---------

-  Linearity correction now supports NaN's in the reference file. [#484]

photom
------

- Photom updated to skip updating photometric converstions for spectral data [#498]

- Added photom correction step and unit tests. [#469]

- Added SOC test for absolute photometric calibration. Tweak logging in photom step. [#479]


0.6.0 (2022-03-02)
==================

general
-------

- Update the regression test for new datamodels and suffixes. [#442]

- Updated PEP 8 checks to be more comprehensive. [#417]

- Added regression tests for linearity correction. [#394]

- Added regression tests for dark_current subtraction. [#392]

- Updated tests to utilize new maker function code. [#395]

- Border reference pixel arrays (and their dq) are copied in ``dq_init``.
  They are trimmed from the science data (and err/dq) in ``ramp_fit``. [#435]

Documentation
-------------

 - Add documentation on using info and search with Roman datamodels [#432]

 - Add the suffixes used in the pipeline if steps.<step>.save_results is set [#415]

 - Update references_general.rst to remove TBD and add DQ flag information. [#396]

 - Initial romancal documentation for using datamodels. [#391]

 - Added documentation for PHOTOM and Area reference files, which required placeholder documentation for the photom step. In addition, I fixed an improper object in dark documentation. [#452]

dark
----

 - Updated dark current step to use stcal. Created tests for the updated step. [#420]

 - Fixed dark subtraction output crash. [#423]


jump
----

 - Update Jump regression test parameters to reduce test time [#411]

 - Update code to suppress output from the jump step if not requested [#399]

Pipeline
________
 - Migrate JWST suffix infrastructure to the Roman Exposure Pipeline [#425]


0.5.0 (2021-12-13)
==================

general
-------

- Added regression tests for SOC-604. [#381]

- Added regression tests for SOC-622. [#385]


linearity
---------

- Implemented linearity correction using stcal. [#360]

assign_wcs
----------

- Added ``assign_wcs`` step to romancal. [#361]

flat
----

- Added check in flat field step to skip spectroscopic observations. Added test. [#366]

jump
----

- Updated filenames in regression test script [#351]

- Updates to add the suffix _flat to the step output [#349]

- Updates for unit tests to use stcal [#322]

- Fix to jump_step to save the update pixel and group dq arrays. [#319]

- Updated code for ``jump`` step using ``stcal``. [#309]

- Added simple regression test. [#315]

- Updated temp readnoise file in jump tests to include required exposure keywords. [#333]

ramp_fitting
------------

- Update ramp_fitting regression test output file names [#369]

- Implemented ramp_fitting using stcal. [#276]

saturation
----------

- Implement saturation correction using stcal, roman_datamodels and romancal.stpipe [#348]

- Updated RTD to include saturation reference files. [#350]

stpipe
------

 - Record step/pipeline logs in ImageModel.cal_logs array. [#352]

0.4.2 (2021-09-13)
==================

general
-------

- Corrected artifactory path from romancal-pipeline to roman-pipeline. [#295]

0.4.1 (2021-09-02)
==================

general
-------

- Updated requirements-sdp.txt for release.


0.4.0 (2021-09-01)
==================

general
-------

- Added regressions tests for ``dq_init`` utilizing ``mask`` file in CRDS. [#290]

- Updates for requirements & pip changes [#286]

- Added test for crds flat file temporal matching (SOC-636.1). [#283]

- Updates for readthedocs [#260]

- Added DQ support. [#262]

- Added stcal as dependency on romancal [#255]

- Locked romancal library dependency version RDM (0.1.2). [#246]

- Update roman_datamodels, stcal, and stpipe to resolve issues with recent
  pip releases. [#284]

Documentation
-------------

- Updated README weblinks.[#241]

- Added documentation for dark current reference files. [#232]

- Added documentation for gain step. [#231]


0.3.1 (2021-06-02)
==================

general
-------
- Added grism to the CRDS tests [# 225]


0.3.0 (2021-05-28)
==================

datamodels
----------

- Added sorting to test parameters to preserve order for tests done by parallel pytest workers. [#136]

- Update setup.cfg to match JWST warnings & error list and initial pass for code fixes. (#188)

general
-------
- Added grism to the regression tests [# 222]

- Update README and CHANGES.rst [#195]

- Added sorting to test parameters to preserve order for tests done by parallel
  pytest workers. [#136]

- Update setup for more strict PEP8 checking [#176]

- Added documentation for rmask files. [#181]

datamodels
----------

- Make necessary changes to use roman_datamodels that is based on the tag approach [#212]

- Add cal_step added to datamodels [#177]

- Updated model subclass code - changed from returning a generator to a set
  for use with more complicated model selections. [#169]

- Corrected time format in tests to astropy time objects. [#169]

- Cleaned up old tests to better reflect present models. [#169]

- Added check for core metadata inclusion in non-reference files. [#169]

- Add Photom Schema [#200]

0.2.0 (2021-02-26)
==================

stpipe
------

- Create stpipe module which provides Roman-specific Step and Pipeline
  subclasses. [#103, #128]

flatfield
---------

- Clean up and improve flatfield step. [#122]

datamodels
----------

- Add unit tests for the dark current subtraction step [#168]

- Add dark current subtraction step for use with WFI data [#146]

- Add datamodel and schema for mask files [#143]

- Update output_ext in the base Step class to .asdf from .fits [#127]

- Added ``RampModel``, ``GLS_RampFitModel``, ``RampFitOutputModel`` and
  schemas. [#110]

- Update core schema with latest filter information [#97]

- Add the variable arrays to the schema & datamodel for Image files [#93]

- Add Roman Readnoise model [#90]

- Add Gain Model Schema [#82]

- Added ``DQModel`` and schemas. [#81]


0.1.0 (2020-12-11)
==================

datamodels
----------

- First release of romancal. Includes the core metadata and a ``FlatModel``.

- Update date strings in schemas and tests from strings to astropy objects [#32]

- Add Ramp Model Schema [#56]

- Update Flat Schema for DQ Array DType [#55]

- Add exptype information for roman data [#41]

- Use Astropy Time Objects in date and Useafter [#32]

- Add level 1 schema file for Wide Field Imaging model [#31]

- Create a Data Models sub-package for Roman [#17]

- Use the ASDF pytest plugin to validate the datamodels schemas [#6]
