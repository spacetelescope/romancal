PSF Reference File
------------------

:REFTYPE: PSF
:Data model: `~roman_datamodels.datamodels.EpsfRefModel`

The PSF reference file contains a grid of point spread
images for a given detector position, filter, and
spectral type.

.. include:: ../references_general/psf_selection.inc

.. include:: ../includes/standard_keywords.inc

Type Specific Keywords for the PSF
+++++++++++++++++++++++++++++++++++++
In addition to the standard reference file keywords listed above,
the following keywords are *required* in PSF reference files,
because they are used as CRDS selectors.
(see :ref:`psf_selectors`):

===============  ===================================== ==========
Keyword          Data Model Name                       Instrument
===============  ===================================== ==========
detector         model.meta.instrument.detector        WFI
optical_element  model.meta.instrument.optical_element WFI
===============  ===================================== ==========

Reference File Format
+++++++++++++++++++++
PSF reference files are ASDF format, with the following data objects:

============  ===========  =============================================  =========
Data          Object Type  Dimensions                                     Data type
============  ===========  =============================================  =========
psf           NDArray      n_focus x n_spectral x n_position x n_y x n_x  float32
extended_psf  NDArray      n_y x n_x                                      float32
============  ===========  =============================================  =========

The ``psf`` array contains PSF images for different focus positions,
spectral types, and positions on the detector.  The file metadata describes
each of these axes:

- ``meta.defocus``: the number of waves of defocus, where 0 is in focus;
- ``meta.spectral_type``: the spectral types of the sources;
- ``meta.pixel_x`` and ``meta.pixel_y``: the detector positions of the PSFs.

The images are oversampled relative to the native detector pixels by a factor
of ``meta.oversample``, and include the effect of interpixel capacitance (IPC)
so that they describe the PSFs observed in operations.

Files may follow either of two normalization conventions.  In the preferred
convention, the images have been convolved with the native pixel response and
sum to approximately ``meta.oversample**2``, so that each sample is the
fraction of the flux that lands in a native pixel centered there.  Otherwise,
the images do not include the pixel response and sum to approximately one.
The pipeline supports both conventions, distinguishing them by their
normalization.

The optional ``extended_psf`` array contains a single larger, in-focus image
at the center of the detector, for modeling the wings of bright stars.
