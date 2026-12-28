======
Stpipe
======

:doc:`Stpipe <stpipe:index>` is used for constructing and running
data pipelines and steps.

.. _stpipe-user-steps:

For Users
=========

See :ref:`running-the-pipeline` for an overview of using the romancal
pipeline.

.. _stpipe-devel-steps:

For Developers
==============

Developers should consult the :doc:`stpipe documentation <stpipe:index>`
for details about constructing new steps, pipelines and using logging.

Calibration logs
================

``RomanStep.finalize_result`` records the step's ``log_records`` on
``meta.cal_logs`` for every product model it finalizes. That includes
images and mosaics as well as source-catalog and segmentation products
(prompt, forced, multiband, and time-domain).

Previously only image and mosaic models received ``meta.cal_logs``.
Catalog and segmentation products now store the log stream from the step
that produced them in the same way.

.. automodapi:: romancal.stpipe
