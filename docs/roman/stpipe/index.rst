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

Image and mosaic products store the log of the step or pipeline that made
them in ``meta.cal_logs``. Catalogs and segmentation maps store only the log
of the catalog step, including when that step runs as part of a pipeline.

.. automodapi:: romancal.stpipe
