"""DECIMAP 3.0: falsifiable, physics-constrained cross-organ CCC screening framework.

The DECIMAP 3.0 analysis lives in ``scripts/18``–``33`` and the versioned
result tables under ``data/processed_small/decimap3_full``; it does **not**
import this Python package.

This namespace currently retains the legacy v2.1.1 formula-benchmark console
commands and bundled data (``benchmark.py``, ``degree_aware.py``,
``simulation.py``, ``validate.py`` and ``data/chaihu_*``, ``jinling_*``,
``gse89632_*``). They are preserved for the historical record only and must not
be read as implementing the 3.0 falsification pipeline. The release version
number for the 3.0 archive is pending final author release; the numeric value
below still reflects the legacy package build.
"""

__version__ = "2.1.1"

__all__ = ["__version__"]
