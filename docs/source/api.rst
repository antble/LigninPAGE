API reference
=============

This page documents the Python interface of the lignin-specific code: the
``ligninpage`` package, which turns SMILES into minimized and packed
CHARMM structures, and the lignin scoring components used during
reinforcement learning. The REINVENT core is documented upstream.

Command-line tools
------------------

Each command is a thin wrapper around a Python function documented below.

==================== ================================================
Command              Python function
==================== ================================================
``lignin-to-3d``     :func:`ligninpage.convert.convert_batch`
``lignin-minimize``  :func:`ligninpage.minimize.minimize_lignin`
``lignin-package``   :func:`ligninpage.packager.package_lignins`
``lignin-pack-fast`` :func:`ligninpage.fast_pack.pack_lignins`
``lignin-solvate``   :func:`ligninpage.solvate.solvate_lignin`
==================== ================================================

Run any command with ``--help`` for its options.

Building structures
-------------------

SMILES to PSF/PDB
~~~~~~~~~~~~~~~~~

.. automodule:: ligninpage.convert
   :members:
   :exclude-members: main

VMD and LigninBuilder
~~~~~~~~~~~~~~~~~~~~~

.. automodule:: ligninpage.vmd
   :members:

.. automodule:: ligninpage.topology
   :members:

Force-field parameters
~~~~~~~~~~~~~~~~~~~~~~

.. automodule:: ligninpage.forcefield
   :members:

Minimization
------------

.. automodule:: ligninpage.minimize
   :members:
   :exclude-members: main

Packing and solvation
---------------------

Packing into one system
~~~~~~~~~~~~~~~~~~~~~~~

.. automodule:: ligninpage.packager
   :members:
   :exclude-members: main

Random insertion
~~~~~~~~~~~~~~~~

.. automodule:: ligninpage.fast_pack
   :members:
   :exclude-members: main

Solvation
~~~~~~~~~

.. automodule:: ligninpage.solvate
   :members:
   :exclude-members: main

Lignin characterization
-----------------------

Validity and linkages
~~~~~~~~~~~~~~~~~~~~~

.. automodule:: ligninpage.validation
   :members:

Monomers
~~~~~~~~

.. automodule:: ligninpage.monomers
   :members:

Branching
~~~~~~~~~

.. automodule:: ligninpage.branching
   :members:

Population statistics
~~~~~~~~~~~~~~~~~~~~~

.. automodule:: ligninpage.population
   :members:
   :exclude-members: main

Scoring components
------------------

These components are loaded by REINVENT through the plugin mechanism and
are configured in the ``[[stage.scoring.component]]`` sections of a
reinforcement-learning TOML file.

Lignin population target
~~~~~~~~~~~~~~~~~~~~~~~~

.. automodule:: reinvent_plugins.components.comp_lignin_population
   :members: Parameters, LigninPopulationTarget

Banned lignin features
~~~~~~~~~~~~~~~~~~~~~~

.. automodule:: reinvent_plugins.components.comp_ban_lignin_features
   :members: Parameters, BanLigninFeatures, find_monomer_types
