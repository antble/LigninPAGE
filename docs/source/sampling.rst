Lignin sampling
===============

Sampling draws lignin SMILES from a trained model: the generative prior or a
reinforcement-learning agent. The example configuration is
``configs/sampling.toml``.

Choose the model
----------------

Set ``model_file`` to the model you want to sample from. After training the
prior (:doc:`training_the_prior`):

.. code-block:: toml

   [parameters]
   model_file = "lignin_generator.model"

After reinforcement learning, use the agent checkpoint (``chkpt_file``):

.. code-block:: toml

   [parameters]
   model_file = "path/to/RL_agent.model"

Configuration
-------------

.. code-block:: toml

   run_type = "sampling"
   device = "cpu"

   [parameters]
   model_file = "configs/priors/reinvent.prior"
   max_sequence_length = 512
   output_file = "sampling.csv"
   num_smiles = 256
   unique_molecules = true
   randomize_smiles = true

* ``num_smiles``: number of molecules to sample.
* ``max_sequence_length``: longest SMILES (in tokens) the model can write.
  Increase it to allow larger lignins.
* ``unique_molecules``: remove duplicates. Set to ``false`` to keep them.
* ``randomize_smiles``: write randomized SMILES.

Run
---

.. code-block:: console

   $ conda activate ligninpage
   $ lignin-generate -l sampling.log configs/sampling.toml

The molecules are written to ``sampling.csv``. Its ``SMILES`` column can go
straight to the 3D converter:

.. code-block:: console

   $ lignin-to-3d --input sampling.csv --output sampling_structures

Next: :doc:`reinforcement_learning` to steer the population toward target
statistics, or :doc:`md_ready_assembly` to build structures.
