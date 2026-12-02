Lignin sampling
===============

Sampling draws SMILES from a standard REINVENT prior, a lignin transfer-
learning checkpoint, or a reinforcement-learning checkpoint. The example
configuration is ``configs/sampling.toml``.

Select the model
----------------

Set ``model_file`` to the checkpoint being evaluated. For example, after the
default transfer-learning run:

.. code-block:: toml

   [parameters]
   model_file = "TL_lignin_generator.model"

To inspect the reinforcement-learning result instead, use the checkpoint
written by the RL stage (its ``chkpt_file``):

.. code-block:: toml

   [parameters]
   model_file = "path/to/RL_agent.model"

Sampling configuration
----------------------

The supplied configuration contains:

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

``num_smiles`` controls the requested population size.
``max_sequence_length`` is the maximum generated token count, not a requested
molecular size. Raising it increases possible oligomer length as well as
runtime and memory use. Note, it does not make long outputs chemically reliable
without suitable training examples.

``unique_molecules`` removes repeated molecules from the returned population.
Disable it when duplicate frequency is itself part of the distribution being
studied. ``randomize_smiles`` controls the written representation; downstream
3D conversion canonicalizes each accepted structure for reporting.

Run sampling
------------

.. code-block:: console

   $ conda activate ligninpage
   $ lignin-generate -l sampling.log configs/sampling.toml

The default output is ``sampling.csv``. Keep the complete file used for an
analysis so that the model checkpoint, random seed, likelihoods, and selected
SMILES can be traced together.

The 3D converter accepts a CSV file when it contains a column named ``SMILES``.
Other columns are retained in the source sampling file but are not required by
the converter:

.. code-block:: console

   $ lignin-to-3d --input sampling.csv --output sampling_structures


For population-directed optimization, continue with
:doc:`reinforcement_learning`. For structure preparation, continue with
:doc:`md_ready_assembly`.

