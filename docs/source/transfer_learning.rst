Lignin transfer learning
========================

Transfer learning adapts a compatible standard REINVENT prior to the syntax
and molecular distribution of a lignin SMILES dataset. The supplied example
configuration is ``configs/transfer_learning.toml``.

Required inputs
---------------

The default configuration expects:

.. code-block:: text

   configs/priors/lignin_vocabulary.prior
   lignin_training.smi

The pretrained prior model is included in the repository. It must be a standard
REINVENT recurrent model whose vocabulary contains every token used by the
training SMILES. See section :numref:`creating-new-vocabulary` on generating a new vocabulary
and an untrained prior model.

Write one complete molecule in the first column of each non-empty line in
``lignin_training.smi``. Blank lines and lines beginning with ``#`` are
ignored. For example:

.. code-block:: text

   COc1cc(C=CCO)ccc1O
   COc1cc(C2OCC3C(c4ccc(O)cc4)OCC23)ccc1O

Curate the dataset before training. Check parsing, valence, allowed elements,
duplicates, molecular-mass distribution, S/G/H composition, linkages, and
maximum token length. A held-out validation file is strongly recommended when
comparing training runs.

Configuration
-------------

The principal settings in ``configs/transfer_learning.toml`` are:

.. list-table::
   :header-rows: 1
   :widths: 28 22 50

   * - Setting
     - Default
     - Meaning
   * - ``run_type``
     - ``transfer_learning``
     - Run mode for training the lignin model.
   * - ``device``
     - ``cpu``
     - PyTorch device. Use ``cuda`` for GPU acceleration when available.
   * - ``tb_logdir``
     - ``tb_TL_lignin``
     - Directory for TensorBoard logs.
   * - ``json_out_config``
     - ``json_TL_lignin.json``
     - Output file containing the run configuration.
   * - ``standardize_smiles``
     - ``false``
     - Whether to standardize input SMILES during preprocessing.
   * - ``randomize_smiles``
     - ``false``
     - Whether to generate randomized SMILES representations during training.
   * - ``num_epochs``
     - ``3``
     - Number of complete passes through the training dataset.
   * - ``save_every_n_epochs``
     - ``5``
     - Interval, in epochs, for saving the model.
   * - ``batch_size``
     - ``50``
     - Number of training molecules per optimization batch.
   * - ``sample_batch_size``
     - ``100``
     - Number of molecules sampled for training diagnostics.
   * - ``max_sequence_length``
     - ``5500``
     - Maximum token sequence length, accommodating larger lignin oligomers.
   * - ``input_model_file``
     - ``lignin_empty.prior``
     - Initial untrained REINVENT prior model used for training.
   * - ``smiles_file``
     - ``lignin_training.smi``
     - Input file containing the lignin training SMILES.
   * - ``validation_smiles_file``
     - ``lignin_validation.smi``
     - Held-out SMILES dataset used for validation.
   * - ``output_model_file``
     - ``lignin_generator.model``
     - Output file containing the trained lignin model.ptional held-out SMILES file.

Run transfer learning
---------------------

Run from the repository root so the relative paths in the TOML file resolve
correctly:

.. code-block:: console

   $ conda activate reinventlignin
   $ reinvent-lignin -l tl.log configs/transfer_learning.toml

The default run writes:

* ``TL_lignin_generator.model``: the fine-tuned checkpoint;
* ``tl.log``: the command and training log;
* ``tb_TL_lignin``: TensorBoard summaries; and
* ``json_TL_lignin.json``: the resolved run configuration.

Inspect the log for the number of accepted training SMILES. A zero count
usually means that the file path is wrong, the first column is not SMILES, or
the checkpoint vocabulary does not support one or more tokens.

Validation
----------

Do not choose a checkpoint from training loss alone. Sample from intermediate
or final checkpoints and compare at least:

* valid and unique SMILES fractions;
* overlap with the training set;
* sequence-length and molecular-mass distributions; and
* S/G/H and linkage distributions; 

.. _creating-new-vocabulary:

Creating a new vocabulary
-------------------------

``configs/create_prior.toml`` can create a vocabulary and an **untrained**
model from the dataset:

.. code-block:: console

   $ mkdir -p configs/priors
   $ python -m reinvent.runmodes.create_model.create_reinvent \
       configs/create_prior.toml

This command does not produce a trained chemical prior. The resulting model
must be trained before it is suitable for sampling or reinforcement learning. 

After transfer learning, continue with :doc:`sampling`.

