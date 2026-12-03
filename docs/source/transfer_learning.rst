Lignin transfer learning
========================

Transfer learning trains a REINVENT model on a lignin SMILES dataset so that
it learns to write lignin molecules. The example configuration is
``configs/transfer_learning.toml``.

Inputs
------

.. code-block:: text

   configs/priors/lignin_vocabulary.prior
   lignin_training.smi

The prior model is included in the repository. Its vocabulary must contain
every token in the training SMILES; to make a new one, see
:ref:`creating-new-vocabulary`.

The training file has one SMILES per line. Blank lines and lines starting
with ``#`` are skipped. For example:

.. code-block:: text

   COc1cc(C=CCO)ccc1O
   COc1cc(C2OCC3C(c4ccc(O)cc4)OCC23)ccc1O

A separate validation file helps when comparing training runs.

Configuration
-------------

The main settings in ``configs/transfer_learning.toml`` are:

.. list-table::
   :header-rows: 1
   :widths: 28 22 50

   * - Setting
     - Default
     - Meaning
   * - ``device``
     - ``cpu``
     - Use ``cuda`` to train on a GPU.
   * - ``num_epochs``
     - ``3``
     - Number of passes through the training data.
   * - ``save_every_n_epochs``
     - ``5``
     - How often a checkpoint is saved.
   * - ``batch_size``
     - ``50``
     - Molecules per training step.
   * - ``sample_batch_size``
     - ``100``
     - Molecules sampled to track progress.
   * - ``max_sequence_length``
     - ``5500``
     - Longest SMILES (in tokens) the model can write.
   * - ``randomize_smiles``
     - ``false``
     - Train on randomized SMILES.
   * - ``input_model_file``
     - ``lignin_empty.prior``
     - Starting model.
   * - ``smiles_file``
     - ``lignin_training.smi``
     - Training SMILES.
   * - ``validation_smiles_file``
     - ``lignin_validation.smi``
     - Validation SMILES.
   * - ``output_model_file``
     - ``lignin_generator.model``
     - Trained model.
   * - ``tb_logdir``
     - ``tb_TL_lignin``
     - TensorBoard log folder.
   * - ``json_out_config``
     - ``json_TL_lignin.json``
     - Copy of the run settings.

Run
---

From the repository root:

.. code-block:: console

   $ conda activate ligninpage
   $ lignin-generate -l tl.log configs/transfer_learning.toml

This writes:

* ``TL_lignin_generator.model``: the trained model;
* ``tl.log``: the training log;
* ``tb_TL_lignin``: TensorBoard logs; and
* ``json_TL_lignin.json``: the run settings.

The log reports how many training SMILES were read.

Choosing a checkpoint
---------------------

Sample from the saved checkpoints and compare:

* the fraction of valid and unique SMILES;
* the overlap with the training set;
* the length and molecular-mass distributions; and
* the S/G/H and linkage distributions.

.. _creating-new-vocabulary:

Creating a new vocabulary
-------------------------

``configs/create_prior.toml`` builds a vocabulary and an untrained model from
your dataset:

.. code-block:: console

   $ mkdir -p configs/priors
   $ python -m reinvent.runmodes.create_model.create_reinvent \
       configs/create_prior.toml

Use this model as ``input_model_file`` for transfer learning.

Next: :doc:`sampling`.
