Training the generative prior
=============================

The generative prior is a REINVENT model trained from scratch on a lignin
SMILES dataset, so that it learns to write lignin molecules. Training starts
from an untrained model that holds only the vocabulary of the dataset. The
example configuration is ``configs/train_prior.toml``.

Inputs
------

.. code-block:: text

   configs/prior/lignin_vocabulary.prior
   lignin_training.smi

The untrained starting model is included in the repository. Its vocabulary
must contain every token in the training SMILES; to make a new one, see
:ref:`creating-new-vocabulary`.

The training file has one SMILES per line. Blank lines and lines starting
with ``#`` are skipped. For example:

.. code-block:: text

   COc1cc(C=CCO)ccc1O
   COc1cc(C2OCC3C(c4ccc(O)cc4)OCC23)ccc1O

A separate validation file helps when comparing training runs.

Configuration
-------------

The main settings in ``configs/train_prior.toml`` are:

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
     - ``3``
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
     - ``configs/prior/lignin_vocabulary.prior``
     - Untrained starting model (vocabulary only).
   * - ``smiles_file``
     - ``lignin_training.smi``
     - Training SMILES.
   * - ``validation_smiles_file``
     - ``lignin_validation.smi``
     - Validation SMILES.
   * - ``output_model_file``
     - ``lignin_generator.model``
     - Trained prior.
   * - ``tb_logdir``
     - ``tb_prior_lignin``
     - TensorBoard log folder.
   * - ``json_out_config``
     - ``json_prior_lignin.json``
     - Copy of the run settings.

Run
---

From the repository root:

.. code-block:: console

   $ conda activate ligninpage
   $ lignin-generate -l prior.log configs/train_prior.toml

This writes:

* ``lignin_generator.model``: the trained prior after the last epoch;
* ``lignin_generator.model.<epoch>.chkpt``: checkpoints saved every
  ``save_every_n_epochs`` epochs;
* ``prior.log``: the training log;
* ``tb_prior_lignin``: TensorBoard logs; and
* ``json_prior_lignin.json``: the run settings.

The log reports how many training SMILES were read. The trained prior used in
the paper is included as ``configs/prior/lignin_generator.model``.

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

   $ python -m reinvent.runmodes.create_model.create_reinvent \
       configs/create_prior.toml

Use the model it writes (``lignin_empty.prior``) as ``input_model_file`` in
``configs/train_prior.toml``.

Next: :doc:`sampling`.
