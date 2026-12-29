# QADME-Tox interactive demonstration

## DILI quantum SVM

[Open the executed notebook](../notebooks/DILI-QSVM.ipynb) · [Read the five-page PDF](../documentation/DILI-QSVM.pdf) · [View the kernel matrix](../figures/quantum-kernel-matrix.png) · [Dependencies](../requirements.txt)

This example uses the 16-qubit linear ZZ feature map with two repetitions from [Bhatia, Saggi and Kais (2023)](https://doi.org/10.1021/acs.jcim.3c01079). It simulates states locally and trains an SVM on their squared overlaps.

| Evaluation | Accuracy | ROC AUC |
| --- | ---: | ---: |
| GitHub split, 332 training and 95 test molecules | 71/95 (74.74%) | 0.8568 |
| Four new folds of the 427-row feature matrix | 79.39% | 0.8565 |

The matrix plot compares training molecules with one another (top) and test molecules with the training set (bottom). These are internal evaluations. The original fold assignments are unavailable. The paper reports noisy QASM metrics in Table 2. The browser demo uses two qubits.

Run the notebook in Python 3.11. Install the linked requirements in your Jupyter environment, restart the kernel and run all five cells in order. It reads local DILI CSVs when available and otherwise uses the pinned GitHub snapshot.


Open the demo's index.html in a browser and select QSVM demo. In the portfolio, open qadme-tox.html#kernel. Everything required for inference is bundled.


## Dataset access

[Therapeutics Data Commons (TDC)](https://tdcommons.ai/) provides dataset descriptions, download instructions and citations. The demo uses the [repository train and test CSVs](https://github.com/Mandeepsaggi90/ADME-toxicity-properties-/tree/5b0521fd153b9ba9890d25a9336cf705e60f7168/datasets).

- [HIA · Human intestinal absorption](https://tdcommons.ai/single_pred_tasks/adme/#hia-human-intestinal-absorption-hou-et-al)
- [CYP2D6 · Enzyme substrate status](https://tdcommons.ai/single_pred_tasks/adme/#cyp2d6-substrate-carbon-mangels-et-al)
- [DILI · Drug-induced liver injury](https://tdcommons.ai/single_pred_tasks/tox/#dili-drug-induced-liver-injury)
- [CARC · Carcinogenicity](https://tdcommons.ai/single_pred_tasks/tox/#carcinogens)

## What the demo does

The first molecule is Mebeverine from HIA test row 0. Follow Data, Encode, Kernel, Train and Predict. Change the training reference to inspect one kernel entry. The classifier always uses every learned support vector, so inspecting a different reference does not change its decision.

The explorer includes the first four rows of each class per split, interleaved, without filtering by correctness. Row numbers start at zero. The confusion matrices use all eligible records. One CARC test row matched a training structure by RDKit canonical SMILES and was omitted from test. The repository uses liver filenames under CYP2D6data, so treat those labels as repository codes pending independent endpoint verification.

## Reproduce the demo models

Source commit [5b0521f](https://github.com/deepquantum88/ADME-toxicity-properties-/tree/5b0521fd153b9ba9890d25a9336cf705e60f7168). From the root of the repository with this demo folder, run the following commands with Python 3.11 and Node.js.

    python -m pip install -r demo/assets/qadme/code/requirements.txt
    python demo/assets/qadme/code/train.py .
    node demo/assets/qadme/code/check.cjs

Training uses RDKit 2048-bit path fingerprints through seven bonds, training-only two-component PCA, and training-only min-max scaling to [0, π] with clipping. Each of two repetitions applies Hadamards, single-qubit phase angles 2x and 2y and a parity phase 2(π−x)(π−y). The ideal statevector fidelity K(a,b) = |⟨φ(a)|φ(b)⟩|² supplies a precomputed kernel to scikit-learn SVC with balanced class weights and C=1.

models.js stores preprocessed examples, reference margins for testing, learned support angles, signed dual coefficients, intercepts and aggregate counts. inference.js calculates the margin from the selected angles and the trained parameters in the browser. No expected margin or actual label enters inference. Only bundled molecules are supported. No hardware or online service is required.

## Evaluation

| Repository folder | Train | Test | Correct on test |
| --- | ---: | ---: | ---: |
| HIAdatasets | 404 | 116 | 79 |
| CARC | 196 | 55 | 41 |
| DILIdatasets | 332 | 95 | 62 |
| CYP2D6data | 467 | 133 | 67 |

These are newly trained educational models. Their held-out results use different splits and settings from the [JCIM paper](https://doi.org/10.1021/acs.jcim.3c01079). The BBBP notebook and external CSV belong to a different endpoint and are excluded. No clinical use is intended.

archive.js holds accuracy rows from the supplied Chemistry simulator outputs for HIA, DILI and CARC. To rebuild this optional file, pass the local Chemistry folder to archive.py. No raw simulator files are required to view the demo. The two HIA files with seven and eight rows are shown individually. No missing folds or CYP2D6 runs were imputed. metrics.js holds the paper's Table 2 independently.

Paper figures and cover retain their original attribution and rights. Molecular depictions in images are rendered with RDKit from the source records.

## Reading the simulator archive

The four displayed scores follow the source file order. Accuracy means use unrounded values with equal weight. The animation illustrates the four-fold protocol. The original CSVs do not identify the folds, so no individual curve is paired with an accuracy row. HIA accuracy is inferred from column order and complementary errors. Files with extra rows have no summary mean.

For each available companion mftpr file, archive.py checks the trapezoidal area of all four ROC traces and the saved mean trace against mauc before exporting coordinates to archive.js. The mean-curve AUC is distinct from classification accuracy.

## Published table and simulator archive

The archive defaults to HIA and includes only tasks with local simulator CSVs. For noisy QASM with 16 features, the three cells marked Table 2 reuse the four accuracy values per endpoint in metrics.js. CYP2D6 remains available in the published table and demo. The archive uses the paper’s 2, 4, 8 and 16 feature grid. Run node demo/assets/qadme/code/check-results.cjs from the repository root to check the result renderers.

## IBM Quantum Guadalupe

The IBM hardware section displays the original Figure 7 panels for each dataset. The outlined QH bars show hardware ROC AUC with 8 and 16 features. Select Full Figure 7 for the complete comparison.
