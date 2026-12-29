# QADME-Tox

**Quantum Machine Learning Predicting ADME-Tox Properties in Drug Discovery**

[Amandeep Singh Bhatia](https://github.com/deepquantum88) · [Mandeep Kaur Saggi](https://github.com/Mandeepsaggi90) · Sabre Kais

*Journal of Chemical Information and Modeling*, 2023, 63 (21), 6476–6486

[**Read the paper**](https://doi.org/10.1021/acs.jcim.3c01079) · [**Open the Jupyter notebook**](notebooks/DILI-QSVM.ipynb) · [**Read the illustrated PDF**](documentation/DILI-QSVM.pdf) · [**Explore the demo**](demo/) · [**Browse datasets**](datasets/)

## Project contributors

| GitHub profile | Project files |
| --- | --- |
| [<img src="https://avatars.githubusercontent.com/u/73691546?s=80" width="40" alt=""> **Amandeep Singh Bhatia** · @deepquantum88](https://github.com/deepquantum88) | [Original repository](https://github.com/deepquantum88/ADME-toxicity-properties-) · [Data preparation and RDKit fingerprints](main.py) · [Datasets](datasets/) |
| [<img src="https://avatars.githubusercontent.com/u/89090193?s=80" width="40" alt=""> **Mandeep Kaur Saggi** · @Mandeepsaggi90](https://github.com/Mandeepsaggi90) | [DILI notebook](notebooks/DILI-QSVM.ipynb) · [Illustrated guide](documentation/DILI-QSVM.pdf) · [Interactive demonstration](demo/) |

## Follow a molecule through a quantum SVM

The [DILI notebook](notebooks/DILI-QSVM.ipynb) follows a molecule from its SMILES string to a prediction of its recorded drug-induced liver injury label. RDKit generates a 2,048-bit fingerprint. PCA reduces it to 16 coordinates, which a simulated 16-qubit ZZ circuit encodes using two repetitions and linear connectivity. A support vector machine learns from the squared overlaps between states.

| DILI evaluation | Accuracy | ROC AUC |
| --- | ---: | ---: |
| Repository split, 332 training and 95 test molecules | 71/95 (74.74%) | 0.8568 |
| Four new folds of the 427-row feature matrix | 79.39% | 0.8565 |

These are new statevector simulations. The paper’s Figure 4b reports 0.878 statevector AUC using 16 features. Table 2 reports noisy QASM results. The original fold assignments are unavailable.

[![DILI training and test kernel heatmaps](figures/quantum-kernel-matrix.png)](figures/quantum-kernel-matrix.png)

The upper panel compares 332 training molecules with one another. The lower panel compares 95 test molecules with those same training molecules. Brighter pixels indicate more similar encoded states.

## Run the examples

1. [Download the repository](https://github.com/Mandeepsaggi90/ADME-toxicity-properties-/archive/refs/heads/main.zip) and extract it.
2. In a Python 3.11 environment, run `python -m pip install -r requirements.txt` from the repository root.
3. Run `python -m jupyterlab`, open [the notebook](notebooks/DILI-QSVM.ipynb) and run all five cells. The [PDF](documentation/DILI-QSVM.pdf) includes the code and saved results for offline reading.

For the separate two-qubit browser example, open [demo/index.html](demo/index.html) from the extracted folder. The [demo guide](demo/README.md) covers human intestinal absorption, CYP2D6, drug-induced liver injury and carcinogenicity, with links to the [Therapeutics Data Commons](https://tdcommons.ai/) and the original splits.

## Citation

Bhatia, A. S., Saggi, M. K., and Kais, S. Quantum Machine Learning Predicting ADME-Tox Properties in Drug Discovery. *J. Chem. Inf. Model.* **2023**, *63*, 6476–6486. [DOI 10.1021/acs.jcim.3c01079](https://doi.org/10.1021/acs.jcim.3c01079).
