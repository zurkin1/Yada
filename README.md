# YADA Deconvolution Package
![Yada Flow](src/Yada.jpg)

## Overview
YADA is a deconvolution algorithm that estimates the proportions of cell types in mixed (bulk) gene expression samples. **All it needs is a list of marker genes for each cell type: no reference expression profiles are required.** It was developed as part of doctoral research in Professor Efroni's Systems Biomedicine Lab.

## Key Features
- **Marker genes only:** the default mode needs just a list of marker genes per cell type.
- **Accurate:** among the top results in the DREAM deconvolution challenge.
- **Fast:** runs in parallel on all available CPU cores.
- **Native Python:** simple to call from a script or a notebook.

## Installation
Clone the repository and install the requirements:
```
git clone https://github.com/zurkin1/Yada.git
cd Yada
pip install -r requirements.txt
```

## Input Data
1. `pure.csv`: The marker gene list. The first column is a row index (e.g. 0, 1, 2, ...) and is ignored. Every other column is a cell type: its name in the first row, its marker gene symbols below. Columns may have different lengths.
2. `mix.csv`: A gene expression matrix for mixed cell samples, with dimensions `(n_genes) x (m_mixtures)`. The first row contains mixture labels (any names). Gene symbols should be in the first column.
3. The mixture doesn't have to contain all marker genes.
4. Standard expression data formats are accepted, e.g. TPM, RPKM, microarray RMA etc.

## Sample Notebooks
- [Yada deconvolution](src/YADA.ipynb)

## License
YADA is available under the MIT license. See the LICENSE file for more details.

## Support
For questions, issues, or feature requests, please open an issue on our GitHub repository. Pull requests are welcome.
For additional support, contact: zurkin at yahoo dot com.

## Citation
If you use YADA in your research, please cite our paper:
Livne Dani, Snir Tom, Efroni Sol, YADA - Reference Free Deconvolution of RNA Sequencing Data, Current Bioinformatics; Volume 19, Issue , Year 2024, e050624230728.
DOI: 10.2174/0115748936304034240405034414, https://www.eurekaselect.com/article/140845

## Acknowledgments
We thank the reviewers of this work for their valuable feedback and contributions.

## Literature & Resources
Articles, software, tutorials and a table of published deconvolution methods, sorted by subject: [src/literature.md](src/literature.md)