<h1 align="center">cNMF Usage Calculator</h1>
<h3 align="center">Browser-based calculator for fixed-reference single-cell program usage in glioma datasets.</h3>


**Website:** https://cnmf-usage.tymillerlab.org


## What it does

Upload one AnnData `.h5ad` containing raw unnormalized counts in a named layer, select a fixed reference and optional cell populations, then calculate per-cell program usage directly in the browser. The calculator does not learn new gene programs.

### Bundled references

| Reference | Programs | Genes |
|---|---:|---:|
| Human glioma, all cells | 18 | 2,999 |
| Human glioma, myeloid cells | 14 | 2,278 |
| Mouse glioma, myeloid cells (human-derived) | 14 | 1,897 |

The mouse reference is the 14 human glioma myeloid programs mapped to mouse orthologous genes, **not** de novo mouse-derived programs.

## Input and results

- Accepts **one H5AD** per run.
- Requires raw, unnormalized, nonnegative expression counts in a named layer (not merely `.X`).
- Gene names must match reference gene symbols; select a suitable gene-symbol source when necessary.
- Optional cell selection uses observation metadata.
- Current browser input limit: **512 MiB**. Larger test runs were experimental and are not an advertised capacity.
- The raw-count validator is not yet comprehensive. The layer name alone cannot prove the contents are raw counts.

The default ZIP contains `usage_percent.tsv`, `raw_w.tsv`, `run_qc.json`, and `provenance.json`. Under Advanced options, enable `cell_qc.tsv` for per-cell fit/QC information; QC calculations always run.

This tool is for research, not clinical diagnosis or treatment.

## Reference and software citation

Crane, A. J., Sathish Kumar, V., Patel, S., & Miller, T. E. (2026).
**Cross-Species Projection of Human Glioma Myeloid Programs Identifies Transcriptionally Conserved Immunomodulatory States in Murine Models.**
*Life*, 16(12), 2061.
https://doi.org/10.3390/life16122061

```bibtex
@article{crane2026cross,
  author  = {Crane, Alexander J. and
             Sathish Kumar, Vrishabhadev and
             Patel, Sita and
             Miller, Tyler E.},
  title   = {Cross-Species Projection of Human Glioma Myeloid Programs Identifies Transcriptionally Conserved Immunomodulatory States in Murine Models},
  journal = {Life},
  year    = {2026},
  volume  = {16},
  number  = {12},
  pages   = {2061},
  doi     = {10.3390/life16122061},
  url     = {https://doi.org/10.3390/life16122061}
}
```
Miller, T. E., El Farran, C. A., Couturier, C. P., et al. (2025).
**Programs, origins and immunomodulatory functions of myeloid cells in glioma.**
*Nature*, 640, 1072–1082.
https://doi.org/10.1038/s41586-025-08633-8

```bibtex
@article{miller2025programs,
  author  = {Miller, Tyler E. and
             El Farran, Chadi A. and
             Couturier, Charles P. and
             Chen, Zeyu and
             D'Antonio, Joshua P. and
             Verga, Julia and
             Villanueva, Martin A. and
             Gonzalez Castro, L. Nicolas and
             Tong, Yuzhou Evelyn and
             Al Saadi, Tariq and
             Chiocca, Andrew N. and
             Zhang, Yuanyuan and
             Fischer, David S. and
             Heiland, Dieter Henrik and
             Guerriero, Jennifer L. and
             Petrecca, Kevin and
             Suva, Mario L. and
             Shalek, Alex K. and
             Bernstein, Bradley E.},
  title   = {Programs, origins and immunomodulatory functions of myeloid cells in glioma},
  journal = {Nature},
  year    = {2025},
  volume  = {640},
  number  = {8060},
  pages   = {1072--1082},
  doi     = {10.1038/s41586-025-08633-8},
  url     = {https://doi.org/10.1038/s41586-025-08633-8}
}
```
Scientific package: [cnmf-usage](https://github.com/cwru-non-academic/cnmf-usage).

## Publishing

Cloudflare Pages publishes **only `site/`**, the production branch is `main`.
See [methods](docs/METHODS.md), [validation](docs/VALIDATION.md), and [release procedure](docs/RELEASE.md).
