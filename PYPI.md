# scRFU

Compare T-cell receptor repertoires across samples, cell states and visits in
Python. A repertoire functional unit (RFU) groups T-cell receptor β chains under
a fixed reference. scRFU works with tables, AnnData, Scirpy and MuData.

## Try the installed package

In an environment with Python 3.10 or newer and scRFU installed, run

```bash
scrfu --version
scrfu doctor
python -m scrfu.tutorial --outdir scrfu-synthetic
```

Use a new output directory. This walkthrough runs with the core dependencies
and writes tables and a manifest for 12 invented receptor records. It uses
mock assignments and needs no R installation or model download.

## Choose a workflow

- [Compare two cell states](https://github.com/liuifrec/scRFU/blob/main/docs/state_comparison.md)
  within each RFU and check how many donors contribute to both states.
- [Track receptors across visits](https://github.com/liuifrec/scRFU/blob/main/docs/receptor_recurrence.md)
  using a fixed assignment map.
- [Plot supplied regulatory evidence](https://github.com/liuifrec/scRFU/blob/main/docs/regulatory_figure_guide.md)
  at the variant, variant–RFU and RFU levels. Overlap alone cannot establish causality.

These workflows are experimental. The linked guides track the development
branch. Use the source distribution matching your installed version for
version-specific guides and example scripts.

Optional extras include `plotting` for Matplotlib, `scirpy` for Scirpy and Scanpy,
`mudata` for multimodal data and `parquet` for Parquet lookup. The `all` extra
combines plotting and single-cell integrations. Add `parquet` separately for
Parquet files.

## Assign real RFUs

The package includes a wrapper. New assignments require R and the separately
obtained [upstream RFU code and reference files](https://github.com/s175573/RFU).
Follow the [setup guide](https://github.com/liuifrec/scRFU/blob/main/docs/first_real_rfu.md)
and check reference identity before combining results. The scRFU code and
synthetic fixtures are MIT licensed. The [upstream license](https://github.com/s175573/RFU/blob/ff7a1ea6aca28444a7ff8ec7ef09745e7341f99d/LICENSE)
restricts those external resources to academic research and excludes commercial
use and use by for-profit entities.

Please cite [scRFU](https://github.com/liuifrec/scRFU) and the original
[RFU method by Hu et al. (2024)](https://doi.org/10.1038/s41467-024-52522-z).
