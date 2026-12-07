# Upstream provenance and licensing

Checked 2026-12-07 through authenticated GitHub read APIs. The following commit SHAs and license evidence were read from the upstream repositories. These are provenance checks, not endorsements or security audits.

| Repository | Audited ref | Commit | License evidence |
| --- | --- | --- | --- |
| [thelovelab/DESeq2](https://github.com/thelovelab/DESeq2) | default branch snapshot | `b91462fc3ef3c6d93b375532cf51c994aae3887b` | [LGPL (>= 3)](https://github.com/thelovelab/DESeq2/blob/b91462fc3ef3c6d93b375532cf51c994aae3887b/DESCRIPTION) |
| [bioc/limma](https://github.com/bioc/limma) | default branch snapshot | `ca85d8d7a7580a0034c22088452e7e8595624808` | [GPL (>=2)](https://github.com/bioc/limma/blob/ca85d8d7a7580a0034c22088452e7e8595624808/DESCRIPTION) |
| [bioc/edgeR](https://github.com/bioc/edgeR) | default branch snapshot | `8bcef4093e95b03a93f2c494d6ae94593226c1c2` | [GPL (>=2)](https://github.com/bioc/edgeR/blob/8bcef4093e95b03a93f2c494d6ae94593226c1c2/DESCRIPTION) |
| [alserglab/fgsea](https://github.com/alserglab/fgsea) | default branch snapshot | `6c18605014b18e3504ea3a56f29d7765befefb52` | [MIT + file LICENCE](https://github.com/alserglab/fgsea/blob/6c18605014b18e3504ea3a56f29d7765befefb52/DESCRIPTION) |
| [YuLab-SMU/ChIPseeker](https://github.com/YuLab-SMU/ChIPseeker) | default branch snapshot | `d86797f07805bfeb312c71af495aa626e01f43f6` | [Artistic-2.0](https://github.com/YuLab-SMU/ChIPseeker/blob/d86797f07805bfeb312c71af495aa626e01f43f6/DESCRIPTION) |
| [bioc/GenomicRanges](https://github.com/bioc/GenomicRanges) | default branch snapshot | `d79b74faee341a63f5faa949b2d78ff9f254ac88` | [Artistic-2.0](https://github.com/bioc/GenomicRanges/blob/d79b74faee341a63f5faa949b2d78ff9f254ac88/DESCRIPTION) |
| [bioc/GEOquery](https://github.com/bioc/GEOquery) | default branch snapshot | `3b0ffe7bf5b30808f7d8080dc52fcdb61ddf48da` | [MIT + file LICENSE](https://github.com/bioc/GEOquery/blob/3b0ffe7bf5b30808f7d8080dc52fcdb61ddf48da/DESCRIPTION) |
| [actions/checkout](https://github.com/actions/checkout) | 11d5960a326750d5838078e36cf38b85af677262 | `11d5960a326750d5838078e36cf38b85af677262` | [MIT](https://github.com/actions/checkout/blob/11d5960a326750d5838078e36cf38b85af677262/LICENSE) |
| [actions/setup-python](https://github.com/actions/setup-python) | a26af69be951a213d495a4c3e4e4022e16d87065 | `a26af69be951a213d495a4c3e4e4022e16d87065` | [MIT](https://github.com/actions/setup-python/blob/a26af69be951a213d495a4c3e4e4022e16d87065/LICENSE) |
| [actions/upload-artifact](https://github.com/actions/upload-artifact) | ea165f8d65b6e75b540449e92b4886f43607fa02 | `ea165f8d65b6e75b540449e92b4886f43607fa02` | [MIT](https://github.com/actions/upload-artifact/blob/ea165f8d65b6e75b540449e92b4886f43607fa02/LICENSE) |
| [r-lib/actions](https://github.com/r-lib/actions) | f9a764fea8d5c63df6ef9a5c7795bf7deb5d7e05 | `f9a764fea8d5c63df6ef9a5c7795bf7deb5d7e05` | [CC0-1.0](https://github.com/r-lib/actions/blob/f9a764fea8d5c63df6ef9a5c7795bf7deb5d7e05/LICENSE) |
| [numpy/numpy](https://github.com/numpy/numpy) | v1.26.4 | `9815c16f449e12915ef35a8255329ba26dacd5c0` | [BSD-3-Clause](https://github.com/numpy/numpy/blob/9815c16f449e12915ef35a8255329ba26dacd5c0/LICENSE.txt) |
| [pandas-dev/pandas](https://github.com/pandas-dev/pandas) | v2.2.3 | `0691c5cf90477d3503834d983f69350f250a6ff7` | [BSD-3-Clause](https://github.com/pandas-dev/pandas/blob/0691c5cf90477d3503834d983f69350f250a6ff7/LICENSE) |
| [scipy/scipy](https://github.com/scipy/scipy) | v1.13.1 | `44e4ebaac992fde33f04638b99629d23973cb9b2` | [BSD-3-Clause](https://github.com/scipy/scipy/blob/44e4ebaac992fde33f04638b99629d23973cb9b2/LICENSE.txt) |

R rows record the inspected upstream default-branch snapshot, which may be development code. **The engine does not install those snapshot commits**: installation uses Bioconductor 3.21. Exact installed versions/licenses are captured in each run's packages.tsv or installed-packages.tsv and sessionInfo.txt. Python packages use pinned release versions corresponding to the listed tags; Actions use the full listed SHAs. Transitive dependencies are installed by the official package managers and are not exhaustively source-audited; inspect runtime license manifests when redistributing.

limma and edgeR are inspected through the Bioconductor GitHub mirrors; authoritative releases and licensing are on [Bioconductor](https://bioconductor.org/packages/3.21/bioc/). Original package authors retain their rights. No upstream source, gene sets or human datasets are vendored. The repo's MIT license applies to original glue only; GPL/LGPL requirements still govern the relevant dependencies. ChIPseeker is an audited optional extension reference, not an installed or tested feature.

The machine-readable record is [upstream-audit.json](../upstream-audit.json). Recheck refs, licenses and runtime compatibility before updating dependencies. A passing synthetic test does not verify every upstream function or data license.
