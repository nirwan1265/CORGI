# Third-party notices

## GENECI

CORGI includes native ports derived from code distributed with **GENECI**
(https://github.com/AdrianSeguraOrtiz/GENECI), Copyright (c) 2022 Adrian Segura
Ortiz, distributed under the MIT License. The MIT License permits
redistribution with attribution; the full text is reproduced in `licenses/GENECI-LICENSE`.

Optional MEOMI and NONLINEARODES wrappers are obtained separately using the vendor utility; their upstream source trees are not included in this repository. Existing code attribution is retained.

If you use CORGI in published work, cite GENECI:

> Segura-Ortiz, A., García-Nieto, J., Aldana-Montes, J.F., Navas-Delgado, I.
> GENECI: A novel evolutionary machine learning consensus-based approach for
> the inference of gene regulatory networks. *Computers in Biology and
> Medicine*, 2023.

## Underlying algorithms

Most external algorithm implementations are installed separately; the native ports listed below are included.
Each is installed separately from its own upstream source under its own
license:

| Algorithm | Implementation | Source |
|---|---|---|
| ARACNE, CLR, MRNET, MRNETB | `minet` | Bioconductor |
| BC3NET | `bc3net` | CRAN |
| C3NET | `c3net` | CRAN |
| PCIT | `CeTF` | Bioconductor |
| KBOOST | `KBoost` | Bioconductor |
| LEAP | `LEAP` | CRAN |
| TIGRESS | `tigress` | github.com/jpvert/tigress |
| GENIE3_RF/ET | Native scikit-learn implementation | See `corgi/inference/native/` |
| GRNBOOST2 | Native xgboost implementation | See `corgi/inference/native/` |
| INFERELATOR | `inferelator` | PyPI |
| NONLINEARODES | vendored script + pinned deps | see below |
| MEOMI | vendored source tree | GENECI |

Cite the original algorithm papers for whichever methods you use.

## PCA-CMI, CMI2NI and NARROMI (native ports)

`corgi/inference/native/conditional.py` is a Python port of the authors'
MATLAB code for PCA-CMI (Zhang X. et al. 2012, Bioinformatics 28:98-104) and
CMI2NI (Zhang X. et al. 2015, Nucleic Acids Research 43:e31), and of NARROMI
(Zhang X. et al. 2013, Bioinformatics 29:106-113; corgi/inference/native/narromi.py),
as distributed
with GENECI (MIT License, Copyright (c) Adrián Segura Ortiz;
components/infer_network/PCACMI, CMI2NI, NARROMI). PCA-CMI and CMI2NI reproduce
the MATLAB scores exactly (tests/test_conditional.py).

## RTP-STAR (native port)

`corgi/inference/native/rtpstar.py` is a Python port of RTP-STAR from TuxNet
(TuxNet-MATLAB/RTP-STAR; Spurney R.J. et al. 2020, Plant J 101:716-730).
MIT License, Copyright (c) 2019 Natalie Clark. See `licenses/TuxNet-LICENSE`.
