# Third-party content and licences

We were deliberate about this, because several widely-used clinical sources
prohibit exactly what this project does.

## Software dependencies

| Component | Licence | Use here |
|---|---|---|
| [`AMR` R package](https://amr-for-r.org/) | **GPL-2** | Cohort generation, EUCAST interpretation via `as.sir()`, `antibiogram()`, `wisca()`. Used as a library; not redistributed or modified. |
| LightGBM | MIT | Model training and scoring |
| FastAPI, Uvicorn, pandas, NumPy, scikit-learn | MIT / BSD | API and pipeline |
| IBM Plex Sans Arabic | SIL Open Font License 1.1 | Embedded in `index.html` |

## Clinical reference content

**Included, openly licensed:**

- **EUCAST Clinical Breakpoint Tables v16.1** — free reuse with attribution to
  the EUCAST website, not for resale. Breakpoints reach this repository through
  `AMR::clinical_breakpoints`, filtered to `guideline == "EUCAST"`.
- **WHO AWaRe Antibiotic Book (2022)** and **AWaRe classification (2025)** —
  CC BY-NC-SA 3.0 IGO. Referenced in the guideline knowledge base.
- **CDC** antimicrobial stewardship material — US public domain.
- Saudi resistance-prevalence studies used for calibration — CC BY 4.0,
  cited in `generate_cohort.R`.

**Deliberately excluded:**

- **CLSI M100** — the CLSI copyright policy prohibits use of its materials by
  generative AI developers for training without prior written permission. If
  you extend `AMR::clinical_breakpoints`, keep the CLSI rows filtered out.
  GPL-2 covers the package code, not the upstream CLSI content.
- **IDSA guidelines** — terms of use prohibit reproduction and automated
  scraping. Cite and deep-link only.
- **NICE guidance** — the UK Open Content Licence states its content "cannot be
  used for AI purposes without written permission".
- **AUA guidance** — explicitly prohibits uploading content into AI systems.
- **Saudi MOH National Antimicrobial Therapy Guidelines (2018)** — freely
  downloadable but carries no reuse licence ("© MOH All Rights Reserved").
  Cited and deep-linked, never reproduced.

Downloadable is not the same as licensed.

## Data

All patient data in `data/` is **synthetic**, produced by `generate_cohort.R`.
No real patient record, national identifier, or laboratory result appears
anywhere in this repository. Identifiers are generated with valid Luhn check
digits so they look plausible, and correspond to no real person.
