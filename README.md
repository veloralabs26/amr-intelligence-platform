# AMR Intelligence Platform — working MVP

Antimicrobial resistance decision support for Saudi Arabia. Links a patient's
dispensing history and laboratory susceptibility results to their national
identifier, and predicts which antibiotics will fail **before** they are given.

**[▶ Open the live demo](https://REPLACE_ME.github.io/amr-intelligence-platform/)**
— or clone and open `index.html`. No server, no install, no internet needed.
The trained model is embedded and scores in the browser.

![Decision screen](docs/screenshot-decision.png)

> The laboratory has already called this isolate resistant to ceftriaxone, so the
> screen shows the measured result rather than a model estimate, offers only the
> two agents the lab confirmed susceptible, and lists the seven it excluded —
> labelled as excluded by the laboratory, not by us. The override button is always
> there.

---

## What actually works

| Surface | State |
|---|---|
| Prescriber / pharmacist decision screen | working, Arabic-first RTL |
| Resistance prediction, per patient | trained LightGBM, 52 trees, scores in-browser |
| Explanation of each prediction | counterfactual attribution, per factor |
| Ranked alternatives | lab-confirmed resistant agents excluded by hard rule |
| Override with typed justification | working, always permitted, written to audit |
| Stewardship dashboard | antibiogram heat map + Bayesian empiric coverage with credible intervals |
| Guideline assistant | retrieval with citation, refuses out of scope (7/7 scope tests) |
| Model card | held-out metrics, operating-point table, explicit limitations |
| Audit log | hash-chained, exportable |
| REST API | FastAPI, 7 endpoints, fail-open, idempotent dispense |

---

## Run it

**Demo, zero setup:**
```
open index.html
```

**API:**
```
pip install lightgbm pandas fastapi "uvicorn[standard]"
uvicorn api:app --port 8000     # docs at /docs, app served at /
```

**Rebuild everything from scratch:**
```
Rscript -e 'install.packages("AMR")'
./build_all.sh 6000             # data -> coverage -> model -> app, ~1 min
```

---

## The honest numbers

All measured on **three facilities the model never saw during training**. A random
split would leak facility-level resistance patterns and inflate every figure here.

| Metric | Value |
|---|---|
| AUC, "will this chosen agent fail" — the product's real job | **0.807** |
| AUC, all organism-drug pairs | 0.815 (antibiogram baseline 0.800) |
| Brier score | 0.161 |
| At threshold 0.45 | alerts on **32.9%** of prescriptions, catches **56.1%** of failures, **68.4%** precision |
| Browser scoring vs LightGBM | max abs error **1.3e-06** |

### Three things we measured and did not like

**1. For *choosing* a drug, the model does not beat a plain antibiogram.** We
measured it: pick the agent the model likes best, then ask the lab if it worked.
Model 95.5%, antibiogram average 95.6%. Both beat a fixed empiric protocol by
+40 points. So the model's value is **not** selection — it is warning you that
the choice you already made will fail for this patient. That is where AUC 0.807
applies, and that is what the product does.

**2. We rejected the flattering threshold.** F1 peaks at 0.30, but that alerts on
64% of prescriptions, which is how clinical decision support gets switched off
within a year. We chose 0.45 and published the whole operating-point table in the
model card so anyone can pick differently.

**3. Fixing a data bug made the model look worse, and we kept the fix.** An early
version reported AUC 0.904. Then we found that EUCAST sets some susceptible
breakpoints below the lowest routinely tested dilution — *S. aureus* /
ciprofloxacin is S ≤ 0.0001 — so every susceptible draw was being reinterpreted as
resistant and the antibiogram read 100% resistance for several bug-drug pairs.
Correcting it dropped AUC to 0.807. The 0.904 was measuring an artefact.

---

## Two rules enforced in code, not in documentation

**A laboratory result outranks the model.** If the lab has called an agent I or R
for this patient, the screen says so and shows the MIC, and that agent is never
offered as an alternative regardless of its model score. Excluded agents are
listed explicitly, labelled as excluded by the laboratory rather than by us.

**Fail open.** Every decision path in `api.py` is wrapped. If the model, the
database, or anything else raises, the response is `status="unavailable"` with
`proceed=True` and a degraded-decision audit row. Dispensing never stops because
our service broke. This is a safety trade-off made knowingly: the corresponding
hazard is a missed alert during an outage, and the mitigation is the audit record.

And it never blocks a clinician. A hard warning requires a typed justification and
then permits the order. Those justifications are the audit trail today and the
alert-precision training data later.

---

## Data

No per-patient Saudi susceptibility dataset is publicly downloadable — every real
Saudi source is aggregate-only. So `generate_cohort.R` builds a calibrated
synthetic cohort on top of the `AMR` R package: 6,000 patients, 49,088
isolate-drug results, 6,000 dispense records, in about 20 seconds.

It uses a **latent-phenotype model**. Resistance is not drawn independently per
drug — that emits clinical nonsense like a carbapenem-susceptible,
cephalosporin-resistant *Enterococcus*. Instead it draws a mechanism (ESBL,
carbapenemase, MRSA, VRE, MDR, XDR) conditional on organism and ward, and the
mechanism determines the whole co-resistance pattern. Prior antibiotic exposure is
drawn *before* resistance, as a genuine confounder.

MICs are drawn against real EUCAST 2025 breakpoints, then `AMR::as.sir()`
interprets them and **its** answer is authoritative — so MIC and S/I/R cannot
contradict each other, and the interpretation is defensible because we did not
author it. Urine isolates use EUCAST's UTI-specific breakpoints.

### Calibration against published Saudi figures

| Metric | Generated | Published |
|---|---|---|
| MRSA share, blood | 47.4% | **49.5%** (WHO GLASS Saudi 2023) |
| *E. coli* 3GC-R, outpatient urine | 32.5% | ~30% (Riyadh 2024) |
| *K. pneumoniae* carbapenem-R, ICU | 44% | ~45% |
| *A. baumannii* carbapenem-R, ICU | 81.4% | ~85% (Makkah 2013–2023) |
| VRE among *E. faecium* | 41.1% | ~40% (Abha 2012–2021) |
| Carbapenemase mix | OXA-48 43.9% / NDM 25.6% / KPC 3.6% | **OXA-48 dominant, KPC rare** |

That last row matters. Saudi Arabia is OXA-48 dominant then NDM, with KPC rare —
the opposite of the US and Italian KPC pattern. Getting it wrong is an instant
tell to any Saudi microbiologist.

**One open calibration item:** *E. coli* 3GC-R in blood reads ~37% against a GLASS
target of 52.3%, because resistant draws landing on EUCAST "I" are not counted as
R in that particular report line. Visible in the calibration report.

---

## Licence discipline

Only openly licensed clinical sources are ingested: **WHO AWaRe Antibiotic Book
2022** and AWaRe 2025 (CC BY-NC-SA 3.0 IGO), **EUCAST v16.1** breakpoints (free
reuse with attribution), **CDC** material (US public domain), and Saudi CC BY
papers.

**CLSI M100, IDSA, NICE and AUA are deliberately excluded.** All four prohibit use
of their content in AI systems in their own terms — NICE states it "cannot be used
for AI purposes without written permission"; CLSI's copyright policy names
generative AI training explicitly. Saudi MOH guidelines are cited and deep-linked
only, since they carry no reuse licence.

If you use `AMR::clinical_breakpoints`, filter to `guideline == "EUCAST"`. GPL-2
covers the package code, not the upstream CLSI content.

---

## What is NOT built, and why

- **Alert-relevance model.** The highest-value AI in the real product. It needs a
  corpus of real clinician overrides, which only exists after months of live use.
  We cannot synthesise it honestly, so we did not.
- **LLM answer synthesis.** The guideline surface is retrieval with mandatory
  citation. An LLM belongs on top of it, not instead of it, and not before the
  licence and hallucination controls are real.
- **Outbreak detection.** Would be scan statistics and aberration detection, not
  ML. Worth building; would be wrong to call it AI.
- **Anything regulatory.** No IEC 62304 file, no ISO 14971 risk register, no SFDA
  classification. Those are required before this touches a real patient.

## Not clinically validated

The metrics above validate the **pipeline**, not clinical performance. Real
validation needs real laboratory data and a prospective study. The synthetic-data
badge in the interface is not removable, and should not be removed for screenshots.

---

## Files

```
index.html               the demo — open this (also served by GitHub Pages)
AMR_Platform_MVP.html    identical copy, descriptively named for downloads
api.py                   FastAPI service, fail-open, hash-chained audit
generate_cohort.R        calibrated synthetic cohort generator
wisca_tables.R           antibiogram + Bayesian coverage via AMR::wisca()
build_model.py           training, holdout evaluation, browser export
make_payloads.py         demo cases and dashboard payloads
bundle_app.py            inlines fonts + model + data into one file
build_all.sh             full pipeline
app_template.html        app source before bundling
model/                   trained model, metrics, knowledge base
data/                    generated cohort
BUILD_PLAN.md            the plan this was built from
```


## Screenshots

| Stewardship dashboard | Model card |
|---|---|
| ![dashboard](docs/screenshot-dashboard.png) | ![model card](docs/screenshot-model-card.png) |

Bayesian empiric coverage with 95% credible intervals per ward, a resistance heat
map, and a model card that publishes the full operating-point table rather than
the single flattering number.

---

*Built as a hackathon prototype. Not a medical device. See [NOTICE.md](NOTICE.md)
for third-party licences and the clinical sources we deliberately excluded.*
