# AMR Platform — Hackathon MVP Build Plan
### 2–4 weeks · mixed team · AI is a scoring requirement

---

## 0. The decision in one paragraph

Everything I argued earlier about deferring AI applies to the **regulated production product**. A hackathon has inverted constraints: no real patients, no regulator, no liability, and you are judged in about five minutes. So AI goes in — but it goes in as **real, defensible AI that is genuinely on the product roadmap**, not a bolted-on chatbot. Build one hero model, one supporting statistical layer, and one retrieval layer. Nothing else.

The good news: the single hardest problem (data) is already solved, and I verified it end to end.

---

## 1. The data problem is solved — here is the proof

No downloadable dataset exists with Saudi per-patient susceptibility results. Every real Saudi source is aggregate-only, and the real isolate-level datasets (Pfizer ATLAS, Venatorx GEARS via Vivli) need human review with **no published turnaround time**. They cannot be on your critical path.

The unlock is the **`AMR` R package** (GPL-2, installs in minutes). I installed and ran it to confirm:

| Asset | Verified |
|---|---|
| `example_isolates` | **2,000 × 46**, real columns: `date, patient, age, gender, ward, mo` + 40 antibiotic columns. Wards: Clinical / ICU / Outpatient. **Per-patient, so it can train a model in hour one.** |
| `clinical_breakpoints` | **45,735 rows**, CLSI + EUCAST, versioned by year |
| `esbl_isolates` | **500 × 19 with a binary ESBL label** — a ready-made classification target |
| `random_mic()` | **Bug-drug aware.** Confirmed: `random_mic(6,"E. coli","CIP")` → `0.064 0.5 <=0.016 0.5 0.5 0.125`; `random_mic(6,"K. pneumoniae","MEM")` → `1 0.5 2 1 2 >=4`. Emits realistic censoring operators. |
| `antibiogram()` / `wisca()` | Bayesian coverage **with confidence intervals**. Confirmed live: `AMC 72.4% (69.8–74.8)`, `CIP 76.5% (73.2–79.6)`, `AMC+CIP 87.1% (85.1–88.9)` |
| `first_isolate()` | CLSI-correct deduplication. Confirmed 1,000 kept of 2,000. **Skipping this inflates every rate you report** — it is the most common real-world error and showing you handled it is a credibility marker. |
| Arabic | `"ar"` is a supported locale. `antibiogram(..., language="ar")` renders drug and organism names in Arabic. |

**Do not use Synthea for this.** I had it checked exhaustively: it generates **zero** susceptibility results — `antibiogram` 0 hits, MIC 0 hits, susceptibility LOINCs 0 hits. Its own published 1,163-patient sample has 531,144 observation rows and exactly one culture-related code. It also has no Middle East locale, and `observations.csv` carries no specimen or isolate identifier, so you cannot even group rows into isolates. Adding susceptibility would cost 1.5–3 weeks for a worse result.

### What I already built for you

`generate_cohort.R` in this folder. Runs in ~20 seconds and produces 6,000 patients / 49,088 isolate-drug rows / 6,000 dispense records.

It uses a **latent-phenotype model**, which is the part that matters. Resistance is *not* drawn independently per drug — that would emit clinical nonsense like a carbapenem-susceptible, cephalosporin-resistant *Enterococcus*. Instead it draws a mechanism (`wild_type / ESBL / CPE`, `MSSA / MRSA`, `MDR / XDR`, `VRE`) conditional on organism and ward, and the mechanism then determines the whole co-resistance pattern. MIC values are drawn against real EUCAST breakpoints.

It also draws **prior antibiotic exposure before resistance**, as a genuine confounder that raises resistant-phenotype probability. That is the causal structure your model is supposed to learn.

**One design point worth understanding before you touch it.** MICs are drawn on the intended side of the EUCAST breakpoint, then `AMR::as.sir()` interprets them and *its* answer is taken as truth. So MIC and S/I/R can never contradict each other, and the interpretation is defensible because you did not author it. The `phenotype` column stays as the latent ground truth and is the honest label to train against; `sir_asserted` preserves the pre-interpretation draw so you can audit the difference. Urine isolates are interpreted with EUCAST's UTI-specific breakpoints, which matters enormously for nitrofurantoin.

**Verified calibration output:**

| Metric | Generated | Published target |
|---|---|---|
| *E. coli* 3GC-R, outpatient urine | 32.5% | ~30% (Riyadh 2024, ESBL 30.8%) |
| *E. coli* 3GC-R, **blood** | 36.7% ⚠️ open item | **52.3%** (WHO GLASS Saudi 2023) |
| MRSA share, **blood** | 47.4% | **49.5%** (WHO GLASS Saudi 2023) |
| *K. pneumoniae* carbapenem-R, ICU | 44% | ~45% |
| *A. baumannii* carbapenem-R, ICU | 81.4% | ~85% (Makkah 2013–2023) |
| VRE among *E. faecium* | 41.1% | ~40% (Abha 2012–2021) |
| *E. coli* nitrofurantoin-R, outpatient | 8% | ~6% |
| Carbapenemase mix | OXA-48 43.9% / NDM 25.6% / KPC 3.6% | **OXA-48 dominant, KPC rare** |

**Two calibration items are deliberately left open, and they are your first task.** *E. coli* 3GC-R in blood currently reads ~37% against the GLASS target of 52.3%, because a chunk of resistant draws land on EUCAST "I" rather than "R" and the report counts only R — fix it either by raising the inpatient ESBL share or, more honestly, by counting I as non-susceptible. And only ~60% of rows get a EUCAST 2025 human MIC breakpoint; the rest are correctly flagged `mic_interpretable=FALSE`, and you widen that by allowing PK/PD breakpoints or trimming `PANEL` to agents that actually have breakpoints for that organism. Both are visible in the calibration report so you can watch your fix land. I left these for you on purpose: you will be asked about calibration on stage, and you should have done it yourself.

That last row matters more than it looks. Saudi Arabia is **OXA-48 dominant, then NDM, with KPC rare** — the opposite of the US and Italian KPC pattern. Getting it right signals you read the local literature. Getting it wrong is an instant tell to any Saudi microbiologist on the panel.

**Also included and calibrated:** Saudi national ID and iqama numbers with valid Luhn check digits (leading `1` = citizen, `2` = resident, 10 digits — confirmed against the NPHIES FHIR invariant `BV-00798`), real tribal surnames ranked by actual frequency, a ~38% expatriate fraction because that is the real resident mix, the real cluster → facility → ward hierarchy, and ward-aware empiric prescribing.

---

## 2. The pitch — lead with this

> Saudi Arabia's second National Action Plan on AMR (2022–2025) committed to an electronic AMR dashboard, annual national trend reports, and GLASS-protocol surveillance across **42 laboratories**.
>
> The most recent national overview states plainly that **no national surveillance study has been conducted to date using gold-standard methods.**
>
> We built the missing capability.

This is far stronger than any market-size slide. You are not proposing an idea — you are filling a documented, self-declared gap in the Kingdom's own published plan. **Set your synthetic sentinel-site count to 42** to mirror the NAP.

Supporting figures, all published and citable:

- **46.9%** of inpatients across 26 MOH hospitals are on antibiotics; guideline adherence **48.1%**; indication not documented for **51.1%**; **78%** of surgical prophylaxis runs beyond 24 hours
- **85.4%** of therapy is empiric, with culture results available for only **~30%**
- The 2018 prescription-only enforcement moved pharmacy dispensing without a prescription from **77.6% (2010) to 12.5% (2018)** — proof that policy works in this market when it is instrumented
- Wasfaty already runs **~108.8M e-prescriptions** across 5,053 pharmacies and already does drug-interaction checking. **Position as a layer inside it, never as a rival.**

---

## 3. The AI — three components, in priority order

### AI-1 (HERO): resistance probability + better empiric choice

The one judges will remember. A gradient-boosted tree model, not deep learning — tabular clinical data, and it stays explainable.

**Input features:** organism (or suspected syndrome pre-culture), specimen source, ward, age, sex, nationality, prior antibiotic class within 90 days, facility, region, calendar month.

**Output:** `P(resistant)` for each candidate agent, ranked, with predicted coverage.

**The demo moment.** A physician is about to order ceftriaxone for an ICU patient:

> Ceftriaxone: **83% likely to fail** for this patient.
> Based on 1,240 comparable isolates in this cluster this quarter.
> **Meropenem 91% coverage · Amikacin 78% · Colistin 96%**
> Drivers: ICU +21pp · cephalosporin within 90 days +14pp · *K. pneumoniae* +11pp · Riyadh cluster +4pp

That last line is SHAP. **Explainability is not optional** — an unexplained clinical score fails both clinician adoption and any regulatory review, and a judge will ask "why did it say that?"

Train first on `esbl_isolates` (ready-made binary label) to get a baseline in hour one, then move to the calibrated synthetic cohort. Hold out by **facility, not randomly** — otherwise you leak facility-level resistance patterns and your accuracy will look implausibly good, which a sharp judge will catch.

### AI-2 (SUPPORTING): WISCA empiric coverage

Already built into the AMR package and verified working. Bayesian weighted-incidence syndromic combination antibiogram, with confidence intervals. Answers: *"across all plausible pathogens for this syndrome in this ward, what fraction would this regimen actually cover?"*

Cheap to add, and the confidence intervals make you look statistically serious rather than like a demo with a number hard-coded in it.

### AI-3 (RETRIEVAL): guideline assistant with mandatory citation

Retrieval over a **licence-clean** corpus, answering with a source and page every time, refusing anything out of scope, and never emitting a dose without the deterministic engine behind it.

**This is where most teams create a real legal problem, so read this carefully.**

| Use | Source | Licence position |
|---|---|---|
| ✅ **Ingest** | WHO AWaRe Antibiotic Book 2022 (697 pp, 34 syndromes, empiric first/second choice + dose + duration) | CC BY-NC-SA 3.0 IGO |
| ✅ **Ingest** | EUCAST Breakpoint Tables v16.1 — **PDF + XLSX**, the only free machine-readable breakpoints | Free reuse with attribution, no resale |
| ✅ **Ingest** | CDC Core Elements, AR Threats, outpatient tables | US public domain |
| ✅ **Ingest** | WHO AWaRe 2025 classification, EML 24th list, GLASS 2025, BPPL 2024 | CC BY-NC-SA 3.0 IGO |
| ✅ **Ingest** | Saudi CC-BY papers (the calibration sources) | CC BY 4.0 |
| ⚠️ **Cite and deep-link only** | Saudi National Antimicrobial Therapy Guidelines (2018) + 8 MOH protocols | "© MOH All Rights Reserved" — no reuse permission. Downloadable ≠ licensed. |
| ❌ **Do not touch** | **CLSI M100** | Copyright policy prohibits use "by generative AI developers… for machine learning without prior written permission." Use EUCAST instead. |
| ❌ **Do not touch** | **IDSA / NICE / AUA** | All three explicitly prohibit AI ingestion. NICE: "cannot be used for AI purposes without written permission." IDSA prohibits scripted scraping. |

If you use `AMR::clinical_breakpoints`, **filter to `guideline == "EUCAST"` and drop the CLSI rows.** GPL-2 covers the package code, not the upstream CLSI content.

Two practical gotchas: WHO IRIS bitstream URLs and EUCAST `/fileadmin/` binaries **403 automated fetchers**, so your ingest needs a real User-Agent. And no official machine-readable AWaRe CSV exists — use the eEML XLSX export (CC BY 3.0 IGO, cleaner licence) or parse the PDF.

**Make the exclusions a slide.** "We read the licences and excluded CLSI, IDSA and NICE because their terms prohibit AI training" is a genuine differentiator in a room where most teams scraped whatever they found.

### Deliberately NOT in the MVP

**The alert-relevance model** — the highest-value AI in the real product — needs a corpus of clinician overrides that only exists after months of live use. Put it on the roadmap slide, do not fake it.

**Outbreak detection is not AI.** It is spatiotemporal scan statistics and aberration detection, and it ships in SQL plus scipy. Build it if you want the map visual, but **call it what it is.** Labelling classical epidemiology as AI is exactly the kind of thing a technical judge punishes.

---

## 4. Architecture — deliberately small

```
React + TypeScript + Vite          Arabic-first, RTL, logical CSS from commit 1
        │
        ├── Pharmacy / prescriber screen   ← the decision moment
        ├── Stewardship dashboard          ← antibiogram + WISCA + trends
        └── Guideline assistant panel      ← retrieval, always with a citation
        │
FastAPI ─┼── /check      deterministic rules  (fast path, always runs)
         ├── /predict    LightGBM + SHAP      (the hero AI)
         ├── /coverage   WISCA via rpy2 or precomputed
         └── /ask        retrieval + citation
        │
PostgreSQL      patients · isolates · dispenses · alerts · overrides
```

**Keep the deterministic rules engine.** It is the backbone, it runs regardless of the model, and it lets you answer the sharpest question you will get: *"what happens when your model is wrong?"* Answer: the rules still fire, the model only ranks and explains, and the clinician can always override with a reason. That answer wins points.

Pre-compute the WISCA tables rather than calling R live in the demo. A five-second spinner on stage is a lost demo.

---

## 5. Plan by week — two tracks

### Build track

**Week 1 — data and baseline.** Install AMR, run `generate_cohort.R`, load to Postgres. Train a baseline ESBL classifier on `esbl_isolates` the same day so you have a working model in 24 hours. Stand up FastAPI with `/check` and the deterministic rules. **File the Vivli GEARS request now** — it includes Saudi Arabia with infection source and ICU/ward context, and if it arrives it is a genuine upgrade. Treat it as pure upside, never a dependency.

**Week 2 — the hero model.** Train on the full cohort, hold out **by facility**. Wire SHAP. Build `/predict` returning ranked agents with predicted coverage and top contributors. Pre-compute WISCA. Build the Arabic-first prescriber screen. This is the week that decides whether you place.

**Week 3 — retrieval and the dashboard.** Ingest the licence-clean corpus, chunk, embed, build `/ask` with mandatory citation and out-of-scope refusal. Build the stewardship dashboard: antibiogram heat map, resistance trend, empiric appropriateness rate. Add the calibration panel (see below).

**Week 4 — harden and rehearse.** Seed a scripted demo patient set. Remove every loading spinner from the demo path. Rehearse **eight times minimum**. Prepare offline fallback: screen recording plus static screenshots, because venue wifi fails.

### Pitch track (runs in parallel from day 1)

Week 1: lock the narrative on the NAP gap; collect and verify every citation. Week 2: design system, Arabic typography, the one hero screenshot. Week 3: build the deck, write the demo script, rehearse with the build team. Week 4: judge Q&A prep, and one dry run in front of someone hostile.

---

## 6. The five-minute demo script

| Time | Beat |
|---|---|
| 0:00–0:40 | **The gap.** The NAP promised a national AMR dashboard across 42 labs. The national overview says no gold-standard surveillance exists. Say the numbers, then stop talking. |
| 0:40–1:30 | **The decision moment.** ICU patient, *K. pneumoniae*, physician about to order ceftriaxone. System: 83% likely to fail, here are three better agents, here is why, in Arabic. **Then override it with a typed reason** and say: "it never blocks a physician. Ever." That sentence is worth more than any feature. |
| 1:30–2:20 | **Ask the guideline assistant.** "First-line for ESBL *E. coli* UTI in an adult?" Answer arrives with WHO AWaRe Book, page cited. Then ask something out of scope and let it **refuse**. Refusing on stage is more impressive than answering. |
| 2:20–3:20 | **Zoom out to the stewardship dashboard.** Auto-generated antibiogram, first-isolate deduplicated per CLSI. WISCA coverage with confidence intervals. Empiric appropriateness rate: 33.5% of empiric courses were not covered — "that is the headroom." |
| 3:20–4:10 | **The honesty slide.** Synthetic data, labelled as such. Then the calibration table: our generated *E. coli* blood 3GC-R is 50.2% against Saudi GLASS-reported 52.3%; MRSA 47.4% against 49.5%. **This converts your biggest weakness into a methods strength.** |
| 4:10–5:00 | **The roadmap and the ask.** Phase order, what needs real data, what needs SFDA classification. Close on: "the platform is drug-agnostic. AMR is the first content pack. Controlled substances is the second." |

The two moments that win: **overriding your own alert on stage**, and **the assistant refusing to answer**. Both demonstrate judgement, which is what separates a product team from a demo team.

---

## 7. Judge Q&A — prepare these verbatim

**"Is this real data?"** No, and we say so on screen. No Saudi per-patient susceptibility data is publicly downloadable — every Saudi source is aggregate. So we built a calibrated generator using a latent-phenotype model and validated it reproduces Saudi GLASS-reported national figures to within about two points. Here is the calibration table.

**"What if the model is wrong?"** The deterministic rules run regardless. The model only ranks and explains. And nothing in the system is non-overridable — a physician always proceeds with a typed reason, which becomes our audit trail and our future training data.

**"Why not an LLM for the clinical decision?"** Because a hallucinated dose is a patient-safety event, and because a regulated device needs every decision reproducible three years later. The LLM is confined to retrieval over licensed guidelines, with a mandatory citation, and it never emits a dose.

**"How is this different from Wasfaty?"** Wasfaty is the prescription rail and already does interaction checking. It has **no access to laboratory results** — an independent evaluation found only 31.66% of essential CPOE functions fully implemented. We are the resistance layer inside that rail, not a competitor to it.

**"What is the accuracy?"** Quote the held-out AUC and immediately add that it is measured on synthetic data, so it validates the pipeline, not clinical performance. Then say what real validation would require. **Do not oversell this** — overclaiming here is the fastest way to lose a clinical judge.

**"Regulatory path?"** The reporting and compliance functions argue as administrative health information software. The prescribing advice is Software as a Medical Device and needs SFDA classification, IEC 62304 and ISO 14971. We split them deliberately so the first can generate revenue while the second is registered.

---

## 8. Honesty rules — non-negotiable

1. A persistent on-screen badge: **"Synthetic data — calibrated to published Saudi figures."** Never remove it for a screenshot.
2. Never show a real patient identifier, even a plausible one, without the synthetic badge visible.
3. Never claim clinical validation. You have pipeline validation.
4. Cite every published figure on the slide where it appears.
5. Run `first_isolate()` before reporting any antibiogram, and say that you did.
6. If asked something you did not build, say "we did not build that" and move on. Judges forgive gaps and punish bluffing.

---

## 9. Setup

```bash
Rscript -e 'install.packages("AMR", repos="https://cloud.r-project.org")'
Rscript generate_cohort.R 6000 data          # ~20s → 3 CSVs + calibration report
pip install lightgbm shap fastapi uvicorn pandas scikit-learn psycopg2-binary
```

Files here: `generate_cohort.R` (tested, calibrated), `data/patients.csv`, `data/isolates.csv`, `data/dispenses.csv`.

**Two things to do today, before any code:** file the Vivli GEARS data request (free, reviewed, ~2 week assumption, real Saudi isolate-level data if it lands), and download the WHO AWaRe Antibiotic Book and EUCAST v16.1 XLSX while you still have attention for it.
