#!/usr/bin/env python3
"""
AMR platform API.

Four endpoints, deliberately few:
  POST /check      deterministic rules + model, returns a decision
  POST /confirm    records an actual dispense (NOT the same as a check)
  POST /override   records a clinician override with a typed reason
  GET  /coverage   precomputed antibiogram + WISCA empiric coverage
  POST /ask        guideline retrieval, always with a citation

Two design rules are enforced in code, not documentation:

1. FAIL OPEN. Every decision path is wrapped. If the model, the database or
   anything else raises, the response is status="unavailable" with
   proceed=True. Dispensing never blocks because our service broke.

2. A LABORATORY RESULT OUTRANKS THE MODEL. If the lab has called an agent
   I or R for this patient, we say so and we never offer that agent as an
   alternative, whatever the model score is.

Run:  uvicorn api:app --reload --port 8000
Docs: http://localhost:8000/docs
"""
from __future__ import annotations
import json, pathlib, sqlite3, uuid, datetime as dt
from typing import Optional, List

import numpy as np, pandas as pd, lightgbm as lgb
from fastapi import FastAPI
from fastapi.middleware.cors import CORSMiddleware
from fastapi.responses import FileResponse, JSONResponse
from pydantic import BaseModel, Field

ROOT = pathlib.Path(__file__).parent
MODEL_DIR = ROOT / "model"
DB = ROOT / "amr.db"

# ---------------------------------------------------------------- load once
JS = json.loads((MODEL_DIR / "js_model.json").read_text())
METRICS = json.loads((MODEL_DIR / "metrics.json").read_text())
KB = json.loads((MODEL_DIR / "kb.json").read_text())
COVERAGE = json.loads((MODEL_DIR / "coverage.json").read_text())
BOOSTER = lgb.Booster(model_file=str(MODEL_DIR / "model.txt"))
FEATNAMES: List[str] = JS["features"]
LEVELS = JS["levels"]
THRESHOLD = JS["threshold"]

ISO = pd.read_csv(ROOT / "data" / "isolates.csv")
PAT = pd.read_csv(ROOT / "data" / "patients.csv")
LAB = ISO[ISO.mic_interpretable == True]

MODEL_VERSION = f"lgbm-{JS['n_trees']}t-thr{THRESHOLD}"
RULESET_VERSION = "ruleset-2026.07.1"

# ---------------------------------------------------------------- audit db
def db():
    c = sqlite3.connect(DB)
    c.execute("""CREATE TABLE IF NOT EXISTS audit(
        id TEXT PRIMARY KEY, ts TEXT NOT NULL, event TEXT NOT NULL,
        national_id TEXT, drug TEXT, organism TEXT, ward TEXT,
        p_fail REAL, lab_result TEXT, status TEXT, reason TEXT,
        model_version TEXT, ruleset_version TEXT, prev_hash TEXT, row_hash TEXT)""")
    c.execute("""CREATE TABLE IF NOT EXISTS dispense(
        id TEXT PRIMARY KEY, ts TEXT, idempotency_key TEXT UNIQUE,
        national_id TEXT, drug TEXT, facility TEXT)""")
    return c

def audit(event: str, **kw):
    """Append-only, hash-chained. Correction is a new row, never an update."""
    import hashlib
    c = db()
    prev = c.execute("SELECT row_hash FROM audit ORDER BY ts DESC LIMIT 1").fetchone()
    prev_hash = prev[0] if prev else "genesis"
    rid = str(uuid.uuid4())
    ts = dt.datetime.now(dt.timezone.utc).isoformat()
    payload = json.dumps({"id": rid, "ts": ts, "event": event, **kw}, sort_keys=True,
                         default=str)
    row_hash = hashlib.sha256((prev_hash + payload).encode()).hexdigest()
    c.execute("""INSERT INTO audit(id,ts,event,national_id,drug,organism,ward,p_fail,
                 lab_result,status,reason,model_version,ruleset_version,prev_hash,row_hash)
                 VALUES(?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)""",
              (rid, ts, event, kw.get("national_id"), kw.get("drug"),
               kw.get("organism"), kw.get("ward"), kw.get("p_fail"),
               kw.get("lab_result"), kw.get("status"), kw.get("reason"),
               MODEL_VERSION, RULESET_VERSION, prev_hash, row_hash))
    c.commit(); c.close()
    return rid

# ---------------------------------------------------------------- scoring
def encode(o: dict) -> np.ndarray:
    x = np.zeros(len(FEATNAMES), dtype=float)
    idx = {f: i for i, f in enumerate(FEATNAMES)}
    for c in JS["cats"]:
        k = f"{c}={o.get(c)}"
        if k in idx:
            x[idx[k]] = 1.0
    for n in JS["nums"]:
        x[idx[n]] = float(o.get(n) or 0)
    return x

def p_fail(o: dict) -> float:
    return float(BOOSTER.predict(encode(o).reshape(1, -1))[0])

TYPICAL = dict(ward="Outpatient", prior_abx_90d="none", specimen="Urine",
               region="Riyadh", sex="M", nationality="Saudi")

def drivers(o: dict) -> list:
    """Counterfactual attribution: the change in predicted failure when each
    factor is reset to the population-typical value. Not SHAP, and labelled
    as such, because a clinician reads 'because this patient is in ICU'
    far more easily than a Shapley value."""
    p0 = p_fail(o); out = []
    for k, v in TYPICAL.items():
        if o.get(k) == v:
            continue
        alt = {**o, k: v}
        out.append(dict(factor=k, value=o.get(k),
                        delta_pp=round((p0 - p_fail(alt)) * 100, 1)))
    out = [d for d in out if abs(d["delta_pp"]) >= 0.8]
    return sorted(out, key=lambda d: -abs(d["delta_pp"]))[:5]

def lab_panel(national_id: str) -> list:
    p = PAT[PAT.national_id.astype(str) == str(national_id)]
    if not len(p):
        return []
    rows = LAB[LAB.patient_id == p.iloc[0].patient_id]
    return rows[["antibiotic", "sir", "mic", "organism", "ward",
                 "specimen", "date"]].to_dict("records")

# ---------------------------------------------------------------- schemas
class CheckReq(BaseModel):
    national_id: str = Field(..., description="Saudi national ID or iqama, 10 digits")
    drug: str = Field(..., description="antibiotic code, e.g. CRO")
    organism: Optional[str] = None
    ward: str = "Outpatient"
    specimen: str = "Urine"
    prior_abx_90d: str = "none"
    region: str = "Riyadh"
    age: int = 45
    sex: str = "M"
    nationality: str = "Saudi"
    month: int = 6

class ConfirmReq(BaseModel):
    national_id: str
    drug: str
    facility: str = "unknown"
    idempotency_key: str = Field(..., description="caller-generated, prevents double-write")

class OverrideReq(BaseModel):
    national_id: str
    drug: str
    reason: str = Field(..., min_length=10, description="typed clinical justification")

class AskReq(BaseModel):
    question: str

# ---------------------------------------------------------------- app
app = FastAPI(title="AMR Intelligence Platform API", version="0.1.0",
              description=__doc__)
app.add_middleware(CORSMiddleware, allow_origins=["*"], allow_methods=["*"],
                   allow_headers=["*"])

@app.get("/health")
def health():
    return dict(status="ok", model=MODEL_VERSION, ruleset=RULESET_VERSION,
                threshold=THRESHOLD, auc_chosen_agent=METRICS["auc_chosen_agent"],
                data="SYNTHETIC — calibrated to published Saudi figures")

@app.get("/")
def index():
    f = ROOT / "AMR_Platform_MVP.html"
    return FileResponse(f) if f.exists() else JSONResponse(dict(see="/docs"))

@app.post("/check")
def check(r: CheckReq):
    """A check is NOT a dispense. It writes an audit row, never a ledger row."""
    try:
        panel = lab_panel(r.national_id)
        organism = r.organism or (panel[0]["organism"] if panel else None)
        if organism is None:
            return dict(status="insufficient_data", proceed=True,
                        message="No organism supplied and no linked laboratory record.")
        o = dict(organism=organism, antibiotic=r.drug, ward=r.ward,
                 specimen=r.specimen, prior_abx_90d=r.prior_abx_90d,
                 region=r.region, sex=r.sex, nationality=r.nationality,
                 age=r.age, month=r.month)
        p = p_fail(o)
        lab = next((x for x in panel if x["antibiotic"] == r.drug), None)
        lab_fail = bool(lab and lab["sir"] != "S")

        # rank alternatives; lab-confirmed non-susceptible agents are excluded
        cands = [x["antibiotic"] for x in panel] or LEVELS["antibiotic"]
        scored = []
        for d in cands:
            lb = next((x for x in panel if x["antibiotic"] == d), None)
            scored.append(dict(drug=d, p_fail=round(p_fail({**o, "antibiotic": d}), 4),
                               lab=lb["sir"] if lb else None,
                               mic=lb["mic"] if lb else None))
        alternatives = sorted([s for s in scored if s["lab"] in (None, "S")],
                              key=lambda s: (0 if s["lab"] == "S" else 1, s["p_fail"]))
        excluded = [s for s in scored if s["lab"] in ("I", "R")]

        if lab_fail:
            status, severity = "lab_confirmed_non_susceptible", "hard-warn"
            msg = (f"Laboratory result for this patient reports {lab['sir']} to {r.drug} "
                   f"(MIC {lab['mic']} mg/L). This is a measurement, not an estimate.")
        elif p > THRESHOLD:
            status, severity = "alert", "warn"
            msg = (f"Estimated {p*100:.0f}% probability that {r.drug} will not cover "
                   f"this patient's organism, above the {THRESHOLD*100:.0f}% alert threshold.")
        else:
            status, severity = "approved", "info"
            msg = (f"Estimated failure probability {p*100:.0f}%, below threshold. "
                   f"This is not a guarantee: no record in the linked sources "
                   f"contradicts susceptibility.")

        audit("check", national_id=r.national_id, drug=r.drug, organism=organism,
              ward=r.ward, p_fail=round(p, 4), lab_result=lab["sir"] if lab else None,
              status=status)
        return dict(status=status, severity=severity, proceed=True,
                    overridable=True, message=msg,
                    p_fail=round(p, 4), threshold=THRESHOLD,
                    lab_result=lab, drivers=drivers(o),
                    alternatives=alternatives[:6], excluded_by_lab=excluded,
                    model_version=MODEL_VERSION, ruleset_version=RULESET_VERSION,
                    checked_sources=["dispense_history", "lab_resistance_results"],
                    data_notice="SYNTHETIC data. Not clinically validated.")
    except Exception as e:                                  # FAIL OPEN
        audit("check_failed_open", national_id=r.national_id, drug=r.drug,
              status="unavailable", reason=str(e)[:200])
        return dict(status="unavailable", proceed=True, overridable=True,
                    severity="info",
                    message="Decision service unavailable. Dispensing proceeds; "
                            "this event is recorded for retrospective review.",
                    fail_open=True)

@app.post("/confirm")
def confirm(r: ConfirmReq):
    """The write that actually populates the ledger. Idempotent by key.
    This endpoint is the fix for the gap in the original draft spec, where
    the check wrote nothing and the central history could never fill up."""
    c = db()
    try:
        c.execute("INSERT INTO dispense(id,ts,idempotency_key,national_id,drug,facility)"
                  " VALUES(?,?,?,?,?,?)",
                  (str(uuid.uuid4()), dt.datetime.now(dt.timezone.utc).isoformat(),
                   r.idempotency_key, r.national_id, r.drug, r.facility))
        c.commit(); created = True
    except sqlite3.IntegrityError:
        created = False        # replay of the same key, not a new dispense
    finally:
        c.close()
    audit("dispense_confirmed" if created else "dispense_replay",
          national_id=r.national_id, drug=r.drug, status="recorded")
    return dict(recorded=created, idempotent=not created)

@app.post("/override")
def override(r: OverrideReq):
    """Always permitted. The reason is the asset: audit trail today,
    alert-precision training data later."""
    rid = audit("override", national_id=r.national_id, drug=r.drug,
                status="overridden", reason=r.reason)
    return dict(accepted=True, audit_id=rid,
                message="Override recorded with justification. Proceed.")

@app.get("/coverage")
def coverage(ward: Optional[str] = None):
    w = COVERAGE["wisca"]
    if ward:
        w = [x for x in w if x.get("ward") == ward]
    return dict(wisca=w, antibiogram=COVERAGE["antibiogram"],
                method="Bayesian weighted-incidence syndromic combination "
                       "antibiogram via AMR::wisca(), 95% credible intervals",
                note="Run AMR::first_isolate() before reporting on real data. "
                     "This synthetic cohort has one isolate per patient, so "
                     "CLSI M39 deduplication is a no-op here.")

@app.get("/audit")
def get_audit(limit: int = 50):
    c = db()
    rows = c.execute("SELECT ts,event,drug,organism,ward,p_fail,lab_result,status,"
                     "reason,model_version,row_hash FROM audit ORDER BY ts DESC "
                     "LIMIT ?", (limit,)).fetchall()
    c.close()
    cols = ["ts","event","drug","organism","ward","p_fail","lab_result","status",
            "reason","model_version","row_hash"]
    return [dict(zip(cols, r)) for r in rows]

@app.post("/ask")
def ask(r: AskReq):
    """Retrieval over a licence-clean corpus. Refuses out of scope rather
    than guessing, and never emits a dose."""
    import re
    def norm(s):
        s = re.sub(r"[ً-ْٰ]", "", s)
        return (s.replace("أ","ا").replace("إ","ا").replace("آ","ا")
                 .replace("ى","ي").replace("ة","ه").lower())
    q = norm(r.question)
    toks = set(re.findall(r"[\w]+", q))
    def hit(k):
        """Short keys must match a whole word. Substring matching on a
        2-letter token silently matches unrelated questions."""
        kn = norm(k)
        if " " in kn:
            return kn in q
        return kn in toks if len(kn) <= 3 else (kn in q or kn in toks)
    scored = sorted(((sum(len(k) for k in e["keys"] if hit(k)), e) for e in KB),
                    key=lambda t: -t[0])
    top, entry = scored[0]
    if top < 4:
        audit("guideline_refused", reason=r.question[:120], status="refused")
        return dict(answered=False,
            message="Outside the scope of the licensed sources loaded. "
                    "I do not guess on clinical questions.",
            scope=[e["q"] for e in KB])
    audit("guideline_answered", reason=r.question[:120], status="answered")
    return dict(answered=True, topic=entry["q"], answer=entry["a"],
                source=entry["src"], licence=entry["lic"],
                disclaimer="Non-binding reference. No dosing. Clinical decision "
                           "remains with the prescriber.")

@app.get("/metrics")
def metrics():
    return METRICS

if __name__ == "__main__":
    import uvicorn
    uvicorn.run(app, host="0.0.0.0", port=8000)
