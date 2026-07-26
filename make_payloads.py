#!/usr/bin/env python3
"""Assemble demo cases, coverage and surveillance payloads for the app."""
import json, pathlib, pandas as pd
OUT = pathlib.Path('model')
iso = pd.read_csv('data/isolates.csv'); pat = pd.read_csv('data/patients.csv')
h = iso.merge(pat, on='patient_id')
tf = set(json.load(open('model/metrics.json'))['holdout_facilities'])
h = h[h.facility.isin(tf)]

WANT = [("ICU carbapenem-resistant Klebsiella",
         "organism=='K. pneumoniae' and ward=='ICU' and phenotype=='CPE'"),
        ("ICU extensively-resistant Acinetobacter",
         "organism=='A. baumannii' and ward=='ICU' and phenotype=='XDR'"),
        ("Outpatient ESBL E. coli urine",
         "organism=='E. coli' and ward=='Outpatient' and specimen=='Urine' and phenotype=='ESBL'"),
        ("Outpatient susceptible E. coli urine",
         "organism=='E. coli' and ward=='Outpatient' and specimen=='Urine' and phenotype=='wild_type'"),
        ("MRSA bloodstream", "organism=='S. aureus' and phenotype=='MRSA' and specimen=='Blood'"),
        ("Vancomycin-resistant Enterococcus", "organism=='E. faecium' and phenotype=='VRE'")]
cases, seen = [], set()
for label, q in WANT:
    s = h.query(q).drop_duplicates('isolate_id')
    if not len(s): continue
    r = s.iloc[0]
    if r.isolate_id in seen: continue
    seen.add(r.isolate_id)
    panel = iso[iso.isolate_id == r.isolate_id][
        ['antibiotic','sir','mic','mic_interpretable']].to_dict('records')
    panel = [p for p in panel if p['mic_interpretable']]
    cases.append(dict(label=label, isolate_id=r.isolate_id,
        national_id=str(r.national_id), id_type=r.id_type, name=r.full_name,
        age=int(r.age), sex=r.sex, nationality=r.nationality, ward=r.ward,
        specimen=r.specimen, facility=r.facility, region=r.region,
        organism=r.organism, phenotype=r.phenotype,
        carbapenemase=(None if pd.isna(r.carbapenemase) else r.carbapenemase),
        prior_abx_90d=r.prior_abx_90d, date=r.date,
        month=int(pd.to_datetime(r.date).month), panel=panel))
json.dump(cases, open(OUT/'demo_cases.json','w'), ensure_ascii=False, indent=1)

ab = pd.read_csv('model/antibiogram.csv'); wi = pd.read_csv('model/wisca.csv')
json.dump(dict(antibiogram=ab.fillna('').to_dict('records'),
               wisca=wi.fillna('').to_dict('records')),
          open(OUT/'coverage.json','w'), ensure_ascii=False, indent=1)

d = iso[iso.mic_interpretable == True].copy()
d['ns'] = (d.sir != 'S').astype(int)
roll = d.groupby(['organism','antibiotic','ward'])['ns'].agg(['mean','count']).reset_index()
roll = roll[roll['count'] >= 25]
roll['pct'] = (roll['mean']*100).round(1)
json.dump(roll[['organism','antibiotic','ward','pct','count']].to_dict('records'),
          open(OUT/'surveillance.json','w'), indent=1)
print(f"  demo cases {len(cases)} | antibiogram {len(ab)} | wisca {len(wi)} | heat cells {len(roll)}")
