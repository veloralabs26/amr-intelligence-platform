#!/usr/bin/env python3
"""Inline fonts, model and data into one self-contained HTML file."""
import base64, pathlib
F = pathlib.Path("/tmp/fontpkg/node_modules/@fontsource/ibm-plex-sans-arabic/files")
faces = []
if F.exists():
    for w in (400, 600, 700):
        for sub in ("arabic", "latin", "latin-ext"):
            p = F/f"ibm-plex-sans-arabic-{sub}-{w}-normal.woff2"
            if p.exists():
                faces.append("@font-face{font-family:'PlexAr';font-style:normal;"
                    "font-weight:%d;font-display:swap;src:url(data:font/woff2;base64,%s) "
                    "format('woff2');}" % (w, base64.b64encode(p.read_bytes()).decode()))
h = pathlib.Path('app_template.html').read_text()
for tok, f in [("__FONTS__", None), ("__MODEL__", "model/js_model.json"),
               ("__CASES__", "model/demo_cases.json"), ("__COV__", "model/coverage.json"),
               ("__SURV__", "model/surveillance.json"), ("__METRICS__", "model/metrics.json"),
               ("__KB__", "model/kb.json")]:
    h = h.replace(tok, "\n".join(faces) if f is None else pathlib.Path(f).read_text())
out = pathlib.Path('index.html'); out.write_text(h)
# keep a descriptively named copy for people who download rather than browse
pathlib.Path('AMR_Platform_MVP.html').write_text(h)
print(f"  {out} — {out.stat().st_size/1024:.0f} KB, opens with no server")
