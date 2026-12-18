#!/usr/bin/env python3
"""Genera SWaveShape_FRESCO.pdf (HTML -> PDF con Chrome headless)."""
import base64
import os
import subprocess

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def img(name, width="100%"):
    p = os.path.join(HERE, "figs", name)
    if not os.path.exists(p):
        return f"<p><i>(falta {name})</i></p>"
    b = base64.b64encode(open(p, "rb").read()).decode()
    return f'<img src="data:image/png;base64,{b}" style="width:{width}">'


def results_table():
    p = os.path.join(HERE, "shapes", "fit_results.txt")
    rows = []
    for l in open(p):
        if l.startswith("#") or not l.strip():
            continue
        t = l.replace("|", " ").split()
        rows.append(t)
    h = ("<table><tr><th>run</th><th>&sigma;<sub>tot</sub> [mb]</th><th>E<sub>pico</sub> [MeV]</th>"
         "<th>FWHM [MeV]</th><th>A: E<sub>0</sub></th><th>A: g</th><th>A: E<sub>x,r</sub></th>"
         "<th>A: &Gamma;<sub>0</sub></th><th>A: rms</th><th>B: a [fm]</th><th>B: r<sub>0</sub> [fm]</th>"
         "<th>B: rms</th><th>pozo: a [fm]</th><th>pozo: r<sub>0</sub> [fm]</th>"
         "<th>A(E&lt;1.5): E<sub>0</sub></th><th>A(E&lt;1.5): g</th><th>A(E&lt;1.5): rms</th><th>B(E&lt;1.5): rms</th></tr>")
    for r in rows:
        h += "<tr>" + "".join(f"<td>{v}</td>" for v in r) + "</tr>"
    return h + "</table>"


def main():
    body = open(os.path.join(HERE, "scripts", "report_body.html")).read()
    body = body.replace("@@TABLE@@", results_table())
    body = body.replace("@@TIME@@", "7 min")
    for name in ("validation_Mario.png", "BWL1_vs_Mario.png", "shapes.png", "BWL0_vs_FRESCO.png", "fits.png",
                 "fits_threshold.png", "isc_check.png"):
        body = body.replace(f"@@{name}@@", img(name))
    html = f"""<!DOCTYPE html><html lang="es"><head><meta charset="utf-8">
<title>Forma de la s-wave en 7Li(d,p)8Li con bines de FRESCO</title>
<style>
@page {{ size: A4; margin: 18mm 16mm; }}
body {{ font-family: 'DejaVu Serif', Georgia, serif; font-size: 10.5pt; line-height: 1.42; color: #111; }}
h1 {{ font-size: 17pt; margin-bottom: 2pt; }}
h2 {{ font-size: 13pt; margin-top: 16pt; border-bottom: 1px solid #999; padding-bottom: 2pt; }}
h3 {{ font-size: 11pt; margin-top: 10pt; }}
.sub {{ color: #555; margin-top: 0; }}
code, pre {{ font-family: 'DejaVu Sans Mono', monospace; font-size: 8.8pt; }}
pre {{ background: #f4f4f4; padding: 6pt 8pt; border-left: 3px solid #bbb; white-space: pre-wrap; }}
.eq {{ text-align: center; margin: 8pt 0; font-size: 11.5pt; }}
table {{ border-collapse: collapse; font-size: 7.6pt; margin: 6pt 0; width: 100%; }}
th, td {{ border: 1px solid #aaa; padding: 2pt 3pt; text-align: center; }}
th {{ background: #eee; }}
.note {{ background: #fff6e0; border-left: 3px solid #e0a000; padding: 5pt 8pt; }}
figure {{ margin: 8pt 0; page-break-inside: avoid; }}
figcaption {{ font-size: 9pt; color: #333; }}
</style></head><body>{body}</body></html>"""
    hp = os.path.join(HERE, "figs", "report.html")
    open(hp, "w").write(html)
    pdf = os.path.join(HERE, "SWaveShape_FRESCO.pdf")
    subprocess.run(["google-chrome", "--headless", "--disable-gpu", "--no-pdf-header-footer",
                    f"--print-to-pdf={pdf}", "file://" + hp], check=True,
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    print("escrito", pdf)


if __name__ == "__main__":
    main()
