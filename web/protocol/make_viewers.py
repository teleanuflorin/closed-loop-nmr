"""viewers/data/*.json + template.html + engine.js -> one self-contained page per case (viewers/<id>.html) and viewers/index.html.

    python web/protocol/make_viewers.py
"""
import html, json, re
from pathlib import Path
here = Path(__file__).resolve().parent; out = here.parents[1] / "viewers"
page, engine, index = (here / "template.html").read_text(), (here / "engine.js").read_text(), (here / "index_template.html").read_text(); cards = []
for f in sorted((out / "data").glob("*.json"), key=lambda f: (f.stem != "taxane-004", f.stem)):
    t = f.read_text(); D = json.loads(t); name = f.stem + ".html"
    (out / name).write_text(page.replace("__TITLE__", html.escape(D["id"]) + " step by step").replace("/*__ENGINE__*/", engine).replace("/*__DATA__*/", t.replace("</", "<\\/")))
    r = D["runs"][0]; tr = D["cands"][D["truth"]]["cls"]; p = sum(v for v, c in zip(r["steps"][-1]["p"], D["cands"]) if c["cls"] == tr); n = [s["stage"] for s in r["steps"]]
    mol = "".join(f'<div><div class="mol">{c["svg"]}</div><span style="color:{c["color"]}"><b>{c["name"]}</b></span> {c["votes"]} votes{", reported" if k == tr else ""}</div>' for k, c in enumerate(D["cons"]))
    m = r["steps"][-1]["time_s"]; outcome = f"{D['cons'][tr]['name']} at {'over 0.999' if p > .999 else f'{p:.3f}'}" if p >= .99 else f"open, {D['cons'][tr]['name']} at {p:.2f}"
    cards.append(f'<a class="case" href="{name}"><h2>{html.escape(D["id"])}: {html.escape(D["title"])}</h2><div class="mols">{mol}</div><p>{n.count("T")} TOCSY, {n.count("N")} NOESY, {m / 60:.1f} min: {outcome}</p></a>'); print(name, round((out / name).stat().st_size / 1e6, 2), "MB")
(out / "index.html").write_text(index.replace("<!--CASES-->", "\n".join(cards)))
