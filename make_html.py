"""Assemble the self-contained browser page: web/template.html + web/engine.js + the cases' web_data.json.

Usage: python make_html.py [web_data.json ...]   (default: results/web_data.json, then results/*/web_data.json)
The first file is the example the page opens with.
"""
import sys
from pathlib import Path
here = Path(__file__).parent
files = [Path(f) for f in sys.argv[1:]] or [here / "results/web_data.json"] + sorted(here.glob("results/*/web_data.json"))
html = (here / "web/template.html").read_text()
engine = (here / "web/engine.js").read_text().replace("if (typeof module", "if (false && typeof module")
data = ("[" + ",".join(f.read_text() for f in files) + "]").replace("</", "<\\/")
html = html.replace("/*__ENGINE__*/", engine).replace("/*__DATA__*/", data)
(here / "viewers/tocsy_only.html").write_text(html)
print("wrote viewers/tocsy_only.html", len(html) // 1024, "kB with", len(files), "example(s):", ", ".join(str(f) for f in files))
