"""Assemble the self-contained browser page: template.html + engine.js + the cases' web_data.json.

Usage: python make_html.py [web_data.json ...]   (default: examples/results/web_data.json, then examples/results/*/web_data.json)
The first file is the example the page opens with.
"""
import sys
from pathlib import Path
here = Path(__file__).resolve().parent; root = here.parents[2]; res = root / "examples/results"
files = [Path(f) for f in sys.argv[1:]] or [res / "web_data.json"] + sorted(res.glob("*/web_data.json"))
html = (here / "template.html").read_text()
engine = (here / "engine.js").read_text().replace("if (typeof module", "if (false && typeof module")
data = ("[" + ",".join(f.read_text() for f in files) + "]").replace("</", "<\\/")
html = html.replace("/*__ENGINE__*/", engine).replace("/*__DATA__*/", data)
(root / "viewers/tocsy_only.html").write_text(html)
print("wrote viewers/tocsy_only.html", len(html) // 1024, "kB with", len(files), "example(s):", ", ".join(str(f) for f in files))
