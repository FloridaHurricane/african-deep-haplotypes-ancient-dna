#!/usr/bin/env python3
"""Build paper4.pdf from paper4.md (Markdown -> HTML -> headless Chrome), matching Paper 3 layout."""
import os, re, subprocess
import markdown

HERE = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(HERE, "paper4.md")).read()
body = markdown.markdown(src, extensions=["tables", "sane_lists"])
body = re.sub(r"(</p>\s*)<p><strong>(Figure \d\.)</strong>", r"\1<p class=\"caption\"><strong>\2</strong>", body)
body = re.sub(r"(<p><strong>Table \d+\.</strong>.*?</p>\s*<table>.*?</table>)", r"<div class=\"table-block\">\1</div>", body, flags=re.S)

css = """
@page { size: Letter; margin: 0.80in 0.80in 0.85in 0.80in; }
html { -webkit-print-color-adjust: exact; print-color-adjust: exact; }
body { font-family: 'Tinos', 'Times New Roman', serif; font-size: 10.4pt; line-height: 1.40; color: #1b1b1b; }
h1 { font-size: 18pt; line-height: 1.2; margin: 0 0 10px 0; color: #111; }
h2 { font-size: 14.5pt; color: #1f4e79; margin: 18px 0 7px 0; page-break-after: avoid; }
h3 { font-size: 11.6pt; color: #1f4e79; margin: 13px 0 5px 0; page-break-after: avoid; }
p { margin: 0 0 7.5px 0; text-align: justify; hyphens: auto; }
ul, ol { margin: 0 0 8px 0; padding-left: 20px; }
li { margin-bottom: 3.5px; text-align: justify; }
hr { border: 0; border-top: 1.2px solid #1f4e79; margin: 10px 0; }
code { font-family: 'DejaVu Sans Mono', monospace; font-size: 8.6pt; background: #f1f3f5; padding: 0 2px; border-radius: 2px; }
a { color: #1f4e79; text-decoration: none; }
img { display: block; max-width: 100%; margin: 10px auto 4px auto; page-break-inside: avoid; }
p.caption { font-size: 9.1pt; line-height: 1.33; margin-bottom: 11px; text-align: justify; }
table { border-collapse: collapse; width: 100%; margin: 5px 0 11px 0; font-size: 7.9pt; page-break-inside: avoid; }
th { background: #e8eef4; border-bottom: 1.2px solid #1f4e79; border-top: 1.2px solid #1f4e79; padding: 3px 3.5px; text-align: center; }
td { border-bottom: 0.6px solid #c9d3dc; padding: 2.8px 3.5px; text-align: center; vertical-align: top; }
td:first-child, th:first-child { text-align: left; }
sub, sup { font-size: 74%; }
.table-block { page-break-inside: avoid; break-inside: avoid; margin: 6px 0 10px 0; }
.table-block p { margin-bottom: 4px; font-size: 9.3pt; }
.abstract { background: #f3f6f9; border-left: 3px solid #9db8d2; padding: 8px 12px; margin-bottom: 8px; }
.abstract p { margin: 0; font-size: 9.9pt; }
.refs ol { padding-left: 22px; }
.refs li { font-size: 9.1pt; margin-bottom: 2.5px; text-align: left; }
"""

m = re.search(r'(<h2>Abstract</h2>\s*)(.*?)(\s*<hr />)', body, flags=re.S)
if m:
    body = body[:m.start()] + m.group(1) + '<div class="abstract">' + m.group(2) + '</div>' + m.group(3) + body[m.end():]
m = re.search(r'<h2>6\. References</h2>', body)
if m:
    body = body[:m.end()] + '<div class="refs">' + body[m.end():] + '</div>'

html = f"<!DOCTYPE html><html><head><meta charset='utf-8'><title>Paper 4</title><style>{css}</style></head><body>{body}</body></html>"
open(os.path.join(HERE, "paper4.html"), "w").write(html)
out = os.path.join(HERE, "paper4.pdf")
subprocess.run([
    "google-chrome", "--headless=new", "--disable-gpu", "--no-sandbox",
    "--no-pdf-header-footer", f"--print-to-pdf={out}",
    "file://" + os.path.join(HERE, "paper4.html")
], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
print("built", out)
