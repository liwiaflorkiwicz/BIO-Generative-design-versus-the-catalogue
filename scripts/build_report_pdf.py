"""Render a Markdown document to a PDF.

    python scripts/build_report_pdf.py                      # report/REPORT.md
    python scripts/build_report_pdf.py report/CHECKPOINT.md

Markdown -> styled HTML (python-markdown) -> PDF (headless Chrome). Chrome is
used because it is already on this machine and needs no LaTeX toolchain; any
Chromium binary works. Image paths are rewritten to absolute file:// URLs so
the figure resolves when Chrome loads the page from a temp location.
"""
import shutil
import subprocess
import sys
import tempfile
import winreg
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
sys.stdout.reconfigure(encoding="utf-8", errors="replace")

import markdown

ROOT = Path(__file__).resolve().parent.parent
SRC = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "report" / "REPORT.md"
if not SRC.is_absolute():
    SRC = ROOT / SRC
OUT = SRC.with_suffix(".pdf")

CSS = """
@page { size: A4; margin: 18mm 16mm; }
body { font-family: "Segoe UI", system-ui, sans-serif; font-size: 10.5pt;
       line-height: 1.5; color: #191919; max-width: 100%; }
h1 { font-size: 20pt; border-bottom: 2px solid #257de0; padding-bottom: 6px;
     margin-top: 0; }
h2 { font-size: 14pt; color: #0f4c96; margin-top: 22px;
     border-bottom: 1px solid #e6e6e6; padding-bottom: 3px; }
h3 { font-size: 11.5pt; color: #333; margin-top: 16px; }
table { border-collapse: collapse; width: 100%; margin: 10px 0;
        font-size: 9.5pt; page-break-inside: avoid; }
th { background: #eef4fc; text-align: left; }
th, td { border: 1px solid #cfd8e3; padding: 4px 7px; }
tr:nth-child(even) td { background: #fafbfd; }
code { background: #f3f4f6; padding: 1px 4px; border-radius: 3px;
       font-family: Consolas, monospace; font-size: 9pt; }
pre { background: #f6f8fa; border: 1px solid #e1e4e8; border-radius: 4px;
      padding: 9px 11px; overflow-x: auto; page-break-inside: avoid; }
pre code { background: none; padding: 0; font-size: 8.8pt; }
img { max-width: 100%; page-break-inside: avoid; }
blockquote { border-left: 3px solid #257de0; margin-left: 0; padding-left: 12px;
             color: #444; }
hr { border: none; border-top: 1px solid #e6e6e6; margin: 20px 0; }
h2 { page-break-after: avoid; }
"""


def find_chrome() -> str:
    for key in (r"SOFTWARE\Microsoft\Windows\CurrentVersion\App Paths\chrome.exe",
                r"SOFTWARE\Microsoft\Windows\CurrentVersion\App Paths\msedge.exe"):
        for hive in (winreg.HKEY_LOCAL_MACHINE, winreg.HKEY_CURRENT_USER):
            try:
                with winreg.OpenKey(hive, key) as k:
                    path = winreg.QueryValueEx(k, None)[0]
                if Path(path).exists():
                    return path
            except OSError:
                continue
    for name in ("chrome", "chromium", "msedge"):
        found = shutil.which(name)
        if found:
            return found
    raise SystemExit("no Chromium browser found; cannot render the PDF")


def main() -> None:
    text = SRC.read_text(encoding="utf-8")
    # Resolve the figure relative to the repo, not to the temp HTML file.
    text = text.replace("](../results/", f"]({(ROOT / 'results').as_uri()}/")

    html = markdown.markdown(
        text, extensions=["tables", "fenced_code", "toc", "sane_lists"])
    page = (f"<!DOCTYPE html><html><head><meta charset='utf-8'>"
            f"<title>Generative design versus the catalogue</title>"
            f"<style>{CSS}</style></head><body>{html}</body></html>")

    with tempfile.TemporaryDirectory() as tmp:
        src = Path(tmp) / "report.html"
        src.write_text(page, encoding="utf-8")
        chrome = find_chrome()
        print(f"rendering with {chrome}")
        subprocess.run(
            [chrome, "--headless", "--disable-gpu", "--no-sandbox",
             "--no-pdf-header-footer", "--run-all-compositor-stages-before-draw",
             "--virtual-time-budget=10000",
             f"--print-to-pdf={OUT}", src.as_uri()],
            check=True, capture_output=True, timeout=180)

    if not OUT.exists():
        raise SystemExit("Chrome did not produce a PDF")
    print(f"wrote {OUT}  ({OUT.stat().st_size / 1024:.0f} KB)")


if __name__ == "__main__":
    main()
