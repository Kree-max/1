"""把导出的 paper_repro.html 渲染为 A4 PDF（weasyprint），并过滤 TensorFlow 启动日志。
用法: python nb2pdf.py paper_repro.html paper_repro.pdf
"""
import re, sys, weasyprint

NOISE = ("I0000 ", "WARNING: All log messages before absl::InitializeLog()",
         "To enable the following instructions:", "This TensorFlow binary is optimized",
         "You may see slightly different numerical results",
         "errors from different computation orders.", "binary is optimized to use available CPU",
         "variable `TF_ENABLE_ONEDNN_OPTS=0`.")

CSS = """
@page {
  size: A4;
  margin: 13mm 11mm 15mm 11mm;
  @bottom-center { content: counter(page) " / " counter(pages); font-size: 8pt; color: #666; }
}
html, body { width: 100% !important; margin: 0; padding: 0; }
body { font-family: "DejaVu Sans", "Noto Sans CJK SC", sans-serif; font-size: 9.2pt; line-height: 1.42; color: #1a1a1a; }
h1 { font-size: 16pt; margin: 0 0 8pt; }
h2 { font-size: 12.5pt; margin: 13pt 0 5pt; border-bottom: 1px solid #d0d0d0; padding-bottom: 2pt; page-break-after: avoid; }
h3 { font-size: 10.5pt; margin: 9pt 0 4pt; page-break-after: avoid; }
p, li { margin: 3.5pt 0; }
img { max-width: 100% !important; height: auto; page-break-inside: avoid; }
div.output_png, div.output_jpeg, div.jp-OutputArea-output { text-align: center; page-break-inside: avoid; }

pre, code, .highlight, .highlight pre, div.output_subarea, div.output_area {
  white-space: pre-wrap !important; word-break: break-word !important; overflow-wrap: anywhere !important;
  max-width: 100% !important; overflow: visible !important;
}
pre { font-size: 6.9pt; line-height: 1.28; background: #f6f8fa; border: 1px solid #e4e8eb;
      border-radius: 2pt; padding: 3.5pt 5pt; margin: 2.5pt 0; }
div.output_area pre, div.output_subarea pre, div.jp-OutputArea pre { background: #fbfbfb; border-left: 2px solid #d0d7de; }

table { border-collapse: collapse; width: 100%; table-layout: fixed; font-size: 7.2pt; margin: 4pt 0; }
table th, table td { border: 1px solid #d0d7de; padding: 1.5pt 3pt; word-break: break-word; }
table th { background: #f0f3f6; }

#notebook-container, .jp-Notebook { padding: 0 !important; box-shadow: none !important; width: 100% !important; max-width: 100% !important; }
.jp-Cell, div.cell { width: 100% !important; max-width: 100% !important; page-break-inside: auto; }
div.code_cell, .jp-CodeCell { page-break-inside: auto; }
div.output_wrapper { page-break-inside: avoid; }

.prompt, div.prompt, .jp-InputPrompt, .jp-OutputPrompt,
.jp-InputArea-prompt, .jp-OutputArea-prompt, .input_prompt, .output_prompt { display: none !important; }
div.input_area, .jp-InputArea-editor { border: none !important; }
blockquote { border-left: 3px solid #d0d7de; margin: 5pt 0; padding-left: 8pt; color: #444; }
"""

src, dst = sys.argv[1], sys.argv[2]
raw = open(src, encoding="utf-8").read()
lines = raw.split("\n")
kept = [l for l in lines if not re.sub(r"^(\s|&nbsp;|<[^>]+>)+", "", l).startswith(NOISE)]
tmp = "/tmp/_nb_clean.html"
open(tmp, "w", encoding="utf-8").write("\n".join(kept))
print(f"removed {len(lines)-len(kept)} log lines")
weasyprint.HTML(filename=tmp).write_pdf(dst, stylesheets=[weasyprint.CSS(string=CSS)])
print("wrote", dst)
