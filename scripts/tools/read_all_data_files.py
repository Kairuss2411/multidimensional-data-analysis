from pathlib import Path
from docx import Document
from openpyxl import load_workbook
from pypdf import PdfReader

base = Path(__file__).resolve().parents[2] / "data" / "raw"

for p in sorted(base.iterdir()):
    print("=" * 80)
    print(p.name)
    print("-" * 80)

    suffix = p.suffix.lower()
    if suffix == ".docx":
        doc = Document(str(p))
        lines = [para.text for para in doc.paragraphs if para.text and para.text.strip()]
        print("\n".join(lines) if lines else "[No paragraph text found]")

    elif suffix == ".pdf":
        reader = PdfReader(str(p))
        collected = []
        for i, page in enumerate(reader.pages, start=1):
            text = page.extract_text() or ""
            collected.append(f"--- Page {i} ---\n{text}")
        out = "\n".join(collected).strip()
        print(out if out else "[No extractable text found]")

    elif suffix in {".xlsx", ".xlsm", ".xltx", ".xltm"}:
        wb = load_workbook(str(p), data_only=True)
        for ws in wb.worksheets:
            print(f"\n[Sheet: {ws.title}]")
            rows = []
            for row in ws.iter_rows(values_only=True):
                if any(c is not None and str(c).strip() != "" for c in row):
                    rows.append("\t".join("" if c is None else str(c) for c in row))
            print("\n".join(rows) if rows else "[No data]")

    else:
        print("[Unsupported file type]")
