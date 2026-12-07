"""Write the type and page-size checks for the ten finished, natural-size PDFs."""
from pathlib import Path
import csv
import pymupdf

ROOT = Path(__file__).resolve().parents[1]
FIELDS = ("figure", "pdf", "width_bp", "height_bp", "minimum_font_pt_at_natural_size",
          "fonts_embedded", "document_info", "xmp", "pdf_bytes")


def check_file(number, path):
    with pymupdf.open(path) as doc:
        assert len(doc) == 1, path
        page = doc[0]
        expected_width = 496 if number == 5 else 240 if number in (6, 7, 10, 11) else 478
        assert abs(page.rect.width - expected_width) < 0.01, path
        spans = [s for block in page.get_text("dict")["blocks"]
                 for line in block.get("lines", []) for s in line["spans"] if s["text"].strip()]
        smallest = min(s["size"] for s in spans)
        assert smallest >= 6.5, (path, smallest)
        font_refs = {font[0] for font in page.get_fonts()}
        assert font_refs and all(doc.extract_font(ref)[3] for ref in font_refs), path
        assert doc.xref_get_key(-1, "Info")[0] == "null", path
        assert all(doc.xref_get_key(ref, "Metadata")[0] == "null"
                   for ref in range(1, doc.xref_length())), path
        return (number, path.name, f"{page.rect.width:.2f}", f"{page.rect.height:.2f}",
                f"{smallest:.2f}", "yes", "absent", "absent", path.stat().st_size)


def main():
    checks = []
    for number in range(2, 12):
        path, = (ROOT / "figures").glob(f"fig{number:02d}_*.pdf")
        checks.append(check_file(number, path))
    destination = ROOT / "checks" / "verification.csv"
    destination.parent.mkdir(exist_ok=True)
    with destination.open("w", newline="") as output:
        writer = csv.writer(output)
        writer.writerow(FIELDS)
        writer.writerows(checks)


if __name__ == "__main__":
    main()
