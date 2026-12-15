from __future__ import annotations

import argparse
from collections import Counter
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
from openpyxl import load_workbook
from openpyxl.drawing.image import Image as ExcelImage
from openpyxl.styles import Alignment, Font, PatternFill


SCRIPT_DIR = Path(__file__).resolve().parent
DEFAULT_WORKBOOK = SCRIPT_DIR / "Atypical_reverse_motif_full_details_EN.xlsx"
DEFAULT_PNG = SCRIPT_DIR / "Reverse_motif_vs_Other_pie.png"
DEFAULT_SVG = SCRIPT_DIR / "Reverse_motif_vs_Other_pie.svg"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Create a Reverse motif versus Other pie chart and add it to the "
            "English atypical-site workbook."
        )
    )
    parser.add_argument("workbook", nargs="?", type=Path, default=DEFAULT_WORKBOOK)
    parser.add_argument("--png", type=Path, default=DEFAULT_PNG)
    parser.add_argument("--svg", type=Path, default=DEFAULT_SVG)
    return parser.parse_args()


def find_classification_data(sheet) -> tuple[int, int]:
    for row in range(1, min(sheet.max_row, 30) + 1):
        for column in range(1, sheet.max_column + 1):
            if sheet.cell(row, column).value == "Classification":
                return row, column
    raise ValueError("The Classification column was not found.")


def read_counts(workbook_path: Path) -> Counter[str]:
    workbook = load_workbook(workbook_path, read_only=True, data_only=True)
    sheet = workbook["Full hit details"]
    header_row, classification_column = find_classification_data(sheet)

    counts: Counter[str] = Counter()
    for row in range(header_row + 1, sheet.max_row + 1):
        value = sheet.cell(row, classification_column).value
        if value is None or str(value).strip() == "":
            continue
        counts[str(value).strip()] += 1

    workbook.close()
    unexpected = set(counts) - {"Reverse motif", "Other"}
    if unexpected:
        raise ValueError(f"Unexpected classification labels: {sorted(unexpected)}")
    return counts


def draw_pie(counts: Counter[str], png_path: Path, svg_path: Path) -> None:
    reverse_count = counts["Reverse motif"]
    other_count = counts["Other"]
    total = reverse_count + other_count
    if total == 0:
        raise ValueError("No classified atypical sites were found.")

    reverse_percent = reverse_count / total * 100
    other_percent = other_count / total * 100

    mpl.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans", "sans-serif"],
            "font.size": 7,
            "svg.fonttype": "none",
            "pdf.fonttype": 42,
        }
    )

    fig, ax = plt.subplots(figsize=(3.54, 3.05), facecolor="white")
    labels = [
        f"Reverse motif\n{reverse_count} ({reverse_percent:.2f}%)",
        f"Other\n{other_count} ({other_percent:.2f}%)",
    ]
    colors = ["#2F6F8F", "#D7DEE5"]

    ax.pie(
        [reverse_count, other_count],
        labels=labels,
        colors=colors,
        startangle=90,
        counterclock=False,
        labeldistance=1.10,
        explode=(0.025, 0),
        textprops={"fontsize": 7, "color": "#202124", "ha": "center"},
        wedgeprops={"edgecolor": "white", "linewidth": 1.2},
    )
    ax.set_title(
        f"Reverse motif accounts for {reverse_percent:.2f}% of atypical sites",
        fontsize=9,
        fontweight="bold",
        color="#202124",
        pad=8,
    )
    ax.text(
        0.5,
        -0.08,
        f"n = {total} atypical glycosylation sites",
        transform=ax.transAxes,
        ha="center",
        va="top",
        fontsize=6.5,
        color="#5F6368",
    )
    ax.axis("equal")
    fig.subplots_adjust(left=0.09, right=0.91, top=0.86, bottom=0.12)

    png_path.parent.mkdir(parents=True, exist_ok=True)
    svg_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(png_path, dpi=600, bbox_inches="tight", facecolor="white")
    fig.savefig(svg_path, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def add_summary_sheet(
    workbook_path: Path,
    png_path: Path,
    counts: Counter[str],
) -> None:
    reverse_count = counts["Reverse motif"]
    other_count = counts["Other"]
    total = reverse_count + other_count

    workbook = load_workbook(workbook_path)
    if "Summary" in workbook.sheetnames:
        del workbook["Summary"]
    sheet = workbook.create_sheet("Summary", 0)
    sheet.sheet_view.showGridLines = False

    sheet["A2"] = "Reverse motif versus Other"
    sheet["A3"] = (
        "Classification of atypical glycosylation sites using the "
        "S/T/C-X-N rule (X is not P)."
    )
    sheet["A5"] = "Classification"
    sheet["B5"] = "Count"
    sheet["C5"] = "Percentage"
    sheet["A6"] = "Reverse motif"
    sheet["B6"] = reverse_count
    sheet["C6"] = reverse_count / total
    sheet["A7"] = "Other"
    sheet["B7"] = other_count
    sheet["C7"] = other_count / total

    sheet["A2"].font = Font(name="Arial", size=14, bold=True, color="1F1F1F")
    sheet["A3"].font = Font(name="Arial", size=10, italic=True, color="666666")
    header_fill = PatternFill("solid", fgColor="1F6D8C")
    for cell in sheet[5]:
        cell.fill = header_fill
        cell.font = Font(name="Arial", size=10, bold=True, color="FFFFFF")
        cell.alignment = Alignment(horizontal="center", vertical="center")
    for row in range(6, 8):
        for column in range(1, 4):
            sheet.cell(row, column).font = Font(name="Arial", size=10, color="222222")
            sheet.cell(row, column).alignment = Alignment(vertical="center")
    sheet["B6"].alignment = Alignment(horizontal="center", vertical="center")
    sheet["B7"].alignment = Alignment(horizontal="center", vertical="center")
    sheet["C6"].alignment = Alignment(horizontal="center", vertical="center")
    sheet["C7"].alignment = Alignment(horizontal="center", vertical="center")
    sheet["C6"].number_format = "0.00%"
    sheet["C7"].number_format = "0.00%"

    sheet.column_dimensions["A"].width = 24
    sheet.column_dimensions["B"].width = 13
    sheet.column_dimensions["C"].width = 15
    for column in "DEFGHIJ":
        sheet.column_dimensions[column].width = 12
    sheet.row_dimensions[2].height = 24
    sheet.row_dimensions[5].height = 22

    image = ExcelImage(png_path)
    image.width = 600
    image.height = 515
    sheet.add_image(image, "A9")

    workbook.save(workbook_path)


def main() -> None:
    args = parse_args()
    workbook_path = args.workbook.resolve()
    png_path = args.png.resolve()
    svg_path = args.svg.resolve()

    counts = read_counts(workbook_path)
    draw_pie(counts, png_path, svg_path)
    add_summary_sheet(workbook_path, png_path, counts)

    total = counts["Reverse motif"] + counts["Other"]
    print(
        f"Reverse motif={counts['Reverse motif']} "
        f"({counts['Reverse motif'] / total:.2%}); "
        f"Other={counts['Other']} ({counts['Other'] / total:.2%})"
    )
    print(f"Workbook updated: {workbook_path}")
    print(f"PNG: {png_path}")
    print(f"SVG: {svg_path}")


if __name__ == "__main__":
    main()
