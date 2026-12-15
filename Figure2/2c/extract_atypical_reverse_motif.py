from __future__ import annotations

import argparse
import sys
from collections import Counter
from pathlib import Path

from openpyxl import Workbook, load_workbook
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.worksheet.table import Table, TableStyleInfo


SCRIPT_DIR = Path(__file__).resolve().parent
DEFAULT_INPUT = (
    SCRIPT_DIR.parent.parent / "Fig-b" / "Serum-NXSTC-Atypical.xlsx"
)
DEFAULT_OUTPUT = SCRIPT_DIR / "Atypical_reverse_motif_full_details_EN.xlsx"

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Identify Type=Atypical glycosylation sites whose SeqWindow "
            "positions 5-7 match [S/T/C]-X-N, where X is not P."
        )
    )
    parser.add_argument(
        "input",
        nargs="?",
        type=Path,
        default=DEFAULT_INPUT,
        help="Input XLSX file. The project source workbook is used by default.",
    )
    parser.add_argument(
        "-o",
        "--output",
        type=Path,
        default=DEFAULT_OUTPUT,
        help="Output XLSX file.",
    )
    return parser.parse_args()


def split_protein_id(protein: object) -> tuple[str, str]:
    text = "" if protein is None else str(protein).strip()
    parts = text.split("|")
    if len(parts) >= 3:
        return parts[1], parts[2]
    return "", ""


def extract_sites(input_path: Path) -> tuple[int, list[dict[str, object]]]:
    workbook = load_workbook(input_path, read_only=True, data_only=True)
    sheet = workbook.active

    header_values = [cell.value for cell in sheet[1]]
    normalized = [str(value or "").strip().lower() for value in header_values]
    required = ["type", "proteins", "prosites", "seqwindow"]
    missing = [name for name in required if name not in normalized]
    if missing:
        raise ValueError(f"Missing required columns: {', '.join(missing)}")

    column_index = {name: normalized.index(name) for name in required}
    atypical_count = 0
    sites: list[dict[str, object]] = []

    for source_row, values in enumerate(
        sheet.iter_rows(min_row=2, values_only=True), start=2
    ):
        type_value = str(values[column_index["type"]] or "").strip()
        if type_value.casefold() != "atypical":
            continue

        atypical_count += 1
        sequence = str(values[column_index["seqwindow"]] or "").strip().upper()
        position_5 = sequence[4] if len(sequence) >= 5 else ""
        position_6 = sequence[5] if len(sequence) >= 6 else ""
        position_7 = sequence[6] if len(sequence) >= 7 else ""
        is_match = (
            position_5 in {"S", "T", "C"}
            and position_6 != "P"
            and position_7 == "N"
        )

        protein = values[column_index["proteins"]]
        pro_site = values[column_index["prosites"]]
        accession, protein_entry = split_protein_id(protein)
        motif = sequence[4:7] if len(sequence) >= 7 else ""
        sites.append(
            {
                "source_row": source_row,
                "type": type_value,
                "protein": protein,
                "accession": accession,
                "protein_entry": protein_entry,
                "pro_site": pro_site,
                "seq_window": sequence,
                "position_5": position_5,
                "position_6": position_6,
                "position_7": position_7,
                "motif": motif,
                "classification": "Reverse motif" if is_match else "Other",
                "unique_site_key": f"{protein}|{pro_site}",
            }
        )

    workbook.close()
    return atypical_count, sites


def print_sites(atypical_count: int, sites: list[dict[str, object]]) -> None:
    reverse_sites = [
        site for site in sites if site["classification"] == "Reverse motif"
    ]
    breakdown = Counter(str(site["position_5"]) for site in reverse_sites)
    unique_sites = len({str(site["unique_site_key"]) for site in sites})
    hit_rate = len(reverse_sites) / atypical_count if atypical_count else 0

    print(
        f"Atypical sites={atypical_count}; Reverse motif={len(reverse_sites)}; "
        f"Other={len(sites) - len(reverse_sites)}; Hit rate={hit_rate:.2%}; "
        f"Unique sites={unique_sites}; "
        f"S-X-N={breakdown['S']}, T-X-N={breakdown['T']}, C-X-N={breakdown['C']}"
    )
    print(
        "No.\tSource row\tProteins\tUniProt accession\tProtein entry\t"
        "ProSites\tSeqWindow\tPosition 5\tPosition 6 (X)\tPosition 7\t"
        "Motif (positions 5-7)\tClassification"
    )
    for number, site in enumerate(sites, start=1):
        print(
            f"{number}\t{site['source_row']}\t{site['protein']}\t"
            f"{site['accession']}\t{site['protein_entry']}\t{site['pro_site']}\t"
            f"{site['seq_window']}\t{site['position_5']}\t{site['position_6']}\t"
            f"{site['position_7']}\t{site['motif']}\t{site['classification']}"
        )


def write_workbook(
    input_path: Path,
    output_path: Path,
    atypical_count: int,
    sites: list[dict[str, object]],
) -> None:
    reverse_sites = [
        site for site in sites if site["classification"] == "Reverse motif"
    ]
    other_count = len(sites) - len(reverse_sites)
    breakdown = Counter(str(site["position_5"]) for site in reverse_sites)
    unique_sites = len({str(site["unique_site_key"]) for site in sites})
    hit_rate = len(reverse_sites) / atypical_count if atypical_count else 0

    workbook = Workbook()
    sheet = workbook.active
    sheet.title = "Full hit details"
    sheet.sheet_view.showGridLines = False
    sheet.freeze_panes = "A9"

    sheet["A2"] = "Classification of reverse S/T/C-X-N motifs in atypical glycosylation sites"
    sheet["A3"] = f"Source: {input_path.name}"
    sheet["A4"] = (
        "Rule: Type = Atypical; SeqWindow position 5 is S/T/C, "
        "position 6 is not P, and position 7 is N."
    )
    sheet["A5"] = (
        f"Atypical sites: {atypical_count}    Reverse motif: {len(reverse_sites)}    "
        f"Other: {other_count}    Reverse motif rate: {hit_rate:.2%}    "
        f"Unique sites: {unique_sites}"
    )
    sheet["A6"] = (
        f"Position 5 breakdown: S-X-N={breakdown['S']}, "
        f"T-X-N={breakdown['T']}, C-X-N={breakdown['C']}"
    )

    headers = [
        "No.",
        "Source row",
        "Type",
        "Proteins",
        "UniProt accession",
        "Protein entry",
        "ProSites",
        "SeqWindow",
        "Position 5",
        "Position 6 (X)",
        "Position 7",
        "Motif (positions 5-7)",
        "Classification",
        "Unique site key",
    ]
    sheet.append([])
    sheet.append(headers)

    for number, site in enumerate(sites, start=1):
        sheet.append(
            [
                number,
                site["source_row"],
                site["type"],
                site["protein"],
                site["accession"],
                site["protein_entry"],
                site["pro_site"],
                site["seq_window"],
                site["position_5"],
                site["position_6"],
                site["position_7"],
                site["motif"],
                site["classification"],
                site["unique_site_key"],
            ]
        )

    title_font = Font(name="Arial", size=14, bold=True, color="1F1F1F")
    context_font = Font(name="Arial", size=10, italic=True, color="666666")
    body_font = Font(name="Arial", size=10, color="222222")
    header_fill = PatternFill("solid", fgColor="1F6D8C")
    summary_fill = PatternFill("solid", fgColor="D9EAF7")
    detail_fill = PatternFill("solid", fgColor="EEF4F8")

    sheet["A2"].font = title_font
    sheet["A3"].font = context_font
    sheet["A4"].font = context_font
    for cell in sheet[5]:
        cell.fill = summary_fill
        cell.font = Font(name="Arial", size=10, bold=True, color="1F1F1F")
    for cell in sheet[6]:
        cell.fill = detail_fill
        cell.font = body_font

    header_row = 8
    last_row = header_row + len(sites)
    for cell in sheet[header_row]:
        cell.fill = header_fill
        cell.font = Font(name="Arial", size=10, bold=True, color="FFFFFF")
        cell.alignment = Alignment(horizontal="center", vertical="center")

    for row in sheet.iter_rows(min_row=header_row + 1, max_row=last_row):
        for cell in row:
            cell.font = body_font
            cell.alignment = Alignment(vertical="center")
        for column in (1, 2, 3, 7, 9, 10, 11, 12, 13):
            row[column - 1].alignment = Alignment(
                horizontal="center", vertical="center"
            )

    table = Table(displayName="AtypicalMotifSites", ref=f"A8:N{last_row}")
    table.tableStyleInfo = TableStyleInfo(
        name="TableStyleMedium2",
        showFirstColumn=False,
        showLastColumn=False,
        showRowStripes=True,
        showColumnStripes=False,
    )
    sheet.add_table(table)

    widths = {
        "A": 8,
        "B": 11,
        "C": 11,
        "D": 30,
        "E": 18,
        "F": 22,
        "G": 11,
        "H": 18,
        "I": 12,
        "J": 15,
        "K": 12,
        "L": 22,
        "M": 18,
        "N": 38,
    }
    for column, width in widths.items():
        sheet.column_dimensions[column].width = width

    sheet.row_dimensions[2].height = 24
    sheet.row_dimensions[8].height = 24
    for row_number in range(9, last_row + 1):
        sheet.row_dimensions[row_number].height = 20

    output_path.parent.mkdir(parents=True, exist_ok=True)
    workbook.save(output_path)


def main() -> None:
    args = parse_args()
    input_path = args.input.resolve()
    output_path = args.output.resolve()

    atypical_count, sites = extract_sites(input_path)
    print_sites(atypical_count, sites)
    write_workbook(input_path, output_path, atypical_count, sites)
    print(f"\nOutput written to: {output_path}")


if __name__ == "__main__":
    main()
