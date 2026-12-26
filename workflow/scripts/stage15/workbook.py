"""Write filterable Excel tables, without converting identifiers into numbers or formulas."""
import math
import re

from openpyxl import Workbook
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter


def cell_value(field, val):
    if val is None:
        return None
    text = str(val)
    if len(text) > 32767:
        raise ValueError(f"Value would be truncated by Excel in {field}")
    if field in ("Taxa", "Code", "Name", "Z编号", "品种名", "Subspecies", "Subpop", "Label",
                 "Group", "Group_A", "Group_B", "Known_Symbol", "Trait", "Rank_Label", "Study", "Batch") or field.endswith(("_ID", "SNP")):
        return text
    if re.fullmatch(r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?", text):
        n = float(text)
        if math.isfinite(n):
            return n
    return text


def workbook(path, sheets):
    book = Workbook()
    book.remove(book.active)
    header = PatternFill("solid", fgColor="183D51")
    shade = PatternFill("solid", fgColor="F1F6F7")
    for name, fields, rows in sheets:
        if len(name) > 31 or name in book.sheetnames:
            raise ValueError(f"Invalid sheet name: {name}")
        sheet = book.create_sheet(name)
        sheet.freeze_panes = "B2"
        sheet.sheet_view.showGridLines = False
        sheet.append(fields)
        sheet.row_dimensions[1].height = 27
        widths = [len(f)+5 for f in fields]
        for c in sheet[1]:
            c.fill = header
            c.font = Font(bold=True, color="FFFFFF")
            c.alignment = Alignment(vertical="center")
        for i, row in enumerate(rows, 2):
            for j, field in enumerate(fields, 1):
                value = cell_value(field, row.get(field))
                c = sheet.cell(i, j, value)
                if isinstance(value, str):
                    c.data_type = "s"
                elif isinstance(value, float) and value and abs(value) < .001:
                    c.number_format = "0.0000E+00"
                if i % 2 == 0:
                    c.fill = shade
                widths[j-1] = max(widths[j-1], min(50, len(str(value))+3))
        for j, w in enumerate(widths, 1):
            sheet.column_dimensions[get_column_letter(j)].width = max(11, w)
        sheet.auto_filter.ref = sheet.dimensions
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("xb") as out:
        book.save(out)
    book.close()
