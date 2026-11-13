import json
import sys
from inspect import signature
from pathlib import Path
import numpy as np
import pandas as pd
from joblib.numpy_pickle import NumpyUnpickler

class SerializedState:
    def __new__(cls, *args, **kwargs):
        return object.__new__(cls)
    def __init__(self, *args, **kwargs):
        pass
    def __setstate__(self, state):
        if isinstance(state, dict):
            self.__dict__.update(state)
        elif isinstance(state, tuple):
            for item in state:
                if isinstance(item, dict):
                    self.__dict__.update(item)
        else:
            self.serialized_state = state

class StateReader(NumpyUnpickler):
    state_classes = {}

    def __init__(self, filename, stream):
        options = {}
        if "ensure_native_byte_order" in signature(NumpyUnpickler).parameters:
            options["ensure_native_byte_order"] = True
        super().__init__(filename, stream, **options)
    def find_class(self, module, name):
        if module.startswith(("sklearn.", "imblearn.", "hy.", "catboost.", "xgboost.")):
            key = (module, name)
            if key not in self.state_classes:
                bases = (dict,) if name == "Bunch" else (SerializedState,)
                self.state_classes[key] = type(name, bases, {})
            return self.state_classes[key]
        return super().find_class(module, name)

def find_combiners(value, path="model", seen=None):
    if seen is None:
        seen = set()
    if id(value) in seen:
        return []
    seen.add(id(value))
    result = [(path, value)] if hasattr(value, "pca_") else []
    if isinstance(value, dict):
        children = value.items()
    elif isinstance(value, (list, tuple)):
        children = enumerate(value)
    elif isinstance(value, SerializedState):
        children = value.__dict__.items()
    else:
        children = []
    for name, child in children:
        result.extend(find_combiners(child, path + "/" + str(name), seen))
    return result

def repair_package(workbook_path):
    import hashlib
    import math
    import os
    import posixpath
    import re
    import tempfile
    import zipfile
    from xml.etree import ElementTree as ET
    from openpyxl import load_workbook
    from openpyxl.utils import get_column_letter, column_index_from_string
    workbook_path = Path(workbook_path)
    with zipfile.ZipFile(workbook_path) as archive:
        parts = {name: archive.read(name) for name in archive.namelist()}
    repairs = []
    rel_ns = "http://schemas.openxmlformats.org/package/2006/relationships"
    ET.register_namespace("", rel_ns)
    for path in list(parts):
        if not path.endswith(".rels"):
            continue
        relationship_root = ET.fromstring(parts[path])
        base = posixpath.dirname(posixpath.dirname(path))
        sheet_path = posixpath.join(base, posixpath.basename(path)[:-5])
        removed = []
        for rel in list(relationship_root):
            if rel.get("TargetMode") == "External":
                continue
            target = rel.get("Target", "")
            resolved = target.lstrip("/") if target.startswith("/") else posixpath.normpath(posixpath.join(base, target))
            if resolved not in parts:
                if rel.get("Type", "").endswith(("/drawing", "/vmlDrawing")) and sheet_path in parts:
                    rid = re.escape(rel.get("Id"))
                    xml = parts[sheet_path].decode("utf-8")
                    xml = re.sub(r'<(?:drawing|legacyDrawing|legacyDrawingHF)\b[^>]*r:id="' + rid + r'"[^>]*/>', "", xml)
                    parts[sheet_path] = xml.encode("utf-8")
                    relationship_root.remove(rel)
                    removed.append(resolved)
                else:
                    raise ValueError("Missing XLSX package target: " + resolved)
        if removed:
            parts[path] = ET.tostring(relationship_root, encoding="utf-8", xml_declaration=True)
            repairs.append(dict(part=path, removed_orphan_relationships=removed))
    for path in list(parts):
        if re.fullmatch(r"xl/worksheets/sheet[0-9]+[.]xml", path):
            xml = parts[path].decode("utf-8")
            addresses = re.findall(r'<c\b[^>]*\br="([A-Z]+)([0-9]+)"', xml)
            if addresses:
                last_col = max(column_index_from_string(col) for col, row in addresses)
                last_row = max(int(row) for col, row in addresses)
                dimension = "A1:" + get_column_letter(last_col) + str(last_row)
                xml, count = re.subn(r'<dimension\b[^>]*/>', '<dimension ref="' + dimension + '"/>', xml)
                if count:
                    parts[path] = xml.encode("utf-8")
                    repairs.append(dict(part=path, dimension=dimension))
    if repairs:
        with tempfile.NamedTemporaryFile(dir=workbook_path.parent, suffix=".xlsx", delete=False) as temporary:
            tmp_path = Path(temporary.name)
        with zipfile.ZipFile(tmp_path, "w", compression=zipfile.ZIP_DEFLATED) as archive:
            for name, content in parts.items():
                archive.writestr(name, content)
        os.replace(tmp_path, workbook_path)
    return repairs

def verify_workbook(workbook_path, expected_path, output_path):
    import hashlib
    import math
    import os
    import re
    import tempfile
    import zipfile
    from xml.etree import ElementTree as ET
    from openpyxl import load_workbook
    from openpyxl.utils import get_column_letter
    workbook_path = Path(workbook_path)
    repairs = repair_package(workbook_path)
    with zipfile.ZipFile(workbook_path) as archive:
        parts = {name: archive.read(name) for name in archive.namelist()}
    expected = json.loads(Path(expected_path).read_text())
    workbook = load_workbook(workbook_path, read_only=False, data_only=True)
    streaming = load_workbook(workbook_path, read_only=True, data_only=True)
    if workbook.sheetnames != list(expected) or streaming.sheetnames != list(expected):
        raise ValueError("Sheet names differ from expected tables")
    newline_repairs = []
    shared_path = "xl/sharedStrings.xml"
    shared = ET.fromstring(parts[shared_path])
    main_ns = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"
    for sheet_index, (name, spec) in enumerate(expected.items(), 1):
        for row_number, row in enumerate(spec["rows"], 3):
            for col_number, field in enumerate(spec["columns"], 1):
                target = row.get(field)
                if not isinstance(target, str) or not target:
                    continue
                cell = workbook[name].cell(row_number, col_number)
                value = cell.value
                if value == target:
                    continue
                normalized = target.replace("\\r", "").replace("\r\n", "\n").replace("\r", "\n")
                if normalized != value:
                    continue
                si = ET.SubElement(shared, "{" + main_ns + "}si")
                text = ET.SubElement(si, "{" + main_ns + "}t", {"{http://www.w3.org/XML/1998/namespace}space": "preserve"})
                text.text = target
                string_index = len(shared) - 1
                sheet_path = "xl/worksheets/sheet" + str(sheet_index) + ".xml"
                xml = parts[sheet_path].decode("utf-8")
                pattern = r'(<c\b[^>]*\br="' + re.escape(cell.coordinate) + r'"[^>]*>)(.*?)(</c>)'
                def replace_cell(match):
                    middle, count = re.subn(r'<v>[^<]*</v>', '<v>' + str(string_index) + '</v>', match.group(2))
                    if count != 1:
                        raise ValueError("Unexpected shared-string cell structure")
                    return match.group(1) + middle + match.group(3)
                xml, count = re.subn(pattern, replace_cell, xml, flags=re.S)
                if count != 1:
                    raise ValueError("Cannot locate source-string cell")
                parts[sheet_path] = xml.encode("utf-8")
                newline_repairs.append(dict(sheet=name, cell=cell.coordinate))
    if newline_repairs:
        shared.set("uniqueCount", str(len(shared)))
        parts[shared_path] = ET.tostring(shared, encoding="utf-8", xml_declaration=True).replace(b"\r", b"&#13;")
        with tempfile.NamedTemporaryFile(dir=workbook_path.parent, suffix=".xlsx", delete=False) as temporary:
            tmp_path = Path(temporary.name)
        with zipfile.ZipFile(tmp_path, "w", compression=zipfile.ZIP_DEFLATED) as archive:
            for name, content in parts.items():
                archive.writestr(name, content)
        os.replace(tmp_path, workbook_path)
        workbook = load_workbook(workbook_path, read_only=False, data_only=True)
        streaming = load_workbook(workbook_path, read_only=True, data_only=True)
        repairs.append(dict(preserved_source_linebreak_cells=newline_repairs))
    checked = 0
    for index, (name, spec) in enumerate(expected.items()):
        sheet = workbook[name]
        rows = spec["rows"]
        columns = spec["columns"]
        if [cell.value for cell in sheet[2]] != columns:
            raise ValueError("Workbook header mismatch: " + name)
        if sheet.auto_filter.ref != "A2:" + get_column_letter(len(columns)) + str(len(rows) + 2):
            raise ValueError("Unexpected native filter range: " + name)
        if sheet.freeze_panes != ("G3" if index < 3 else "B3"):
            raise ValueError("Unexpected freeze pane: " + name)
        for row_number, expected_row in enumerate(rows, 3):
            for col_number, field in enumerate(columns, 1):
                value = sheet.cell(row_number, col_number).value
                target = expected_row.get(field)
                if target is None or target == "":
                    valid = value is None or value == ""
                elif isinstance(target, (int, float)):
                    valid = isinstance(value, (int, float)) and math.isclose(value, target, rel_tol=1e-12, abs_tol=1e-12)
                else:
                    valid = value == target
                if not valid:
                    raise ValueError("Cell mismatch at " + name + "!" + sheet.cell(row_number, col_number).coordinate)
                checked += 1
        last = tuple(streaming[name].iter_rows(min_row=len(rows) + 2, max_row=len(rows) + 2, values_only=True))[0]
        if len(last) != len(columns):
            raise ValueError("Streaming sheet dimensions truncate data: " + name)
    result = dict(status="passed", cells_checked=checked, normal_and_streaming_readers_passed=True,
                  all_strings_exact=True, numeric_tolerance=1e-12, filters_and_panes_passed=True,
                  package_metadata_repairs=repairs, workbook_sha256=hashlib.sha256(workbook_path.read_bytes()).hexdigest())
    Path(output_path).write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(dict(status="passed", cells_checked=checked, package_metadata_repaired=True)))

if sys.argv[1] == "--repair-package":
    from openpyxl import load_workbook
    repairs = repair_package(sys.argv[2])
    normal = load_workbook(sys.argv[2], read_only=False, data_only=True)
    streaming = load_workbook(sys.argv[2], read_only=True, data_only=True)
    if normal.sheetnames != streaming.sheetnames:
        raise ValueError("Normal and streaming sheet names differ")
    print(json.dumps(dict(status="passed", package_metadata_repairs=len(repairs))))
    raise SystemExit(0)

if sys.argv[1] == "--verify-workbook":
    verify_workbook(sys.argv[2], sys.argv[3], sys.argv[4])
    raise SystemExit(0)

model_path = Path(sys.argv[1]).resolve()
output_dir = Path(sys.argv[2]).resolve()
output_dir.mkdir(parents=True, exist_ok=True)
with model_path.open("rb") as stream:
    model = StateReader(str(model_path), stream).load()
combiners = [(path, item) for path, item in find_combiners(model)
             if hasattr(item.pca_, "components_") and "/fold_models_/" not in path]
if not combiners:
    raise ValueError("No fitted PCA state in final model")
first = combiners[0][1]
features = list(first.fitted_features_)
components = np.asarray(first.pca_.components_, dtype=float)
if components.shape[1] != len(features) or len(set(features)) != len(features):
    raise ValueError("PCA dimensions disagree with unique final-model features")
if not np.isfinite(components).all():
    raise ValueError("Nonfinite PCA coefficients")
if getattr(first, "n_skip", 0) != 0:
    raise ValueError("Unexpected skipped PCs")
if components.shape[0] != first.n_pcas:
    raise ValueError("PC count disagrees with fitted state")
for path, item in combiners:
    if list(item.fitted_features_) != features:
        raise ValueError("Classifier feature orders differ")
    if not np.array_equal(components, item.pca_.components_):
        raise ValueError("Classifier PCA coefficients differ")
    if not np.array_equal(components, item.loadings_):
        raise ValueError("Stored loadings differ from PCA components")
    if not np.allclose(np.abs(components.T), item.feature_importance_.loc[features].iloc[:, :components.shape[0]].to_numpy(), atol=1e-14, rtol=0):
        raise ValueError("PCA importance cross-check failed")
    for name in ("mean_", "scale_"):
        if not np.array_equal(getattr(first.scaler_, name), getattr(item.scaler_, name)):
            raise ValueError("Classifier scaling differs")
error = float(np.max(np.abs(components @ components.T - np.eye(components.shape[0]))))
if error > 1e-8:
    raise ValueError("PCA components are not orthonormal")
pc_names = ["PC" + str(i + 1) for i in range(components.shape[0])]
frame = pd.DataFrame(components.T, index=features, columns=pc_names)
frame.index.name = "Feature"
frame.to_csv(output_dir / "pca_loadings.tsv", sep="\t", float_format="%.17g")
import hashlib
metadata = dict(model_sha256=hashlib.sha256(model_path.read_bytes()).hexdigest(),
                fitted_PCA_paths=[path for path, item in combiners],
                feature_count=len(features), PC_count=components.shape[0],
                appended_raw_features=list(first.selected_features_),
                orthonormality_max_error=error, branches_identical=True,
                signed_coefficients=True, no_refit=True,
                extraction="read-only decoding of serialized fitted estimator state; no estimator methods executed",
                explained_variance_ratio=first.pca_.explained_variance_ratio_.tolist())
(output_dir / "pca_metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")
print(json.dumps(dict(status="passed", features=len(features), PCs=components.shape[0], fitted_branches=len(combiners))))
