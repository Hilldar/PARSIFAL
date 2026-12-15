#!/usr/bin/env python3
"""PARSIFAL Run & Scan Generator GUI (PyQt5).

Interactive desktop GUI to inspect all PARSIFAL parameters (27-column
run_list.txt entries, runtime CLI/Common.h switches, and fixed physics model
constants) organized by physics domain, and to generate/validate/append single
runs or multi-run parameter scans directly into run_list.txt.
"""

from __future__ import annotations

import math
import re
import sys
from pathlib import Path
from typing import Dict, List, Optional, Tuple

from PyQt5.QtCore import Qt
from PyQt5.QtGui import QColor, QFont
from PyQt5.QtWidgets import (
    QApplication,
    QCheckBox,
    QComboBox,
    QDoubleSpinBox,
    QFileDialog,
    QFormLayout,
    QFrame,
    QGridLayout,
    QGroupBox,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QLineEdit,
    QMainWindow,
    QMessageBox,
    QPlainTextEdit,
    QPushButton,
    QRadioButton,
    QScrollArea,
    QSpinBox,
    QSplitter,
    QStatusBar,
    QTableWidget,
    QTableWidgetItem,
    QTabWidget,
    QVBoxLayout,
    QWidget,
)

# ---------------------------------------------------------------------------
# PARSIFAL 27-column run_list.txt schema (must match src/main/main_sim.C)
# ---------------------------------------------------------------------------
COLUMNS: List[str] = [
    "Run", "nEvt", "GainFctr", "SpaceDiffFctr", "TimeDiffFctr",
    "Resistive_sq_MOhm", "Resistive_d1_mm", "Resistive_eps_r1", "Resistive_hq_mm",
    "DetGain", "Noise_fC", "Thr_fC",
    "IT_Length", "IT_ratio", "APV_ped", "APV_thr",
    "TIGER_E_fC_thr", "TIGER_T_fC_thr",
    "TORA_thr_rise", "TORA_thr_trail", "TORA_gain", "TORA_tau",
    "FFT_fmin", "FFT_fmax", "Electronics", "Strip_Pitch",
    "Drift_Gap",
]

COL_WIDTHS: List[int] = [
    6, 7, 7, 6, 6, 8, 8, 7, 8, 7, 7, 7, 6, 6, 7, 7, 7, 7, 7, 7, 7, 7, 5, 5, 5, 7, 7
]

ASIC_NAMES: Dict[int, str] = {0: "APV (0)", 1: "TIGER (1)", 2: "TORA (2)"}
ASIC_SHORT: Dict[int, str] = {0: "APV", 1: "TIGER", 2: "TORA"}

# Standard HV scan DetGain presets
PRESET_SCANS: Dict[str, Tuple[str, List[str]]] = {
    "APV / TORA HV scan (10 punti, 520-670 V)": (
        "DetGain",
        ["460", "880", "1100", "1700", "2600", "3250", "5000", "6250", "9700", "12000"],
    ),
    "TIGER HV scan (15 punti, 400-680 V)": (
        "DetGain",
        [
            "163", "215", "284", "376", "498", "657", "869", "1148",
            "1517", "2005", "2650", "3502", "4628", "6116", "8082",
        ],
    ),
    "Drift Gap scan (3, 6, 10 mm)": ("Drift_Gap", ["3.0", "6.0", "10.0"]),
    "Strip Pitch scan (0.2, 0.4, 0.65, 0.8 mm)": ("Strip_Pitch", ["0.2", "0.4", "0.65", "0.8"]),
    "DLC Resistivity scan (30, 50, 82.5, 120, 200 MOhm/sq)": (
        "Resistive_sq_MOhm",
        ["30.0", "50.0", "82.5", "120.0", "200.0"],
    ),
    "Noise scan (0.3, 0.5, 0.7, 1.0, 1.5 fC)": ("Noise_fC", ["0.3", "0.5", "0.7", "1.0", "1.5"]),
}

# Default values for a clean u-RWELL APV run
DEFAULT_RUN_VALUES: Dict[str, float] = {
    "Run": 100,
    "nEvt": 200,
    "GainFctr": 2.75,
    "SpaceDiffFctr": 1.0,
    "TimeDiffFctr": 1.0,
    "Resistive_sq_MOhm": 82.5,
    "Resistive_d1_mm": 0.050,
    "Resistive_eps_r1": 3.5,
    "Resistive_hq_mm": 0.103,
    "DetGain": 5000.0,
    "Noise_fC": 0.5,
    "Thr_fC": 1.0,
    "IT_Length": 35.0,
    "IT_ratio": 0.75,
    "APV_ped": 1.15,
    "APV_thr": 0.8,
    "TIGER_E_fC_thr": 0.0,
    "TIGER_T_fC_thr": 0.0,
    "TORA_thr_rise": 0.0,
    "TORA_thr_trail": 0.0,
    "TORA_gain": 0.0,
    "TORA_tau": 0.0,
    "FFT_fmin": 0.0,
    "FFT_fmax": 0.0,
    "Electronics": 0,
    "Strip_Pitch": 0.4,
    "Drift_Gap": 6.0,
}

# Formatting precision for each column when writing run_list.txt
INT_COLUMNS = {"Run", "nEvt", "Electronics"}
DECIMALS_MAP: Dict[str, int] = {
    "GainFctr": 3,
    "SpaceDiffFctr": 3,
    "TimeDiffFctr": 3,
    "Resistive_sq_MOhm": 2,
    "Resistive_d1_mm": 4,
    "Resistive_eps_r1": 2,
    "Resistive_hq_mm": 4,
    "DetGain": 1,
    "Noise_fC": 3,
    "Thr_fC": 3,
    "IT_Length": 2,
    "IT_ratio": 3,
    "APV_ped": 3,
    "APV_thr": 3,
    "TIGER_E_fC_thr": 3,
    "TIGER_T_fC_thr": 3,
    "TORA_thr_rise": 3,
    "TORA_thr_trail": 3,
    "TORA_gain": 2,
    "TORA_tau": 1,
    "FFT_fmin": 1,
    "FFT_fmax": 1,
    "Strip_Pitch": 3,
    "Drift_Gap": 2,
}


def format_num(col: str, val: float) -> str:
    """Format a numeric parameter cleanly for run_list.txt."""
    if col in INT_COLUMNS:
        return str(int(round(val)))
    if abs(val) < 1e-12:
        return "0"
    if col in ("DetGain", "IT_Length", "TORA_tau", "FFT_fmin", "FFT_fmax") and abs(val - round(val)) < 1e-9:
        return str(int(round(val)))
    dec = DECIMALS_MAP.get(col, 3)
    s = f"{val:.{dec}f}"
    if "." in s:
        s = s.rstrip("0").rstrip(".")
        if col in ("Resistive_sq_MOhm", "Resistive_eps_r1", "Thr_fC", "Drift_Gap", "Strip_Pitch") and "." not in s:
            s += ".0"
    return s


def format_row(tokens: List[str]) -> str:
    """Format 27 tokens aligned with run_list.txt column widths."""
    return " ".join(f"{t:>{w}}" for t, w in zip(tokens, COL_WIDTHS))


def parse_run_list(path: Path) -> Tuple[Dict[int, List[str]], List[str]]:
    """Parse run_list.txt and return (runs_by_id, validation_errors)."""
    runs: Dict[int, List[str]] = {}
    errors: List[str] = []
    if not path.exists():
        return runs, [f"File non trovato: {path}"]
    for line_no, raw in enumerate(path.read_text().splitlines(), start=1):
        s = raw.strip()
        if not s or s.startswith("#"):
            continue
        toks = s.split()
        if line_no == 1 and toks[0] == "Run":
            continue
        if len(toks) != len(COLUMNS):
            errors.append(f"Riga {line_no}: attese {len(COLUMNS)} colonne, trovate {len(toks)} ({toks[0]!r})")
            continue
        if not toks[0].lstrip("-").isdigit():
            continue
        rid = int(toks[0])
        if rid in runs:
            errors.append(f"Riga {line_no}: Run ID duplicato {rid}")
        else:
            runs[rid] = toks
    return runs, errors


def parse_common_h_defaults(common_h: Path) -> Dict[str, str]:
    """Read current default values from src/Common/Common.h if available."""
    out: Dict[str, str] = {}
    if not common_h.exists():
        return out
    pattern = re.compile(
        r"^\s*(?:inline|const)\s+(?:bool|int|double|float|UInt_t)\s+([A-Za-z0-9_]+)\s*=\s*([^;]+);"
    )
    define_pat = re.compile(r"^\s*#define\s+([A-Za-z0-9_]+)\s+([0-9.]+)")
    for line in common_h.read_text().splitlines():
        m = pattern.match(line)
        if m:
            out[m.group(1)] = m.group(2).strip()
            continue
        m2 = define_pat.match(line)
        if m2:
            out[m2.group(1)] = m2.group(2).strip()
    return out


# ---------------------------------------------------------------------------
# Styled badge helper
# ---------------------------------------------------------------------------
def make_badge(kind: str) -> QLabel:
    lbl = QLabel(kind)
    lbl.setAlignment(Qt.AlignCenter)
    lbl.setFixedHeight(20)
    if kind == "run_list":
        lbl.setStyleSheet(
            "background:#1e6f50; color:white; border-radius:4px; padding:1px 6px; font-size:10px; font-weight:bold;"
        )
    elif kind == "CLI":
        lbl.setStyleSheet(
            "background:#1d5c96; color:white; border-radius:4px; padding:1px 6px; font-size:10px; font-weight:bold;"
        )
    else:
        lbl.setStyleSheet(
            "background:#6c757d; color:white; border-radius:4px; padding:1px 6px; font-size:10px; font-weight:bold;"
        )
    return lbl


def wrap_scroll(widget: QWidget) -> QScrollArea:
    scroll = QScrollArea()
    scroll.setWidgetResizable(True)
    scroll.setFrameShape(QFrame.NoFrame)
    scroll.setWidget(widget)
    return scroll


# ---------------------------------------------------------------------------
# Main Window
# ---------------------------------------------------------------------------
class ParsifalRunListGUI(QMainWindow):
    def __init__(self, repo_root: Path):
        super().__init__()
        self.repo_root = repo_root
        self.run_list_path = repo_root / "run_list.txt"
        self.common_h_path = repo_root / "src" / "Common" / "Common.h"
        self.common_defaults = parse_common_h_defaults(self.common_h_path)
        self.existing_runs: Dict[int, List[str]] = {}
        self.existing_errors: List[str] = []

        # Editable run_list widgets mapped by column name
        self.rl_widgets: Dict[str, QWidget] = {}
        # CLI/Common.h override widgets: flag -> (widget, default_val, kind)
        self.cli_widgets: Dict[str, Tuple[QWidget, object, str]] = {}
        self._updating = False

        self.setWindowTitle("PARSIFAL — Run & Scan Generator (run_list.txt)")
        self.resize(1240, 860)
        self._apply_style()
        self._build_ui()
        self._reload_run_list()
        self._load_values(DEFAULT_RUN_VALUES)
        self._suggest_next_run_id()
        self._update_preview()

    def _apply_style(self) -> None:
        self.setStyleSheet(
            """
            QMainWindow { background-color: #f4f6f9; }
            QGroupBox {
                font-weight: bold;
                border: 1px solid #cfd8dc;
                border-radius: 6px;
                margin-top: 10px;
                padding-top: 10px;
                background-color: #ffffff;
            }
            QGroupBox::title {
                subcontrol-origin: margin;
                left: 10px;
                padding: 0 5px;
                color: #1f3a5f;
            }
            QTabWidget::pane {
                border: 1px solid #cfd8dc;
                background: #f9fbfc;
                border-radius: 4px;
            }
            QTabBar::tab {
                background: #e3e9ef;
                color: #243447;
                padding: 7px 13px;
                margin-right: 2px;
                border-top-left-radius: 5px;
                border-top-right-radius: 5px;
                font-weight: 600;
            }
            QTabBar::tab:selected {
                background: #1f4e79;
                color: #ffffff;
            }
            QPushButton {
                padding: 6px 12px;
                border-radius: 4px;
                border: 1px solid #b0bec5;
                background: #ffffff;
                font-weight: 600;
            }
            QPushButton:hover { background: #e8f0fe; }
            QPushButton#primaryBtn {
                background: #1e6f50;
                color: white;
                border: 1px solid #15573e;
            }
            QPushButton#primaryBtn:hover { background: #185c42; }
            QPushButton#accentBtn {
                background: #1d5c96;
                color: white;
                border: 1px solid #164875;
            }
            QPushButton#accentBtn:hover { background: #164875; }
            """
        )

    # ------------------------------------------------------------------
    # UI Construction
    # ------------------------------------------------------------------
    def _build_ui(self) -> None:
        central = QWidget()
        self.setCentralWidget(central)
        main_layout = QVBoxLayout(central)
        main_layout.setContentsMargins(10, 10, 10, 8)
        main_layout.setSpacing(8)

        # 1. Top control bar
        main_layout.addWidget(self._build_top_bar())

        # 2. Legend strip
        legend = QHBoxLayout()
        legend.addWidget(QLabel("<b>Legenda parametri:</b>"))
        legend.addWidget(make_badge("run_list"))
        legend.addWidget(QLabel("Scritto in run_list.txt (27 colonne, modificabile e scansionabile)"))
        legend.addSpacing(12)
        legend.addWidget(make_badge("CLI"))
        legend.addWidget(QLabel("Flag runtime main_sim.C / Common.h (genera comando CLI)"))
        legend.addSpacing(12)
        legend.addWidget(make_badge("Modello"))
        legend.addWidget(QLabel("Costante fisica/ASIC compilata in C++ (sola lettura)"))
        legend.addStretch()
        main_layout.addLayout(legend)

        # 3. Main splitter: Physics Tabs (top) + Live Preview (bottom)
        splitter = QSplitter(Qt.Vertical)
        self.tabs = QTabWidget()
        self.tabs.addTab(wrap_scroll(self._build_tab_general()), "1. Generale & Geometria")
        self.tabs.addTab(wrap_scroll(self._build_tab_ionization()), "2. Ionizzazione")
        self.tabs.addTab(wrap_scroll(self._build_tab_drift()), "3. Deriva Elettroni")
        self.tabs.addTab(wrap_scroll(self._build_tab_gain()), "4. Amplificazione & Coda Ionica")
        self.tabs.addTab(wrap_scroll(self._build_tab_resistive()), "5. Strato Resistivo")
        self.tabs.addTab(wrap_scroll(self._build_tab_electronics()), "6. Elettronica & Rumore")
        self.tabs.addTab(wrap_scroll(self._build_tab_reconstruction()), "7. Ricostruzione")
        self.tabs.addTab(wrap_scroll(self._build_tab_scan()), "8. Generatore Scan")
        self.tabs.addTab(wrap_scroll(self._build_tab_all_vars()), "9. Riepilogo Tutte le Variabili")
        splitter.addWidget(self.tabs)

        splitter.addWidget(self._build_preview_panel())
        splitter.setStretchFactor(0, 3)
        splitter.setStretchFactor(1, 1)
        main_layout.addWidget(splitter, 1)

        # 4. Bottom action bar
        main_layout.addWidget(self._build_action_bar())

        self.status_bar = QStatusBar()
        self.setStatusBar(self.status_bar)

    def _build_top_bar(self) -> QGroupBox:
        box = QGroupBox("File run_list.txt, Template e Modalità")
        grid = QGridLayout(box)
        grid.setVerticalSpacing(6)

        # Row 0: run_list.txt path + reload + validate
        grid.addWidget(QLabel("File:"), 0, 0)
        self.path_edit = QLineEdit(str(self.run_list_path))
        self.path_edit.setReadOnly(True)
        grid.addWidget(self.path_edit, 0, 1, 1, 3)

        btn_browse = QPushButton("Sfoglia...")
        btn_browse.clicked.connect(self._browse_run_list)
        grid.addWidget(btn_browse, 0, 4)

        btn_reload = QPushButton("Ricarica")
        btn_reload.clicked.connect(self._reload_run_list)
        grid.addWidget(btn_reload, 0, 5)

        btn_val = QPushButton("Valida run_list")
        btn_val.clicked.connect(self._show_validation_dialog)
        grid.addWidget(btn_val, 0, 6)

        # Row 1: Template loader + quick presets
        grid.addWidget(QLabel("Carica da Run:"), 1, 0)
        self.template_combo = QComboBox()
        self.template_combo.setMinimumWidth(260)
        grid.addWidget(self.template_combo, 1, 1)

        btn_load_tpl = QPushButton("Carica Template")
        btn_load_tpl.clicked.connect(self._load_selected_template)
        grid.addWidget(btn_load_tpl, 1, 2)

        quick_box = QHBoxLayout()
        for label, rid in [("APV (30)", 30), ("TIGER (10)", 10), ("TORA (50)", 50)]:
            b = QPushButton(label)
            b.clicked.connect(lambda _=False, r=rid: self._load_run_by_id(r))
            quick_box.addWidget(b)
        grid.addLayout(quick_box, 1, 3, 1, 2)

        # Mode switch
        mode_box = QHBoxLayout()
        self.radio_single = QRadioButton("Singolo Run")
        self.radio_scan = QRadioButton("Nuovo Scan")
        self.radio_single.setChecked(True)
        self.radio_single.toggled.connect(self._on_mode_changed)
        mode_box.addWidget(self.radio_single)
        mode_box.addWidget(self.radio_scan)
        grid.addLayout(mode_box, 1, 5, 1, 2)

        # Row 2: Section label + Next free ID
        grid.addWidget(QLabel("Label sezione (opz.):"), 2, 0)
        self.section_label_edit = QLineEdit()
        self.section_label_edit.setPlaceholderText("es. APV_NEW, TIGER_R75, TORA_SCAN (senza spazi)")
        self.section_label_edit.textChanged.connect(self._update_preview)
        grid.addWidget(self.section_label_edit, 2, 1, 1, 2)

        btn_next_id = QPushButton("Prossimo Run ID libero")
        btn_next_id.clicked.connect(self._suggest_next_run_id)
        grid.addWidget(btn_next_id, 2, 3)

        self.existing_info_lbl = QLabel("")
        self.existing_info_lbl.setStyleSheet("color:#455a64;")
        grid.addWidget(self.existing_info_lbl, 2, 4, 1, 3)

        return box

    # ------------------------------------------------------------------
    # Field Factory Helpers
    # ------------------------------------------------------------------
    def _add_rl_int(
        self,
        form: QFormLayout,
        col: str,
        label: str,
        min_v: int,
        max_v: int,
        step: int,
        tooltip: str,
    ) -> QSpinBox:
        sb = QSpinBox()
        sb.setRange(min_v, max_v)
        sb.setSingleStep(step)
        sb.setToolTip(tooltip)
        sb.valueChanged.connect(self._on_param_changed)
        self.rl_widgets[col] = sb
        row_w = QWidget()
        hl = QHBoxLayout(row_w)
        hl.setContentsMargins(0, 0, 0, 0)
        hl.addWidget(sb, 1)
        hl.addWidget(make_badge("run_list"))
        form.addRow(QLabel(label), row_w)
        return sb

    def _add_rl_float(
        self,
        form: QFormLayout,
        col: str,
        label: str,
        min_v: float,
        max_v: float,
        decimals: int,
        step: float,
        tooltip: str,
    ) -> QDoubleSpinBox:
        sb = QDoubleSpinBox()
        sb.setRange(min_v, max_v)
        sb.setDecimals(decimals)
        sb.setSingleStep(step)
        sb.setToolTip(tooltip)
        sb.valueChanged.connect(self._on_param_changed)
        self.rl_widgets[col] = sb
        row_w = QWidget()
        hl = QHBoxLayout(row_w)
        hl.setContentsMargins(0, 0, 0, 0)
        hl.addWidget(sb, 1)
        hl.addWidget(make_badge("run_list"))
        form.addRow(QLabel(label), row_w)
        return sb

    def _add_rl_combo(
        self,
        form: QFormLayout,
        col: str,
        label: str,
        items: List[Tuple[str, int]],
        tooltip: str,
    ) -> QComboBox:
        cb = QComboBox()
        for txt, val in items:
            cb.addItem(txt, val)
        cb.setToolTip(tooltip)
        cb.currentIndexChanged.connect(self._on_param_changed)
        self.rl_widgets[col] = cb
        row_w = QWidget()
        hl = QHBoxLayout(row_w)
        hl.setContentsMargins(0, 0, 0, 0)
        hl.addWidget(cb, 1)
        hl.addWidget(make_badge("run_list"))
        form.addRow(QLabel(label), row_w)
        return cb

    def _add_cli_bool(
        self,
        form: QFormLayout,
        flag: str,
        label: str,
        default_val: bool,
        tooltip: str,
    ) -> QCheckBox:
        chk = QCheckBox(f"Default: {'ON (1)' if default_val else 'OFF (0)'}")
        chk.setChecked(default_val)
        chk.setToolTip(tooltip)
        chk.toggled.connect(self._update_preview)
        self.cli_widgets[flag] = (chk, default_val, "bool")
        row_w = QWidget()
        hl = QHBoxLayout(row_w)
        hl.setContentsMargins(0, 0, 0, 0)
        hl.addWidget(chk, 1)
        hl.addWidget(make_badge("CLI"))
        form.addRow(QLabel(label), row_w)
        return chk

    def _add_cli_int(
        self,
        form: QFormLayout,
        flag: str,
        label: str,
        default_val: int,
        min_v: int,
        max_v: int,
        tooltip: str,
    ) -> QSpinBox:
        sb = QSpinBox()
        sb.setRange(min_v, max_v)
        sb.setValue(default_val)
        sb.setToolTip(tooltip)
        sb.valueChanged.connect(self._update_preview)
        self.cli_widgets[flag] = (sb, default_val, "int")
        row_w = QWidget()
        hl = QHBoxLayout(row_w)
        hl.setContentsMargins(0, 0, 0, 0)
        hl.addWidget(sb, 1)
        hl.addWidget(make_badge("CLI"))
        form.addRow(QLabel(label), row_w)
        return sb

    def _add_cli_float(
        self,
        form: QFormLayout,
        flag: str,
        label: str,
        default_val: float,
        min_v: float,
        max_v: float,
        decimals: int,
        step: float,
        tooltip: str,
    ) -> QDoubleSpinBox:
        sb = QDoubleSpinBox()
        sb.setRange(min_v, max_v)
        sb.setDecimals(decimals)
        sb.setSingleStep(step)
        sb.setValue(default_val)
        sb.setToolTip(tooltip)
        sb.valueChanged.connect(self._update_preview)
        self.cli_widgets[flag] = (sb, default_val, "float")
        row_w = QWidget()
        hl = QHBoxLayout(row_w)
        hl.setContentsMargins(0, 0, 0, 0)
        hl.addWidget(sb, 1)
        hl.addWidget(make_badge("CLI"))
        form.addRow(QLabel(label), row_w)
        return sb

    def _add_fixed_row(self, form: QFormLayout, name: str, value: str, note: str) -> None:
        row_w = QWidget()
        hl = QHBoxLayout(row_w)
        hl.setContentsMargins(0, 0, 0, 0)
        val_lbl = QLabel(f"<b>{value}</b>  <span style='color:#546e7a;'>{note}</span>")
        val_lbl.setTextInteractionFlags(Qt.TextSelectableByMouse)
        hl.addWidget(val_lbl, 1)
        hl.addWidget(make_badge("Modello"))
        form.addRow(QLabel(name), row_w)

    def _cdef_bool(self, key: str, fallback: bool) -> bool:
        val = self.common_defaults.get(key)
        if val is None:
            return fallback
        return val.lower() in ("true", "1")

    def _cdef_int(self, key: str, fallback: int) -> int:
        val = self.common_defaults.get(key)
        if val is None:
            return fallback
        try:
            return int(float(val))
        except ValueError:
            return fallback

    def _cdef_float(self, key: str, fallback: float) -> float:
        val = self.common_defaults.get(key)
        if val is None:
            return fallback
        try:
            return float(val)
        except ValueError:
            return fallback

    # ------------------------------------------------------------------
    # Tab 1: Generale & Geometria
    # ------------------------------------------------------------------
    def _build_tab_general(self) -> QWidget:
        w = QWidget()
        layout = QHBoxLayout(w)

        left = QGroupBox("Parametri run_list.txt — Run & Geometria")
        lf = QFormLayout(left)
        self._add_rl_int(lf, "Run", "Run ID (iniziale):", 0, 999999, 1, "Identificativo intero univoco in run_list.txt (colonna 0).")
        self._add_rl_int(lf, "nEvt", "Numero eventi (nEvt):", 1, 1000000, 100, "Numero di eventi da simulare per run (colonna 1).")
        self._add_rl_combo(
            lf,
            "Electronics",
            "Elettronica / ASIC:",
            [("0 — APV25", 0), ("1 — TIGER", 1), ("2 — TORA", 2)],
            "Tipo di frontend ASIC (colonna 24): 0=APV, 1=TIGER, 2=TORA.",
        )
        self._add_rl_float(
            lf, "Strip_Pitch", "Strip Pitch [mm]:", 0.05, 10.0, 3, 0.05,
            "Passo delle strip di readout [mm] (colonna 25, default u-RWELL 0.4 mm).",
        )
        self._add_rl_float(
            lf, "Drift_Gap", "Drift Gap [mm]:", 0.5, 50.0, 2, 0.5,
            "Spessore della gap di deriva del gas [mm] (colonna 26, default u-RWELL 6.0 mm; deve essere > 0).",
        )

        # Derived info label
        self.geo_summary_lbl = QLabel("")
        self.geo_summary_lbl.setStyleSheet("color:#1f4e79; padding-top:6px;")
        self.geo_summary_lbl.setWordWrap(True)
        lf.addRow("Stima geometria:", self.geo_summary_lbl)

        right_col = QVBoxLayout()

        cli_box = QGroupBox("Opzioni Runtime CLI (main_sim.C / Common.h)")
        cf = QFormLayout(cli_box)
        self._add_cli_int(cf, "--seed", "Random SEED:", self._cdef_int("SEED", 0), 0, 2000000000, "0 = casuale; >0 = run deterministico riproducibile.")
        self._add_cli_bool(cf, "--bfield", "Campo magnetico (Bfield):", self._cdef_bool("Bfield", False), "Abilita campo magnetico (solo Setup GEM; non implementato per u-RWELL).")
        self._add_cli_bool(cf, "--plot-hits", "Salva waveform hit (--plot-hits):", self._cdef_bool("Print_Plot_Above_Thr", False), "Salva PDF/PNG delle forme d'onda sopra soglia.")
        self._add_cli_bool(cf, "--plot-apv-qt", "Salva istogrammi APV Q(t) (--plot-apv-qt):", self._cdef_bool("Plot_Histo_Qt_APV", False), "Salva profili medi apv_Qi_0..7 nel file ROOT.")
        self.angle_spin = QSpinBox()
        self.angle_spin.setRange(-60, 60)
        self.angle_spin.setValue(0)
        self.angle_spin.valueChanged.connect(self._update_preview)
        cf.addRow("Angolo traccia XZ [deg] (arg CLI):", self.angle_spin)
        right_col.addWidget(cli_box)

        fix_box = QGroupBox("Costanti Globali & Geometria (Common.h / Parsifal.C)")
        ff = QFormLayout(fix_box)
        self._add_fixed_row(ff, "Setup attivo:", "1 (u-RWELL Planar1D)", "Inizializzato da Initialization_rwell()")
        self._add_fixed_row(ff, "Numero strip minimo:", "50 (adattivo)", "Espanso automaticamente per angoli grandi / pitch fini")
        self._add_fixed_row(ff, "Finestra temporale (n_ns):", f"{self.common_defaults.get('n_ns', '1500')} ns", "+ n_ns_buffer = 500 ns")
        self._add_fixed_row(ff, "Carica elementare (ele_to_fC):", self.common_defaults.get("ele_to_fC", "1.6e-4"), "fC / elettrone")
        self._add_fixed_row(ff, "fast_simulation:", self.common_defaults.get("fast_simulation", "true"), "Generazione diretta del segnale senza oggetti intermedi")
        self._add_fixed_row(ff, "Write_Output_File:", self.common_defaults.get("Write_Output_File", "true"), "Scrive TTree in data/<run>/")
        right_col.addWidget(fix_box)
        right_col.addStretch()

        layout.addWidget(left, 1)
        layout.addLayout(right_col, 1)
        return w

    # ------------------------------------------------------------------
    # Tab 2: Ionizzazione
    # ------------------------------------------------------------------
    def _build_tab_ionization(self) -> QWidget:
        w = QWidget()
        layout = QHBoxLayout(w)

        cli_box = QGroupBox("Parametri Runtime — Ionizzazione & Raggi Delta")
        cf = QFormLayout(cli_box)
        self._add_cli_bool(
            cf, "--delta-rays", "Raggi delta + coda Rutherford:", self._cdef_bool("Enable_Delta_Rays", True),
            "Abilita range laterale dei raggi delta e coda Rutherford >200 e- (default ON).",
        )
        self._add_cli_int(
            cf, "--delta-ray-max-e", "Max elettroni coda delta-ray:", self._cdef_int("Delta_Ray_Max_Elec", 2000),
            4, 20000, "Numero massimo elettroni secondari nella coda estesa (~52 keV per 2000 e-; <=200 disabilita estensione).",
        )
        self._add_cli_bool(
            cf, "--cathode-delta", "Delta estratti dal catodo (FR4+Cu):", self._cdef_bool("Enable_Cathode_Delta_Rays", True),
            "Abilita raggi delta estratti dal catodo PCB (1.6 mm FR4 + 15 um Cu, default ON).",
        )
        self._add_cli_float(
            cf, "--cathode-delta-prob", "Probabilità delta dal catodo (0°):", self._cdef_float("Cathode_Delta_Prob", 0.046),
            0.0, 1.0, 4, 0.005, "Probabilità per muone a 0° di estrarre un raggio delta dal catodo (T_exit > 5 keV; default 0.046).",
        )
        cf.addRow(QLabel("<i>Nota: lo spessore del gas (Drift_Gap) nella scheda 1 scala linearmente il numero medio di cluster primari.</i>"))

        fix_box = QGroupBox("Modello Fisico Ionizzazione (Particle.C / Ionization.C / Common.h)")
        ff = QFormLayout(fix_box)
        self._add_fixed_row(ff, "Miscela gas (u-RWELL, ParticleID=2):", "Ar / CO2 / CF4 (45:15:40)", "@ 0.5 kV/cm")
        self._add_fixed_row(ff, "MeanPrimary (1 mm):", "4.96 cluster/mm", "~29.8 cluster primari in 6.0 mm di gap")
        self._add_fixed_row(ff, "Miscela gas (GEM, ParticleID=1):", "Ar / iC4H10 (90:10)", "MeanPrimary = 3.60032 cluster/mm @ 1.5 kV/cm")
        self._add_fixed_row(ff, "CDF elettroni secondari:", "Tabella 1..200 e-", "Estesa via legge di Rutherford se --delta-rays 1")
        self._add_fixed_row(ff, "NO_PrimaryIonization:", self.common_defaults.get("NO_PrimaryIonization", "false"), "Switch debug in Common.h")
        self._add_fixed_row(ff, "NO_SecondaryIonization:", self.common_defaults.get("NO_SecondaryIonization", "false"), "Switch debug in Common.h")
        self._add_fixed_row(ff, "Single_Electron:", self.common_defaults.get("Single_Electron", "false"), "Modalità singolo elettrone di test")
        self._add_fixed_row(ff, "Fix_Ionization / FIX_IONIZATION:", f"{self.common_defaults.get('Fix_Ionization', 'false')} / {self.common_defaults.get('FIX_IONIZATION', '100')}", "Ionizzazione fissa di debug")

        layout.addWidget(cli_box, 1)
        layout.addWidget(fix_box, 1)
        return w

    # ------------------------------------------------------------------
    # Tab 3: Deriva Elettroni
    # ------------------------------------------------------------------
    def _build_tab_drift(self) -> QWidget:
        w = QWidget()
        layout = QHBoxLayout(w)

        left = QGroupBox("Parametri run_list.txt — Diffusione di Deriva")
        lf = QFormLayout(left)
        self._add_rl_float(
            lf, "SpaceDiffFctr", "Fattore diffusione spaziale (SpaceDiffFctr):", 0.0, 10.0, 3, 0.1,
            "Fattore moltiplicativo sulla diffusione trasversale (colonna 3, default fisico = 1.0).",
        )
        self._add_rl_float(
            lf, "TimeDiffFctr", "Fattore diffusione temporale (TimeDiffFctr):", 0.0, 10.0, 3, 0.1,
            "Fattore moltiplicativo sulla diffusione longitudinale/temporale (colonna 4, default fisico = 1.0).",
        )
        self.drift_est_lbl = QLabel("")
        self.drift_est_lbl.setStyleSheet("color:#1f4e79; padding-top:8px;")
        self.drift_est_lbl.setWordWrap(True)
        lf.addRow("Stima a metà gap:", self.drift_est_lbl)

        right_col = QVBoxLayout()
        cli_box = QGroupBox("Parametri Runtime CLI — Deriva")
        cf = QFormLayout(cli_box)
        self._add_cli_float(
            cf, "--drift-slope", "Drift Time Slope [ns/cm]:", self._cdef_float("Drift_Time_Slope", 100.0),
            1.0, 500.0, 2, 5.0, "Pendenza tempo di deriva u-RWELL (TemporalShiftDrift[1], default 100.0 ns/cm -> v_d = 10 cm/us).",
        )
        right_col.addWidget(cli_box)

        fix_box = QGroupBox("Parametri Legge di Fick & Deriva (ElectronDrift.C, Setup 1 u-RWELL)")
        ff = QFormLayout(fix_box)
        self._add_fixed_row(ff, "SpatialDiffusionFick[0] (sigma0):", "0.000234 cm (2.34 um)", "Termine costante trasversale")
        self._add_fixed_row(ff, "SpatialDiffusionFick[1] (D_T):", "0.011846 cm/sqrt(cm)", "118.5 um/sqrt(cm), sigma_T(z)=sqrt(s0^2 + D_T^2*z)")
        self._add_fixed_row(ff, "TemporalShiftDrift[0] (t0):", "120 ns", "Offset temporale di deriva")
        self._add_fixed_row(ff, "TemporalDiffusionFick[0] (sigma0):", "3.2926 ns", "Termine costante longitudinale")
        self._add_fixed_row(ff, "TemporalDiffusionFick[1] (D_L,t):", "7.0622 ns/sqrt(cm)", "sigma_t(z)=sqrt(s0^2 + D_L,t^2*z)")
        self._add_fixed_row(ff, "NO_Drift:", self.common_defaults.get("NO_Drift", "false"), "Switch debug in Common.h")
        right_col.addWidget(fix_box)
        right_col.addStretch()

        layout.addWidget(left, 1)
        layout.addLayout(right_col, 1)
        return w

    # ------------------------------------------------------------------
    # Tab 4: Amplificazione & Coda Ionica
    # ------------------------------------------------------------------
    def _build_tab_gain(self) -> QWidget:
        w = QWidget()
        layout = QHBoxLayout(w)

        left = QGroupBox("Parametri run_list.txt — Guadagno & Coda Ionica")
        lf = QFormLayout(left)
        self._add_rl_float(
            lf, "DetGain", "Guadagno medio detector (DetGain):", 1.0, 500000.0, 1, 100.0,
            "Guadagno medio del detector (colonna 9). Es. APV 460..12000, TIGER 163..8082.",
        )
        self._add_rl_float(
            lf, "GainFctr", "Fattore di tuning guadagno (GainFctr):", 0.01, 20.0, 3, 0.05,
            "Fattore di scala del guadagno effettivo (colonna 2, es. 2.75).",
        )
        self._add_rl_float(
            lf, "IT_Length", "Durata coda ionica (IT_Length) [ns]:", 0.0, 1000.0, 2, 5.0,
            "Lunghezza / scala temporale della coda ionica [ns] (colonna 12, usata in mode 0/1; default 35 ns).",
        )
        self._add_rl_float(
            lf, "IT_ratio", "Frazione ionica Ion/(Ion+e) (IT_ratio):", 0.0, 1.0, 3, 0.05,
            "Frazione di carica indotta dalla componente ionica lenta (colonna 13, es. 0.75).",
        )
        self.gain_eff_lbl = QLabel("")
        self.gain_eff_lbl.setStyleSheet("color:#1f4e79; padding-top:8px;")
        self.gain_eff_lbl.setWordWrap(True)
        lf.addRow("Guadagno effettivo:", self.gain_eff_lbl)

        right_col = QVBoxLayout()
        cli_box = QGroupBox("Parametri Runtime CLI — Micro-well, Coda Ionica & Slope")
        cf = QFormLayout(cli_box)
        self._add_cli_int(
            cf, "--ion-tail-mode", "Forma coda ionica (Ion_Tail_Mode):", self._cdef_int("Ion_Tail_Mode", 2),
            0, 2, "0 = boxcar, 1 = esponenziale, 2 = box+exp (default Garfield++ Ar/CO2/CF4).",
        )
        self._add_cli_float(
            cf, "--it-box", "Plateau box coda ionica [ns]:", self._cdef_float("Ion_Tail_Box_ns", 23.1),
            0.0, 500.0, 2, 1.0, "Durata plateau box per Ion_Tail_Mode == 2 (default 23.1 ns).",
        )
        self._add_cli_float(
            cf, "--it-tail", "Decadimento exp coda ionica [ns]:", self._cdef_float("Ion_Tail_Exp_ns", 32.0),
            0.0, 500.0, 2, 1.0, "Costante di decadimento esponenziale tau per Ion_Tail_Mode == 2 (default 32.0 ns).",
        )
        self._add_cli_float(
            cf, "--microwell-pitch", "Passo griglia micro-well [mm]:", self._cdef_float("MicroWell_Pitch_mm", 0.140),
            0.0, 2.0, 3, 0.01, "Snapping su griglia esagonale micro-well u-RWELL [mm] (default 0.140; 0 = OFF).",
        )
        self._add_cli_float(
            cf, "--gain-slope", "Gain slope exponent (beta):", 1.0, 0.1, 5.0, 3, 0.05,
            "Scala pendenza log-gain attorno a --gain-pivot: G' = G0 * (G/G0)^beta (default 1.0).",
        )
        self._add_cli_float(
            cf, "--gain-pivot", "Gain pivot G0:", 0.0, 0.0, 100000.0, 1, 100.0,
            "Guadagno pivot G0 per --gain-slope (<=0 disabilitato).",
        )
        right_col.addWidget(cli_box)

        fix_box = QGroupBox("Costanti Amplificazione (DetectorGain.C / Common.h)")
        ff = QFormLayout(fix_box)
        self._add_fixed_row(ff, "Polya theta (u-RWELL):", "0.85", "alpha = 1 + theta = 1.85 (GEM: theta = 0.5)")
        self._add_fixed_row(ff, "NO_Gain / NO_Ion_Tail:", f"{self.common_defaults.get('NO_Gain', 'false')} / {self.common_defaults.get('NO_Ion_Tail', 'false')}", "Switch debug in Common.h")
        self._add_fixed_row(ff, "Fix_Gain / FIX_GAIN:", f"{self.common_defaults.get('Fix_Gain', 'false')} / {self.common_defaults.get('FIX_GAIN', '1230')}", "Guadagno fisso di debug")
        right_col.addWidget(fix_box)
        right_col.addStretch()

        layout.addWidget(left, 1)
        layout.addLayout(right_col, 1)
        return w

    # ------------------------------------------------------------------
    # Tab 5: Strato Resistivo
    # ------------------------------------------------------------------
    def _build_tab_resistive(self) -> QWidget:
        w = QWidget()
        layout = QHBoxLayout(w)

        left = QGroupBox("Parametri run_list.txt — Modello Resistivo Riegler (DLC)")
        lf = QFormLayout(left)
        self._add_rl_float(
            lf, "Resistive_sq_MOhm", "Resistività DLC R_sq [MOhm/sq]:", 0.1, 10000.0, 2, 5.0,
            "Resistenza superficiale dello strato DLC [MOhm/sq] (colonna 5, default 82.5 MOhm/sq).",
        )
        self._add_rl_float(
            lf, "Resistive_d1_mm", "Spessore isolante d1 [mm]:", 0.005, 5.0, 4, 0.005,
            "Spessore del dielettrico (Kapton/prepreg) tra strip e DLC [mm] (colonna 6, default 0.050 mm).",
        )
        self._add_rl_float(
            lf, "Resistive_eps_r1", "Permittività dielettrica eps_r1:", 1.0, 20.0, 2, 0.1,
            "Costante dielettrica relativa dell'isolante (colonna 7, Kapton/prepreg = 3.5).",
        )
        self._add_rl_float(
            lf, "Resistive_hq_mm", "Altezza valanga sopra DLC h_q [mm]:", 0.005, 5.0, 4, 0.005,
            "Altezza effettiva della valanga sopra lo strato DLC [mm] (colonna 8, default 0.103 mm).",
        )
        self.res_tau_lbl = QLabel("")
        self.res_tau_lbl.setStyleSheet("color:#1f4e79; padding-top:8px;")
        self.res_tau_lbl.setWordWrap(True)
        lf.addRow("Parametri derivati Riegler:", self.res_tau_lbl)

        right_col = QVBoxLayout()
        cli_box = QGroupBox("Parametri Runtime CLI — Resistivo, Crosstalk & FE Coupling (R3+R4)")
        cf = QFormLayout(cli_box)
        self._add_cli_int(
            cf, "--substrip-bins", "Sub-strip bins (Resistive_SubStrip_Bins):", self._cdef_int("Resistive_SubStrip_Bins", 8),
            1, 32, "Suddivisioni sub-strip per il kernel di induzione Riegler (1..32, default 8).",
        )
        self._add_cli_float(
            cf, "--crosstalk", "Crosstalk capacitivo nearest-neighbor:", self._cdef_float("Capacitive_Crosstalk", 0.0),
            0.0, 0.25, 3, 0.01, "Frazione lineare di crosstalk capacitivo tra strip adiacenti [0..0.25] (default 0.0).",
        )
        self._add_cli_bool(
            cf, "--fe-coupling", "Accoppiamento FE R3+R4 (--fe-coupling):", self._cdef_bool("Enable_FE_Coupling", False),
            "Attiva R3 (Top-Cu a massa in Riegler) + R3/R4 ODE circuitale multi-strip CSA (default OFF).",
        )
        self._add_cli_float(
            cf, "--resistive-d2", "Altezza Top-Cu d_top (--resistive-d2) [mm]:", self._cdef_float("Resistive_d2_mm", 0.050),
            0.010, 1.0, 3, 0.005, "Altezza piano Top-Cu perforato sopra DLC [mm] con --fe-coupling 1 (default 0.050 mm).",
        )
        self._add_cli_float(
            cf, "--resistive-eps2", "Permittività Top-Cu eps_top (--resistive-eps2):", self._cdef_float("Resistive_eps_r2", 2.86),
            1.0, 10.0, 2, 0.05, "Permittività effettiva del Kapton perforato 50 um (default 2.86).",
        )
        self._add_cli_float(
            cf, "--strip-width", "Larghezza strip w (--strip-width) [mm]:", self._cdef_float("Strip_Width_mm", -1.0),
            -1.0, 5.0, 3, 0.05, "Larghezza strip [mm] (<=0 = auto da tabella pitch IDEA: 0.15/0.60/1.00/1.40 mm).",
        )
        self._add_cli_float(
            cf, "--strip-length", "Lunghezza strip L (--strip-length) [cm]:", self._cdef_float("Strip_Length_cm", 40.0),
            1.0, 200.0, 1, 5.0, "Lunghezza attiva delle strip [cm] (default 40.0 cm per APV e TIGER).",
        )
        self._add_cli_float(
            cf, "--fanout-length", "Lunghezza fan-out (--fanout-length) [cm]:", self._cdef_float("Fanout_Length_cm", 10.0),
            0.0, 50.0, 1, 1.0, "Lunghezza piste fan-out FR4 senza GND [cm] (default 10.0 cm; 0 disattiva).",
        )
        self._add_cli_float(
            cf, "--fe-rin", "Resistenza ingresso CSA R_in (--fe-rin) [Ohm]:", self._cdef_float("FE_R_in_Ohm", -1.0),
            -1.0, 2000.0, 1, 10.0, "Resistenza ingresso CSA [Ohm] (<=0 = auto per ASIC: APV=350, TIGER=180, TORA=200).",
        )
        self._add_cli_float(
            cf, "--fe-cin", "Capacità ingresso CSA C_in (--fe-cin) [pF]:", self._cdef_float("FE_C_in_pF", -1.0),
            -1.0, 2000.0, 1, 10.0, "Capacità effettiva ingresso CSA [pF] (<=0 = auto per ASIC: APV=220, TIGER=300, TORA=250).",
        )
        right_col.addWidget(cli_box)

        fix_box = QGroupBox("Costanti & Switch Strato Resistivo (Resistive.C / Common.h)")
        ff = QFormLayout(fix_box)
        self._add_fixed_row(ff, "NO_Resistive:", self.common_defaults.get("NO_Resistive", "false"), "Disabilita diffusione resistiva")
        self._add_fixed_row(ff, "NO_Capacitive:", self.common_defaults.get("NO_Capacitive", "true"), "Switch modello capacitivo legacy")
        self._add_fixed_row(ff, "Cache kernel Riegler:", "Automatica", "Ricostruita se cambiano pitch, R_sq, d1, eps_r1, h_q, d2")
        right_col.addWidget(fix_box)
        right_col.addStretch()

        layout.addWidget(left, 1)
        layout.addLayout(right_col, 1)
        return w

    # ------------------------------------------------------------------
    # Tab 6: Elettronica & Rumore
    # ------------------------------------------------------------------
    def _build_tab_electronics(self) -> QWidget:
        w = QWidget()
        layout = QVBoxLayout(w)

        top_row = QHBoxLayout()
        # Common noise & FFT
        com_box = QGroupBox("Rumore, Soglia Generale & Filtro FFT (run_list.txt)")
        cf = QFormLayout(com_box)
        self._add_rl_float(cf, "Noise_fC", "Rumore di ingresso (Noise_fC) [fC]:", 0.0, 50.0, 3, 0.05, "Rumore ENC [fC] (colonna 10). Es. APV 0.5, TIGER 0.7, TORA 1.0.")
        self._add_rl_float(cf, "Thr_fC", "Soglia generale (Thr_fC) [fC]:", 0.0, 100.0, 3, 0.1, "Soglia generale [fC] (colonna 11).")
        self._add_rl_float(cf, "FFT_fmin", "FFT high-pass f_min [Hz]:", 0.0, 1e9, 1, 100.0, "Taglio passa-alto FFT [Hz] (colonna 22; 0 = OFF).")
        self._add_rl_float(cf, "FFT_fmax", "FFT low-pass f_max [Hz]:", 0.0, 1e9, 1, 100.0, "Taglio passa-basso FFT [Hz] (colonna 23; 0 = OFF).")
        top_row.addWidget(com_box, 1)

        # Runtime electronics switches
        sw_box = QGroupBox("Switch Runtime CLI — Elettronica & Rumore")
        sf = QFormLayout(sw_box)
        self._add_cli_bool(sf, "--no-noise", "Disabilita rumore (--no-noise):", self._cdef_bool("NO_Noise", False), "Spegne completamente il rumore elettronico.")
        self._add_cli_bool(sf, "--no-sat", "Disabilita saturazione (--no-sat):", self._cdef_bool("NO_Saturation", False), "Rimuove il tetto di saturazione dell'ASIC.")
        self._add_cli_bool(sf, "--no-fft", "Disabilita FFT (--no-fft):", self._cdef_bool("NO_FFT", False), "Salta il filtro FFT.")
        self._add_cli_bool(sf, "--gaussian-noise", "Rumore Gaussiano calibrato (APV/TIGER):", self._cdef_bool("Gaussian_Noise_APV_TIGER", True), "Rumore bianco Gaussiano calibrato con cache (default ON; sempre ON per TORA).")
        self._add_cli_bool(sf, "--recalib-noise", "Forza ricalibrazione rumore:", self._cdef_bool("Recalib_Noise", False), "Ignora cache src/Electronics/noise_calib.txt.")
        top_row.addWidget(sw_box, 1)
        layout.addLayout(top_row)

        # 3 ASIC boxes side by side
        asic_row = QHBoxLayout()

        # APV25
        self.apv_group = QGroupBox("APV25 (Electronics = 0)")
        af = QFormLayout(self.apv_group)
        self._add_rl_float(af, "APV_ped", "APV pedestal std (APV_ped):", 0.0, 50.0, 3, 0.05, "Deviazione standard piedistallo APV (colonna 14, es. 1.15).")
        self._add_rl_float(af, "APV_thr", "APV threshold factor (APV_thr):", 0.0, 20.0, 3, 0.05, "Fattore soglia APV (colonna 15, es. 0.8).")
        self._add_cli_float(af, "--apv-sat", "Saturazione APV [ADC]:", self._cdef_float("saturation_APV", 2020.0), 100.0, 10000.0, 1, 20.0, "Tetto di saturazione APV25 [ADC] (default 2020 ~67.3 fC).")
        self._add_cli_bool(af, "--apv-clock-jitter", "APV 25 ns clock jitter:", self._cdef_bool("APV_Clock_Jitter", False), "Jitter fase clock 40 MHz per evento (default OFF).")
        self._add_fixed_row(af, "tau / timestep / timebin:", "50 ns / 25 ns / 27", "Shaping CR-RC APV25")
        self._add_fixed_row(af, "fC_to_ADC / sigma_sat:", "30 ADC/fC / 90 ADC", "Common.h")
        asic_row.addWidget(self.apv_group, 1)

        # TIGER
        self.tiger_group = QGroupBox("TIGER (Electronics = 1)")
        tf = QFormLayout(self.tiger_group)
        self._add_rl_float(tf, "TIGER_E_fC_thr", "TIGER E-branch thr [fC]:", 0.0, 100.0, 3, 0.2, "Soglia ramo Energia TIGER [fC] (colonna 16, es. 6.4).")
        self._add_rl_float(tf, "TIGER_T_fC_thr", "TIGER T-branch thr [fC]:", 0.0, 100.0, 3, 0.2, "Soglia ramo Tempo TIGER [fC] (colonna 17, es. 6.4).")
        self._add_cli_float(tf, "--tiger-thr-sigma", "Dispersione soglia canali [fC]:", self._cdef_float("TIGER_Thr_Sigma_fC", 1.8), 0.0, 20.0, 2, 0.1, "Dispersione canale-per-canale TIGER [fC] (default 1.8; 0 = OFF).")
        self._add_fixed_row(tf, "timestep / jitter:", "6.25 ns / 2 ns", "enable_tfine_tiger = true")
        self._add_fixed_row(tf, "gain / int_time:", "12.7 mV/fC / 6", "Common.h")
        self._add_fixed_row(tf, "saturation / sigma:", "622 mV / 25 mV", "~49.0 fC +/- 2.0 fC")
        asic_row.addWidget(self.tiger_group, 1)

        # TORA
        self.tora_group = QGroupBox("TORA (Electronics = 2)")
        tof = QFormLayout(self.tora_group)
        self._add_rl_float(tof, "TORA_thr_rise", "TORA rising thr [fC]:", 0.0, 100.0, 3, 0.2, "Soglia fronte di salita TORA [fC] (colonna 18, es. 6.0).")
        self._add_rl_float(tof, "TORA_thr_trail", "TORA trailing thr [fC]:", 0.0, 100.0, 3, 0.2, "Soglia fronte di discesa TORA [fC] (colonna 19, es. 6.0).")
        self._add_rl_float(tof, "TORA_gain", "TORA gain [mV/fC]:", 0.0, 100.0, 2, 0.5, "Guadagno front-end TORA [mV/fC] (colonna 20, es. 12.0).")
        self._add_rl_float(tof, "TORA_tau", "TORA shaping tau [ns]:", 0.0, 1000.0, 1, 10.0, "Tempo di shaping TORA [ns] (colonna 21, es. 150).")
        self._add_cli_int(tof, "--tora-shaper", "TORA shaper order:", self._cdef_int("TORA_shaper_order", 3), 1, 3, "1 = 1st-order, 3 = 3rd-order (default 3).")
        self._add_cli_bool(tof, "--tora-shaper-cc", "TORA Bessel complex-pole:", self._cdef_bool("TORA_Shaper_CC", False), "Shaper Bessel 3° ordine (1 polo reale + 2 c.c.).")
        self._add_cli_bool(tof, "--tora-tot-charge", "TORA ToT linear charge:", self._cdef_bool("TORA_ToT_Charge", False), "Estrazione carica ballistic linear-ToT (passo TDC 5 ns).")
        self._add_fixed_row(tof, "timestep / sat / sigma:", "5 ns / 600 mV / 15 mV", "Common.h")
        asic_row.addWidget(self.tora_group, 1)

        layout.addLayout(asic_row)
        layout.addStretch()
        return w

    # ------------------------------------------------------------------
    # Tab 7: Ricostruzione
    # ------------------------------------------------------------------
    def _build_tab_reconstruction(self) -> QWidget:
        w = QWidget()
        layout = QHBoxLayout(w)

        cli_box = QGroupBox("Parametri Runtime CLI — Clusterizzazione & uTPC")
        cf = QFormLayout(cli_box)
        self._add_cli_float(
            cf, "--cluster-dt", "Max gap temporale cluster [ns]:", self._cdef_float("Cluster_Max_dT_ns", 250.0),
            -1.0, 5000.0, 1, 10.0, "Gap temporale massimo tra hit consecutivi in un cluster (default 250 ns; <=0 disabilita taglio).",
        )
        self._add_cli_float(
            cf, "--t0-tpc", "Override uTPC T0 [ns]:", self._cdef_float("T0_TPC_Override", -1.0),
            -10.0, 1000.0, 1, 5.0, "Override manuale di T0 per uTPC (<0 = automatico per setup/ASIC).",
        )

        fix_box = QGroupBox("Costanti Ricostruzione & Analisi (Common.h / HVscan.C)")
        ff = QFormLayout(fix_box)
        self._add_fixed_row(ff, "dead_strip:", self.common_defaults.get("dead_strip", "2"), "Numero massimo di strip mancanti/morte tollerate in un cluster")
        self._add_fixed_row(ff, "TPC_min_hit:", self.common_defaults.get("TPC_min_hit", "3"), "Minimo numero di hit per fit lineare uTPC")
        self._add_fixed_row(ff, "extra_gap_range:", f"{self.common_defaults.get('extra_gap_range', '1.5')} mm", "Margine fuori [0, gap] per evitare clipping ai bordi")
        self._add_fixed_row(ff, "NO_Hit / NO_Cluster:", f"{self.common_defaults.get('NO_Hit', 'false')} / {self.common_defaults.get('NO_Cluster', 'false')}", "Switch debug in Common.h")
        self._add_fixed_row(ff, "NO_uTPC_Correction:", self.common_defaults.get("NO_uTPC_Correction", "true"), "Switch correzione uTPC in Common.h")
        self._add_fixed_row(ff, "sigma_tel_um (HVscan.C):", "30.0 um", "Contributo telescopio sommato in quadratura alla risoluzione spaziale")

        layout.addWidget(cli_box, 1)
        layout.addWidget(fix_box, 1)
        return w

    # ------------------------------------------------------------------
    # Tab 8: Generatore Scan
    # ------------------------------------------------------------------
    def _build_tab_scan(self) -> QWidget:
        w = QWidget()
        layout = QVBoxLayout(w)

        info = QLabel(
            "In <b>Modalità Nuovo Scan</b> viene generato un blocco di run consecutivi a partire dal "
            "<b>Run ID iniziale</b> (scheda 1), variando uno o due parametri di <code>run_list.txt</code> "
            "mentre tutti gli altri restano quelli impostati nelle schede 1-6."
        )
        info.setWordWrap(True)
        layout.addWidget(info)

        # Quick scan presets
        preset_box = QGroupBox("Preset Scan Rapidi")
        pl = QHBoxLayout(preset_box)
        self.scan_preset_combo = QComboBox()
        for name in PRESET_SCANS:
            self.scan_preset_combo.addItem(name)
        pl.addWidget(self.scan_preset_combo, 1)
        btn_apply_preset = QPushButton("Applica Preset")
        btn_apply_preset.clicked.connect(self._apply_scan_preset)
        pl.addWidget(btn_apply_preset)
        layout.addWidget(preset_box)

        # Primary sweep config
        sweep_box = QGroupBox("Configurazione Parametro Scansionato")
        sg = QGridLayout(sweep_box)

        sg.addWidget(QLabel("Parametro primario:"), 0, 0)
        self.scan_col1_combo = QComboBox()
        for col in COLUMNS[1:]:
            self.scan_col1_combo.addItem(col)
        self.scan_col1_combo.setCurrentText("DetGain")
        self.scan_col1_combo.currentIndexChanged.connect(self._update_preview)
        sg.addWidget(self.scan_col1_combo, 0, 1)

        sg.addWidget(QLabel("Generazione:"), 0, 2)
        self.scan_gen_combo = QComboBox()
        self.scan_gen_combo.addItems(["Lista personalizzata", "Lineare (start..stop)", "Logaritmica (start..stop)"])
        self.scan_gen_combo.currentIndexChanged.connect(self._on_scan_gen_mode_changed)
        sg.addWidget(self.scan_gen_combo, 0, 3)

        # Start / Stop / N points row
        sg.addWidget(QLabel("Start:"), 1, 0)
        self.scan_start_spin = QDoubleSpinBox()
        self.scan_start_spin.setRange(-1e9, 1e9)
        self.scan_start_spin.setDecimals(4)
        self.scan_start_spin.setValue(500.0)
        sg.addWidget(self.scan_start_spin, 1, 1)

        sg.addWidget(QLabel("Stop:"), 1, 2)
        self.scan_stop_spin = QDoubleSpinBox()
        self.scan_stop_spin.setRange(-1e9, 1e9)
        self.scan_stop_spin.setDecimals(4)
        self.scan_stop_spin.setValue(10000.0)
        sg.addWidget(self.scan_stop_spin, 1, 3)

        sg.addWidget(QLabel("N punti:"), 1, 4)
        self.scan_npts_spin = QSpinBox()
        self.scan_npts_spin.setRange(2, 200)
        self.scan_npts_spin.setValue(10)
        sg.addWidget(self.scan_npts_spin, 1, 5)

        btn_gen_vals = QPushButton("Genera Lista")
        btn_gen_vals.clicked.connect(self._generate_scan_list)
        sg.addWidget(btn_gen_vals, 1, 6)

        sg.addWidget(QLabel("Valori primari (virgola):"), 2, 0)
        self.scan_vals1_edit = QLineEdit("460, 880, 1100, 1700, 2600, 3250, 5000, 6250, 9700, 12000")
        self.scan_vals1_edit.textChanged.connect(self._update_preview)
        sg.addWidget(self.scan_vals1_edit, 2, 1, 1, 6)

        # Optional 2nd coupled column
        self.scan_col2_chk = QCheckBox("2° parametro accoppiato:")
        self.scan_col2_chk.toggled.connect(self._update_preview)
        sg.addWidget(self.scan_col2_chk, 3, 0)

        self.scan_col2_combo = QComboBox()
        for col in COLUMNS[1:]:
            self.scan_col2_combo.addItem(col)
        self.scan_col2_combo.setCurrentText("GainFctr")
        self.scan_col2_combo.currentIndexChanged.connect(self._update_preview)
        sg.addWidget(self.scan_col2_combo, 3, 1)

        self.scan_vals2_edit = QLineEdit()
        self.scan_vals2_edit.setPlaceholderText("Stesso numero di valori separati da virgola (es. 2.75, 2.75, ...)")
        self.scan_vals2_edit.textChanged.connect(self._update_preview)
        sg.addWidget(self.scan_vals2_edit, 3, 2, 1, 5)

        layout.addWidget(sweep_box)

        # Summary table of generated scan points
        self.scan_table = QTableWidget(0, 5)
        self.scan_table.setHorizontalHeaderLabels(["Run ID", "ASIC", "nEvt", "Parametro 1", "Parametro 2"])
        self.scan_table.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
        self.scan_table.setEditTriggers(QTableWidget.NoEditTriggers)
        layout.addWidget(self.scan_table, 1)

        self._on_scan_gen_mode_changed()
        return w

    # ------------------------------------------------------------------
    # Tab 9: Riepilogo Tutte le Variabili
    # ------------------------------------------------------------------
    def _build_tab_all_vars(self) -> QWidget:
        w = QWidget()
        layout = QVBoxLayout(w)
        layout.addWidget(QLabel("<b>Tabella completa dei 27 parametri di run_list.txt (aggiornata in tempo reale):</b>"))
        self.summary_table = QTableWidget(len(COLUMNS), 4)
        self.summary_table.setHorizontalHeaderLabels(["Col #", "Variabile", "Valore corrente", "Categoria"])
        self.summary_table.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
        self.summary_table.setEditTriggers(QTableWidget.NoEditTriggers)
        layout.addWidget(self.summary_table)
        return w

    # ------------------------------------------------------------------
    # Preview Panel & Action Bar
    # ------------------------------------------------------------------
    def _build_preview_panel(self) -> QGroupBox:
        box = QGroupBox("Anteprima righe run_list.txt & Comando di Lancio")
        layout = QVBoxLayout(box)
        mono = QFont("Monospace", 9)

        self.preview_text = QPlainTextEdit()
        self.preview_text.setReadOnly(True)
        self.preview_text.setFont(mono)
        self.preview_text.setLineWrapMode(QPlainTextEdit.NoWrap)
        layout.addWidget(self.preview_text, 2)

        cmd_row = QHBoxLayout()
        cmd_row.addWidget(QLabel("<b>Comando CLI:</b>"))
        self.cmd_edit = QLineEdit()
        self.cmd_edit.setReadOnly(True)
        self.cmd_edit.setFont(mono)
        cmd_row.addWidget(self.cmd_edit, 1)
        btn_copy_cmd = QPushButton("Copia CLI")
        btn_copy_cmd.clicked.connect(self._copy_cli)
        cmd_row.addWidget(btn_copy_cmd)
        layout.addLayout(cmd_row)

        return box

    def _build_action_bar(self) -> QWidget:
        bar = QWidget()
        hl = QHBoxLayout(bar)
        hl.setContentsMargins(0, 2, 0, 0)

        self.valid_lbl = QLabel("")
        self.valid_lbl.setStyleSheet("font-weight:bold;")
        hl.addWidget(self.valid_lbl, 1)

        btn_copy_rows = QPushButton("Copia righe")
        btn_copy_rows.clicked.connect(self._copy_rows)
        hl.addWidget(btn_copy_rows)

        self.btn_append = QPushButton("Inserisci in run_list.txt")
        self.btn_append.setObjectName("primaryBtn")
        self.btn_append.clicked.connect(self._append_to_run_list)
        hl.addWidget(self.btn_append)

        return bar

    # ------------------------------------------------------------------
    # Data & Template Operations
    # ------------------------------------------------------------------
    def _browse_run_list(self) -> None:
        fname, _ = QFileDialog.getOpenFileName(
            self, "Seleziona run_list.txt", str(self.repo_root), "Text files (*.txt);;All files (*)"
        )
        if fname:
            self.run_list_path = Path(fname)
            self.path_edit.setText(str(self.run_list_path))
            self._reload_run_list()
            self._update_preview()

    def _reload_run_list(self) -> None:
        self.existing_runs, self.existing_errors = parse_run_list(self.run_list_path)
        self.template_combo.blockSignals(True)
        self.template_combo.clear()
        for rid in sorted(self.existing_runs.keys()):
            toks = self.existing_runs[rid]
            elec = int(float(toks[COLUMNS.index("Electronics")]))
            gain = toks[COLUMNS.index("DetGain")]
            nevt = toks[COLUMNS.index("nEvt")]
            asic_s = ASIC_SHORT.get(elec, str(elec))
            self.template_combo.addItem(f"Run {rid}  [{asic_s}, nEvt={nevt}, Gain={gain}]", rid)
        self.template_combo.blockSignals(False)

        n_runs = len(self.existing_runs)
        max_id = max(self.existing_runs.keys()) if n_runs else -1
        err_txt = f" | {len(self.existing_errors)} errori!" if self.existing_errors else " | OK"
        self.existing_info_lbl.setText(f"Run esistenti: {n_runs} (max ID: {max_id}){err_txt}")
        self.status_bar.showMessage(f"Caricato {self.run_list_path} ({n_runs} run numerici).", 4000)

    def _load_selected_template(self) -> None:
        rid = self.template_combo.currentData()
        if rid is not None:
            self._load_run_by_id(int(rid))

    def _load_run_by_id(self, rid: int) -> None:
        if rid not in self.existing_runs:
            QMessageBox.warning(self, "Run non trovato", f"Il Run ID {rid} non è presente in {self.run_list_path}.")
            return
        toks = self.existing_runs[rid]
        vals: Dict[str, float] = {}
        for col, tok in zip(COLUMNS, toks):
            try:
                vals[col] = float(tok)
            except ValueError:
                vals[col] = DEFAULT_RUN_VALUES[col]
        # Preserve current target Run ID so loading a template doesn't clobber the new ID
        current_target_id = self._get_rl_value("Run")
        vals["Run"] = current_target_id
        self._load_values(vals)
        self.status_bar.showMessage(f"Parametri caricati dal template Run {rid}.", 4000)

    def _load_values(self, vals: Dict[str, float]) -> None:
        self._updating = True
        for col, w in self.rl_widgets.items():
            v = vals.get(col, DEFAULT_RUN_VALUES[col])
            if isinstance(w, QSpinBox):
                w.setValue(int(round(v)))
            elif isinstance(w, QDoubleSpinBox):
                w.setValue(float(v))
            elif isinstance(w, QComboBox):
                idx = w.findData(int(round(v)))
                if idx >= 0:
                    w.setCurrentIndex(idx)
        self._updating = False
        self._highlight_active_asic()
        self._update_derived_labels()
        self._update_preview()

    def _suggest_next_run_id(self) -> None:
        if not self.existing_runs:
            next_id = 100
        else:
            max_id = max(self.existing_runs.keys())
            next_id = ((max_id // 10) + 1) * 10
        w = self.rl_widgets.get("Run")
        if isinstance(w, QSpinBox):
            w.setValue(next_id)

    def _get_rl_value(self, col: str) -> float:
        w = self.rl_widgets[col]
        if isinstance(w, QSpinBox):
            return float(w.value())
        if isinstance(w, QDoubleSpinBox):
            return float(w.value())
        if isinstance(w, QComboBox):
            return float(w.currentData())
        return 0.0

    # ------------------------------------------------------------------
    # Reactive UI Updates
    # ------------------------------------------------------------------
    def _on_param_changed(self) -> None:
        if self._updating:
            return
        self._highlight_active_asic()
        self._update_derived_labels()
        self._update_preview()

    def _on_mode_changed(self) -> None:
        if self.radio_scan.isChecked():
            self.tabs.setCurrentIndex(7)  # Jump to Scan Generator tab
        self._update_preview()

    def _on_scan_gen_mode_changed(self) -> None:
        custom = self.scan_gen_combo.currentIndex() == 0
        self.scan_start_spin.setEnabled(not custom)
        self.scan_stop_spin.setEnabled(not custom)
        self.scan_npts_spin.setEnabled(not custom)

    def _apply_scan_preset(self) -> None:
        name = self.scan_preset_combo.currentText()
        col, vals = PRESET_SCANS[name]
        self.scan_col1_combo.setCurrentText(col)
        self.scan_vals1_edit.setText(", ".join(vals))
        self.radio_scan.setChecked(True)
        self._update_preview()

    def _generate_scan_list(self) -> None:
        mode = self.scan_gen_combo.currentIndex()
        start = self.scan_start_spin.value()
        stop = self.scan_stop_spin.value()
        n = self.scan_npts_spin.value()
        col = self.scan_col1_combo.currentText()
        vals: List[str] = []
        if mode == 1:  # Linear
            step = (stop - start) / (n - 1) if n > 1 else 0.0
            vals = [format_num(col, start + i * step) for i in range(n)]
        elif mode == 2:  # Logarithmic
            if start <= 0 or stop <= 0:
                QMessageBox.warning(self, "Valori non validi", "Per una scala logaritmica Start e Stop devono essere > 0.")
                return
            log_a, log_b = math.log10(start), math.log10(stop)
            step = (log_b - log_a) / (n - 1) if n > 1 else 0.0
            vals = [format_num(col, 10 ** (log_a + i * step)) for i in range(n)]
        else:
            return
        self.scan_vals1_edit.setText(", ".join(vals))
        self._update_preview()

    def _highlight_active_asic(self) -> None:
        elec = int(round(self._get_rl_value("Electronics")))
        active_css = "QGroupBox { border: 2px solid #1e6f50; background: #f2fbf6; }"
        idle_css = ""
        self.apv_group.setStyleSheet(active_css if elec == 0 else idle_css)
        self.tiger_group.setStyleSheet(active_css if elec == 1 else idle_css)
        self.tora_group.setStyleSheet(active_css if elec == 2 else idle_css)

    def _update_derived_labels(self) -> None:
        gap = self._get_rl_value("Drift_Gap")
        pitch = self._get_rl_value("Strip_Pitch")
        prim = 4.96 * gap
        self.geo_summary_lbl.setText(
            f"Cluster primari medi (Ar/CO2/CF4): ~{prim:.1f} in {gap:.2f} mm | "
            f"Larghezza base 50 strip: {50.0 * pitch:.1f} mm"
        )

        # Drift estimate at z = gap/2 (in cm)
        z_cm = 0.5 * gap / 10.0
        sp_f = self._get_rl_value("SpaceDiffFctr")
        tm_f = self._get_rl_value("TimeDiffFctr")
        sigma_t_um = sp_f * math.sqrt(2.34 ** 2 + (118.46 ** 2) * z_cm)
        sigma_time_ns = tm_f * math.sqrt(3.2926 ** 2 + (7.0622 ** 2) * z_cm)
        self.drift_est_lbl.setText(
            f"A metà gap (z={0.5*gap:.2f} mm): sigma_T = {sigma_t_um:.1f} um, sigma_t = {sigma_time_ns:.2f} ns"
        )

        # Effective gain
        g = self._get_rl_value("DetGain")
        gf = self._get_rl_value("GainFctr")
        self.gain_eff_lbl.setText(
            f"DetGain * GainFctr = {g * gf:,.0f} (carica per singolo e- = {g * gf * 1.6e-4:.3f} fC)"
        )

        # Resistive Riegler characteristic RC constant (approximate)
        rsq = self._get_rl_value("Resistive_sq_MOhm") * 1e6  # Ohm/sq
        d1 = self._get_rl_value("Resistive_d1_mm") * 1e-3    # m
        eps_r = self._get_rl_value("Resistive_eps_r1")
        eps0 = 8.854187817e-12
        c_area = eps0 * eps_r / d1 if d1 > 0 else 0.0  # F/m^2
        # Diffusion constant D_res = 1 / (R_sq * C_area) [m^2/s] -> [mm^2/ns]
        if rsq > 0 and c_area > 0:
            d_mm2_ns = (1.0 / (rsq * c_area)) * 1e6 * 1e-9
            tau_pitch_ns = (pitch ** 2) / d_mm2_ns if d_mm2_ns > 0 else 0.0
            self.res_tau_lbl.setText(
                f"C_area = {c_area*1e6:.2f} pF/mm² | D = 1/(R_sq·C) = {d_mm2_ns:.4f} mm²/ns | "
                f"tau(pitch) = p²/D ≈ {tau_pitch_ns:.1f} ns"
            )
        else:
            self.res_tau_lbl.setText("Valori non fisici")

    # ------------------------------------------------------------------
    # Row Generation & Validation
    # ------------------------------------------------------------------
    def _build_rows(self) -> Tuple[List[List[str]], List[str]]:
        """Build 27-column token rows for current Single Run or Scan configuration."""
        errors: List[str] = []
        base_tokens = [format_num(col, self._get_rl_value(col)) for col in COLUMNS]
        start_id = int(round(self._get_rl_value("Run")))

        if float(base_tokens[COLUMNS.index("Drift_Gap")]) <= 0.0:
            errors.append("Drift_Gap deve essere > 0 mm.")

        label = self.section_label_edit.text().strip()
        if " " in label or "\t" in label:
            errors.append("La label sezione non può contenere spazi.")

        rows: List[List[str]] = []
        if self.radio_single.isChecked():
            if start_id in self.existing_runs:
                errors.append(f"Run ID {start_id} già presente in run_list.txt.")
            rows.append(base_tokens)
        else:
            col1 = self.scan_col1_combo.currentText()
            idx1 = COLUMNS.index(col1)
            raw1 = [v.strip() for v in self.scan_vals1_edit.text().split(",") if v.strip()]
            if not raw1:
                errors.append("Inserire almeno un valore per il parametro scansionato.")
                return [], errors
            vals1: List[str] = []
            for v in raw1:
                try:
                    vals1.append(format_num(col1, float(v)))
                except ValueError:
                    errors.append(f"Valore non numerico in Parametro 1: {v!r}")

            vals2: Optional[List[str]] = None
            idx2 = -1
            if self.scan_col2_chk.isChecked():
                col2 = self.scan_col2_combo.currentText()
                idx2 = COLUMNS.index(col2)
                raw2 = [v.strip() for v in self.scan_vals2_edit.text().split(",") if v.strip()]
                if len(raw2) != len(raw1):
                    errors.append(f"Parametro 2 ha {len(raw2)} valori, attesi {len(raw1)}.")
                else:
                    vals2 = []
                    for v in raw2:
                        try:
                            vals2.append(format_num(col2, float(v)))
                        except ValueError:
                            errors.append(f"Valore non numerico in Parametro 2: {v!r}")

            if errors:
                return [], errors

            for offset, v1 in enumerate(vals1):
                rid = start_id + offset
                if rid in self.existing_runs:
                    errors.append(f"Run ID {rid} già presente in run_list.txt.")
                row = list(base_tokens)
                row[0] = str(rid)
                row[idx1] = v1
                if vals2 is not None and idx2 >= 0:
                    row[idx2] = vals2[offset]
                if float(row[COLUMNS.index("Drift_Gap")]) <= 0.0:
                    errors.append(f"Run {rid}: Drift_Gap deve essere > 0 mm.")
                rows.append(row)

        return rows, errors

    def _build_cli_command(self, rows: List[List[str]]) -> str:
        flags: List[str] = []
        for flag, (w, default_val, kind) in self.cli_widgets.items():
            if kind == "bool":
                cur = w.isChecked()
                if cur != default_val:
                    flags.append(f"{flag} {1 if cur else 0}")
            elif kind == "int":
                cur = w.value()
                if cur != default_val:
                    flags.append(f"{flag} {cur}")
            elif kind == "float":
                cur = w.value()
                if abs(cur - float(default_val)) > 1e-9:
                    flags.append(f"{flag} {cur:g}")

        angle = self.angle_spin.value()
        extra = (" " + " ".join(flags)) if flags else ""
        if not rows:
            return ""
        if len(rows) == 1:
            return f"./bin/Simulate {rows[0][0]} {angle}{extra}"
        r0, r1 = rows[0][0], rows[-1][0]
        extra_arg = f' --extra-args "{ " ".join(flags) }"' if flags else ""
        return f"bash .agents/skills/parsifal-hv-scan/scripts/run_scan.sh {r0}-{r1} --angle {angle}{extra_arg}"

    def _update_preview(self) -> None:
        rows, errors = self._build_rows()
        label = self.section_label_edit.text().strip()

        lines: List[str] = []
        if label and " " not in label:
            lines.append(format_row([label] + ["0"] * (len(COLUMNS) - 1)))
        for r in rows:
            lines.append(format_row(r))

        self.preview_text.setPlainText("\n".join(lines))
        self.cmd_edit.setText(self._build_cli_command(rows))

        # Update scan table
        self.scan_table.setRowCount(len(rows))
        col1 = self.scan_col1_combo.currentText()
        idx1 = COLUMNS.index(col1)
        col2 = self.scan_col2_combo.currentText() if self.scan_col2_chk.isChecked() else ""
        idx2 = COLUMNS.index(col2) if col2 else -1
        for i, r in enumerate(rows):
            elec = int(float(r[COLUMNS.index("Electronics")]))
            items = [
                r[0],
                ASIC_SHORT.get(elec, str(elec)),
                r[1],
                f"{col1} = {r[idx1]}",
                f"{col2} = {r[idx2]}" if idx2 >= 0 else "—",
            ]
            for j, txt in enumerate(items):
                it = QTableWidgetItem(txt)
                if int(r[0]) in self.existing_runs:
                    it.setBackground(QColor("#ffebee"))
                self.scan_table.setItem(i, j, it)

        # Update all-variables summary table
        cat_map = {
            "Run": "Generale", "nEvt": "Generale", "Electronics": "Generale",
            "Strip_Pitch": "Geometria", "Drift_Gap": "Geometria",
            "SpaceDiffFctr": "Deriva", "TimeDiffFctr": "Deriva",
            "DetGain": "Amplificazione", "GainFctr": "Amplificazione",
            "IT_Length": "Coda Ionica", "IT_ratio": "Coda Ionica",
            "Resistive_sq_MOhm": "Resistivo", "Resistive_d1_mm": "Resistivo",
            "Resistive_eps_r1": "Resistivo", "Resistive_hq_mm": "Resistivo",
            "Noise_fC": "Elettronica", "Thr_fC": "Elettronica",
            "FFT_fmin": "Elettronica (FFT)", "FFT_fmax": "Elettronica (FFT)",
            "APV_ped": "APV25", "APV_thr": "APV25",
            "TIGER_E_fC_thr": "TIGER", "TIGER_T_fC_thr": "TIGER",
            "TORA_thr_rise": "TORA", "TORA_thr_trail": "TORA",
            "TORA_gain": "TORA", "TORA_tau": "TORA",
        }
        for i, col in enumerate(COLUMNS):
            val_str = format_num(col, self._get_rl_value(col))
            if col == "Electronics":
                val_str = ASIC_NAMES.get(int(float(val_str)), val_str)
            self.summary_table.setItem(i, 0, QTableWidgetItem(str(i)))
            self.summary_table.setItem(i, 1, QTableWidgetItem(col))
            self.summary_table.setItem(i, 2, QTableWidgetItem(val_str))
            self.summary_table.setItem(i, 3, QTableWidgetItem(cat_map.get(col, "")))

        if errors:
            self.valid_lbl.setStyleSheet("color:#c62828; font-weight:bold;")
            self.valid_lbl.setText(f"Errore: {errors[0]}" + (f" (+{len(errors)-1} altri)" if len(errors) > 1 else ""))
            self.btn_append.setEnabled(False)
        else:
            self.valid_lbl.setStyleSheet("color:#1e6f50; font-weight:bold;")
            if len(rows) == 1:
                self.valid_lbl.setText(f"Valido: pronto a inserire Run {rows[0][0]} (27 colonne).")
            else:
                self.valid_lbl.setText(f"Valido: pronto a inserire {len(rows)} run ({rows[0][0]}-{rows[-1][0]}).")
            self.btn_append.setEnabled(True)

    # ------------------------------------------------------------------
    # Actions
    # ------------------------------------------------------------------
    def _copy_rows(self) -> None:
        QApplication.clipboard().setText(self.preview_text.toPlainText() + "\n")
        self.status_bar.showMessage("Righe run_list copiate negli appunti.", 3000)

    def _copy_cli(self) -> None:
        QApplication.clipboard().setText(self.cmd_edit.text())
        self.status_bar.showMessage("Comando CLI copiato negli appunti.", 3000)

    def _show_validation_dialog(self) -> None:
        self._reload_run_list()
        if self.existing_errors:
            msg = "\n".join(self.existing_errors[:25])
            QMessageBox.critical(self, "Validazione run_list.txt FALLITA", f"Trovati {len(self.existing_errors)} errori:\n\n{msg}")
        else:
            QMessageBox.information(
                self,
                "Validazione run_list.txt OK",
                f"File: {self.run_list_path}\nRun numerici validi: {len(self.existing_runs)}\nNessun errore di schema o Run ID duplicato.",
            )

    def _append_to_run_list(self) -> None:
        rows, errors = self._build_rows()
        if errors or not rows:
            QMessageBox.warning(self, "Impossibile inserire", "\n".join(errors) or "Nessuna riga generata.")
            return

        r_desc = f"Run {rows[0][0]}" if len(rows) == 1 else f"{len(rows)} run ({rows[0][0]}-{rows[-1][0]})"
        reply = QMessageBox.question(
            self,
            "Conferma inserimento",
            f"Aggiungere {r_desc} in fondo a:\n{self.run_list_path}?",
            QMessageBox.Yes | QMessageBox.No,
            QMessageBox.Yes,
        )
        if reply != QMessageBox.Yes:
            return

        block = self.preview_text.toPlainText()
        existing_text = self.run_list_path.read_text() if self.run_list_path.exists() else ""
        prefix = ""
        if existing_text and not existing_text.endswith("\n"):
            prefix = "\n"
        if self.section_label_edit.text().strip():
            prefix += "\n"

        with self.run_list_path.open("a") as f:
            f.write(prefix + block + "\n")

        self._reload_run_list()
        self._suggest_next_run_id()
        self._update_preview()
        QMessageBox.information(self, "Inserimento completato", f"Inserito correttamente {r_desc} in {self.run_list_path}.")


def main() -> int:
    repo_root = Path(__file__).resolve().parent.parent
    app = QApplication(sys.argv)
    app.setApplicationName("PARSIFAL Run List GUI")
    win = ParsifalRunListGUI(repo_root)
    win.show()
    return app.exec_()


if __name__ == "__main__":
    sys.exit(main())
