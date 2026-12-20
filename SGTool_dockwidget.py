# -*- coding: utf-8 -*-
# SPDX-License-Identifier: GPL-2.0-or-later
# Copyright (C) 2024-2026 Mark Jessell
import re
import sys

from qgis.PyQt import QtWidgets
from qgis.PyQt.QtCore import pyqtSignal, Qt, QDate, QCoreApplication, QSettings
from qgis.PyQt.QtWidgets import (
    QDockWidget, QWidget, QVBoxLayout, QHBoxLayout, QGridLayout,
    QScrollArea, QTabWidget, QPushButton, QLabel, QLineEdit,
    QCheckBox, QRadioButton, QComboBox, QGroupBox, QDateEdit,
    QTextEdit, QTextBrowser, QSpinBox, QDoubleSpinBox, QFrame,
    QButtonGroup, QStyleFactory, QApplication, QScrollBar, QSizePolicy,
)
from qgis.gui import (
    QgsMapLayerComboBox, QgsProjectionSelectionWidget,
    QgsFieldComboBox, QgsSpinBox, QgsDoubleSpinBox, QgsCollapsibleGroupBox,
)

# PyQt6 removed flat enum aliases; restore them so call sites need no changes.
if not hasattr(Qt, 'AlignRight'):
    for _n in ('AlignLeft', 'AlignRight', 'AlignHCenter', 'AlignVCenter',
               'AlignCenter', 'AlignTop', 'AlignBottom'):
        setattr(Qt, _n, getattr(Qt.AlignmentFlag, _n))
if not hasattr(Qt, 'ScrollBarAlwaysOff'):
    for _n in ('ScrollBarAlwaysOff', 'ScrollBarAsNeeded', 'ScrollBarAlwaysOn'):
        setattr(Qt, _n, getattr(Qt.ScrollBarPolicy, _n))
if not hasattr(QFrame, 'NoFrame'):
    for _n in ('NoFrame', 'Box', 'Panel', 'StyledPanel', 'HLine', 'VLine', 'WinPanel'):
        setattr(QFrame, _n, getattr(QFrame.Shape, _n))

# The native macOS style pads buttons/combos heavily and the default font is
# larger than on Windows, so the same layout comes out ~30% bigger. On macOS
# the dock uses a smaller font and the compact Fusion style instead.
# Set QSettings "SGTool/compactMacUI" to false to keep the native look.
IS_MACOS = sys.platform == "darwin"
MACOS_FONT_SCALE = 0.85


def _compact_mac_ui():
    if not IS_MACOS:
        return False
    return str(QSettings().value("SGTool/compactMacUI", True)).lower() not in ("false", "0")


COMPACT_MAC = _compact_mac_ui()

TAB_STYLE = """
QTabWidget::tab-bar { alignment: left; }
QTabBar { font-family: Arial; font-size: %dpx; }
QTabBar::tab {
    min-height: 23px; padding: 0px 10px;
    background-color: rgb(220,220,220);
    border-radius: 2px;
    border: 1px solid #000000;
}
QTabBar::tab:selected { background-color: rgb(190,190,190); }
QTabBar::tab:hover    { background-color: rgb(229,241,251); }
""" % (11 if COMPACT_MAC else 12)
# Tabs are as wide as their labels (no minimum width), so those up to Utils
# fit within the width the tabs' contents share (see _cap_tab_widths). The
# font is set on the tab bar, not on ::tab, as Qt sizes the tabs with the tab
# bar's font: a ::tab font draws wider labels than it measured, clipping them.

TAB_BG = "background-color: rgb(240,240,240);"


def _tr(text):
    """Translate text using the SGTool Qt translation context."""
    return QCoreApplication.translate("SGTool", text)


def _group_box(title):
    """A group box that folds away with a click on its title, so unused groups
    take no room. Open by default; QGIS remembers the folded state of each one
    between sessions (keyed by its object name, made from the title)."""
    gb = QgsCollapsibleGroupBox(title)
    gb.setObjectName("sgtGroup_" + re.sub(r"\W+", "_", title).strip("_"))
    gb.setCollapsed(False)
    return gb


class SGToolDockWidget(QDockWidget):

    closingPlugin = pyqtSignal()

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setWindowTitle(_tr("SG Tool"))
        self._build_ui()

    def closeEvent(self, event):
        self.closingPlugin.emit()
        event.accept()

    def showEvent(self, event):
        super().showEvent(event)
        if not getattr(self, "_tab_widths_capped", False):
            self._tab_widths_capped = True
            self._cap_tab_widths()

    def _cap_tab_widths(self):
        """Give every tab's group boxes, and the rows above and below them, the
        same width (that of the Utils tab, or wider if a tab needs it) instead
        of stretching to the width of the tab bar, so the "..." buttons and the
        grid selectors stay beside the tab's other widgets. Run once shown, so
        the sizes include the compact macOS style."""
        pages = []
        for i in range(self.tabWidget.count()):
            page = self.tabWidget.widget(i)
            scrolls = page.findChildren(QScrollArea)
            if scrolls:
                pages.append((page, scrolls[0].widget()))
        if not pages:
            return

        def margins(content):
            m = content.layout().contentsMargins()
            return m.left() + m.right()

        # width of the group boxes themselves, as tabs use different margins
        groups = max(c.minimumSizeHint().width() - margins(c) for _p, c in pages)
        for page, content in pages:
            if page.objectName() == "Utils":
                groups = max(groups, content.sizeHint().width() - margins(content))
        for page, content in pages:
            width = groups + margins(content)
            content.setFixedWidth(width)
            layout = page.layout()
            for j in range(layout.count()):
                w = layout.itemAt(j).widget()
                if w is not None and not w.property("sgtScroll"):
                    w.setMaximumWidth(max(width, w.minimumSizeHint().width()))

    # ------------------------------------------------------------------
    # Top-level UI assembly
    # ------------------------------------------------------------------
    def _build_ui(self):
        root = QWidget()
        root_layout = QVBoxLayout(root)
        root_layout.setContentsMargins(0, 0, 0, 0)
        root_layout.setSpacing(0)

        self.tabWidget = QTabWidget()
        self.tabWidget.setTabShape(QTabWidget.TabShape.Triangular)
        self.tabWidget.setStyleSheet(TAB_STYLE)
        self.tabWidget.setUsesScrollButtons(False)

        self.tabWidget.addTab(self._tab_fft_filters(),   _tr("FFT Filters+"))
        self.tabWidget.addTab(self._tab_conv_stats(),    _tr("Conv + Stats"))
        self.tabWidget.addTab(self._tab_multiband(),     _tr("Multiband"))
        self.tabWidget.addTab(self._tab_grid_wavelets(), _tr("Grid + Wavelets"))
        self.tabWidget.addTab(self._tab_petrophysics(),  _tr("Petrophys"))
        self.tabWidget.addTab(self._tab_utils(),         _tr("Utils"))
        self.tabWidget.addTab(self._tab_help(),          _tr("Help"))

        root_layout.addWidget(self.tabWidget)

        # Hidden legacy buttons that exist in SGTool.py references
        self.autoinc_pushButton = QPushButton(_tr("Set behaviour"))
        self.autoinc_pushButton.setVisible(False)
        self.pushButton_19 = QPushButton(_tr("RESET THE WINDOW"))
        self.pushButton_19.setVisible(False)
        self.pushButton_22 = QPushButton(_tr("RESET THE WINDOW"))
        self.pushButton_22.setVisible(False)
        self.label_31 = QLabel("© 2024 West African Exploration Initiative.")
        self.label_31.setVisible(False)

        # The whole plugin sits in a scroll area, so the dock can be made much
        # narrower than its contents (a horizontal scroll bar then reaches what
        # no longer fits), leaving more room for the map canvas on small screens.
        shell = QScrollArea()
        shell.setWidgetResizable(True)
        shell.setFrameShape(QFrame.Shape.NoFrame)
        shell.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAsNeeded)
        shell.setVerticalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAsNeeded)
        shell.setWidget(root)
        self.setWidget(shell)

        if COMPACT_MAC:
            self._apply_compact_mac_style(shell)

    def _apply_compact_mac_style(self, top):
        # QGIS sets the font size through an application stylesheet, which
        # overrides setFont(), so the smaller size has to be a stylesheet too.
        try:
            base = float(QSettings().value("qgis/stylesheet/fontPointSize", 0))
        except (TypeError, ValueError):
            base = 0
        if base <= 0:
            base = QApplication.font().pointSizeF()
        if base > 0:
            top.setStyleSheet(
                "QWidget { font-size: %.1fpt; }" % (base * MACOS_FONT_SCALE)
            )
        # Keep a reference: QWidget.setStyle does not take ownership.
        self._compact_style = QStyleFactory.create("Fusion")
        if self._compact_style is None:
            return
        top.setStyle(self._compact_style)
        for w in top.findChildren(QWidget):
            w.setStyle(self._compact_style)

    # ------------------------------------------------------------------
    # Helper: wrap a widget list in a QScrollArea
    # ------------------------------------------------------------------
    @staticmethod
    def _scroll_wrap(content_widget):
        """The content in a scroll area, with its vertical scroll bar on the left,
        beside the controls, so it can be reached without widening the dock.

        The scroll area stays left to right (a right-to-left one would put its
        bar on the left, but also start horizontal scrolling at the right, so a
        narrow dock cut off the left of the controls). Its own vertical bar is
        hidden (it still takes the mouse wheel) and a separate bar on the left
        is kept in step with it."""
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAsNeeded)
        scroll.setVerticalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        scroll.setFrameShape(QFrame.Shape.NoFrame)
        scroll.setAlignment(Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignTop)
        scroll.setWidget(content_widget)

        # the bar is in its wrapper before anything can show it: a parentless
        # widget made visible opens as a window of its own (a small flash of a
        # stray scroll bar when the plugin loaded)
        wrapper = QWidget()
        wrapper.setProperty("sgtScroll", True)  # _cap_tab_widths leaves it full width
        row = QHBoxLayout(wrapper)
        row.setContentsMargins(0, 0, 0, 0)
        row.setSpacing(0)
        inner = scroll.verticalScrollBar()
        bar = QScrollBar(Qt.Orientation.Vertical, wrapper)
        row.addWidget(bar)
        row.addWidget(scroll, 1)

        def follow_range(low, high):
            bar.setRange(low, high)
            bar.setPageStep(inner.pageStep())
            bar.setSingleStep(inner.singleStep())
            bar.setVisible(high > low)

        inner.rangeChanged.connect(follow_range)
        inner.valueChanged.connect(bar.setValue)
        bar.valueChanged.connect(inner.setValue)
        follow_range(inner.minimum(), inner.maximum())
        return wrapper

    # ------------------------------------------------------------------
    # Helper: Apply button + live-preview controls (fixed bar above the
    # scroll area). `suffix` keeps the widget names unique per tab.
    # ------------------------------------------------------------------
    def _apply_preview_bar(self, apply_button, suffix=""):
        chk = QCheckBox(_tr("Preview"))
        chk.setToolTip(
            _tr(
                "Live preview of one filter in a single temporary layer that "
                "updates as you change parameters.\n"
                "Only one filter can be ticked while previewing, and filters "
                "that can't be previewed are disabled.\n"
                "Unchecking discards the preview; press Apply Processing to "
                "save the full-resolution result as a permanent layer."
            )
            + "\n\n"
            + _tr(
                "The preview is calculated for the area shown in the map (pan or "
                "zoom to update),\nat full resolution once at most 1000 cells "
                "are in view; a larger view is block-averaged.\nThe edges of the "
                "view show filter edge effects: zoom out to preview long-wavelength "
                "filters."
            )
        )
        cancel = QPushButton(_tr("Cancel"))
        cancel.setToolTip(
            _tr("Stop the running calculation. It stops at its next checkpoint "
                "(between steps, and inside long loops such as Euler "
                "deconvolution), and nothing from it is saved.")
        )
        cancel.setEnabled(False)  # only while a calculation is running

        window = QPushButton(_tr("Apply to Window"))
        window.setToolTip(
            _tr("Clip the grid being previewed to the area shown in the map window "
                "(as Utils > Clip to Window: saved beside it as <name>_clip.tif and "
                "loaded), then apply the previewed filter to the clip at full "
                "resolution, as Apply Preview does.\n"
                "Available while Preview is ticked with a filter that can be previewed.")
        )
        window.setEnabled(False)  # only while previewing a filter

        setattr(self, "pushButton_cancel" + suffix, cancel)
        setattr(self, "pushButton_apply_window" + suffix, window)
        setattr(self, "checkBox_preview" + suffix, chk)

        bar = QWidget()
        bl = QHBoxLayout(bar)
        bl.setContentsMargins(0, 0, 0, 0)
        bl.setSpacing(6)
        bl.addWidget(apply_button)
        bl.addWidget(window)
        bl.addWidget(cancel)
        bl.addSpacing(10)
        bl.addWidget(chk)
        bl.addStretch()
        return bar

    # ------------------------------------------------------------------
    # TAB 1 – FFT Filters
    # ------------------------------------------------------------------
    def _tab_fft_filters(self):
        tab = QWidget()
        tab.setObjectName("Import_data")
        tab.setStyleSheet("#Import_data { " + TAB_BG + " }")

        outer = QVBoxLayout(tab)
        outer.setContentsMargins(6, 6, 6, 6)
        outer.setSpacing(4)

        # ── Fixed top: Select Grid + Load Grid ──────────────────────
        top = QWidget()
        tg = QGridLayout(top)
        tg.setContentsMargins(0, 0, 0, 0)
        tg.setSpacing(4)

        self.label_11 = QLabel(_tr("Select Grid"))
        self.label_11.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.mMapLayerComboBox_selectGrid = QgsMapLayerComboBox()

        self.label_38 = QLabel(_tr("Load Grid"))
        self.label_38.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.lineEdit_2_loadGridPath = QLineEdit()
        self.pushButton_2_selectGrid = QPushButton("...")
        self.pushButton_2_selectGrid.setFixedWidth(30)

        tg.addWidget(self.label_11,                    0, 0)
        tg.addWidget(self.mMapLayerComboBox_selectGrid, 0, 1, 1, 2)
        tg.addWidget(self.label_38,                    1, 0)
        tg.addWidget(self.lineEdit_2_loadGridPath,     1, 1)
        tg.addWidget(self.pushButton_2_selectGrid,     1, 2)
        tg.setColumnStretch(1, 1)

        outer.addWidget(top)

        # ── Fixed: Apply Processing + live preview controls ─────────
        self.pushButton_3_applyProcessing = QPushButton(_tr("Apply Processing"))
        self.pushButton_3_applyProcessing.setStyleSheet(
            "font-weight: bold;")
        outer.addWidget(
            self._apply_preview_bar(self.pushButton_3_applyProcessing)
        )

        # ── Scrollable middle ────────────────────────────────────────
        scroll_content = QWidget()
        sl = QVBoxLayout(scroll_content)
        sl.setContentsMargins(2, 2, 2, 2)
        sl.setSpacing(6)
        sl.addWidget(self._group_grav_mag())
        sl.addWidget(self._group_freq_filters())
        sl.addWidget(self._group_gradient())
        sl.addWidget(self._group_euler())
        sl.addStretch()

        outer.addWidget(self._scroll_wrap(scroll_content), 1)

        # ── Fixed bottom: the FFT buffer on its own row, then the version /
        # grid information row the other tabs have ─────────────────────
        buf_row = QWidget()
        bl = QHBoxLayout(buf_row)
        bl.setContentsMargins(0, 2, 0, 0)
        bl.setSpacing(6)
        self.label_37 = QLabel(_tr("FFT Buffer (% of grid length)"))
        self.label_37.setAlignment(Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter)
        self.spinBox_fft_buffer = QSpinBox()
        self.spinBox_fft_buffer.setRange(5, 200)
        self.spinBox_fft_buffer.setSingleStep(5)
        self.spinBox_fft_buffer.setValue(50)
        self.spinBox_fft_buffer.setSuffix(" %")
        self.spinBox_fft_buffer.setFixedWidth(70)
        self.label_fft_buffer_cells = QLabel("")  # what it comes to for the selected grid
        bl.addWidget(self.label_37)
        bl.addWidget(self.spinBox_fft_buffer)
        bl.addWidget(self.label_fft_buffer_cells)
        bl.addStretch()  # keep the row at the left of the tab
        outer.addWidget(buf_row)

        self.label_27 = QLabel(_tr("Version"))
        self.version_label = QLabel("0.1")
        self.label_41_units = QLabel(_tr("Units"))
        self._info_labels = [self.label_41_units]
        self._version_labels = [self.version_label]
        outer.addWidget(self._info_row(self.label_27, self.version_label, self.label_41_units))
        return tab

    @staticmethod
    def _info_row(version_text, version, info):
        """Version and grid information (units, CRS, pixels, pixel size) at the
        left of the tab; the information wraps onto further lines rather than
        being cut off when the dock is narrower than it."""
        bar = QWidget()
        bl = QHBoxLayout(bar)
        bl.setContentsMargins(0, 2, 0, 0)
        bl.setSpacing(6)
        version_text.setAlignment(Qt.AlignmentFlag.AlignVCenter | Qt.AlignmentFlag.AlignLeft)
        version.setAlignment(Qt.AlignmentFlag.AlignVCenter | Qt.AlignmentFlag.AlignLeft)
        info.setAlignment(Qt.AlignmentFlag.AlignVCenter | Qt.AlignmentFlag.AlignLeft)
        info.setWordWrap(True)
        info.setMinimumWidth(1)  # may be narrower than its text: it wraps instead
        info.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Preferred)
        bl.addWidget(version_text, 0, Qt.AlignmentFlag.AlignTop)
        bl.addWidget(version, 0, Qt.AlignmentFlag.AlignTop)
        bl.addWidget(info, 1)
        return bar

    def _grid_info_bar(self):
        """The version and grid information row (units, CRS, pixels, pixel size)
        for the bottom of a tab. Each tab needs its own widgets, which the plugin
        updates together with those of the first tab."""
        version = QLabel(self._version_labels[0].text())
        info = QLabel(self._info_labels[0].text())
        self._version_labels.append(version)
        self._info_labels.append(info)
        return self._info_row(QLabel(_tr("Version")), version, info)

    @staticmethod
    def _bullet_check(bullet, checkbox):
        """The dot-point marker and its checkbox side by side at the left edge, so
        the checkbox lines up with those of filters that have no marker."""
        box = QHBoxLayout()
        box.setContentsMargins(0, 0, 0, 0)
        box.setSpacing(2)
        bullet.setFixedWidth(10)
        box.addWidget(bullet)
        box.addWidget(checkbox)
        box.addStretch()
        return box

    # ------------------------------------------------------------------
    # Group: Grav/Mag Filters
    # ------------------------------------------------------------------
    def _group_grav_mag(self):
        gb = _group_box(_tr("Grav/Mag Filters"))
        g = QGridLayout(gb)
        g.setSpacing(4)

        # Row 0: RTE/P + combo + IGRF
        self.checkBox_4_RTE_P = QCheckBox("RTE/P")
        self.comboBox_3_rte_p_list = QComboBox()
        # wide enough for the longest choice ("Low-lat. RTP")
        self.comboBox_3_rte_p_list.setSizeAdjustPolicy(
            QComboBox.SizeAdjustPolicy.AdjustToContents
        )
        self.pushButton_4_calcIGRF = QPushButton(_tr("Centroid IGRF"))

        g.addWidget(self.checkBox_4_RTE_P,        0, 0)
        g.addWidget(self.comboBox_3_rte_p_list,   0, 1, 1, 2)
        g.addWidget(self.pushButton_4_calcIGRF,   0, 3)

        # Row 1: Inc / Dec / Int / date
        self.label_15 = QLabel(_tr("Inc"))
        self.label_15.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.lineEdit_6_inc = QLineEdit("0")
        self.lineEdit_6_inc.setFixedWidth(45)

        self.label_14 = QLabel(_tr("Dec"))
        self.label_14.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.lineEdit_5_dec = QLineEdit("0")
        self.lineEdit_5_dec.setFixedWidth(45)

        self.label_33 = QLabel(_tr("Int"))
        self.label_33.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.lineEdit_6_int = QLineEdit("50000")
        self.lineEdit_6_int.setFixedWidth(60)

        self.dateEdit = QDateEdit()
        self.dateEdit.setMinimumDate(QDate(1900, 1, 1))
        self.dateEdit.setMaximumDate(QDate(2030, 12, 31))
        self.dateEdit.setCalendarPopup(True)

        row1 = QHBoxLayout()
        row1.addWidget(self.label_15)
        row1.addWidget(self.lineEdit_6_inc)
        row1.addWidget(self.label_14)
        row1.addWidget(self.lineEdit_5_dec)
        row1.addWidget(self.label_33)
        row1.addWidget(self.lineEdit_6_int)
        row1.addWidget(self.dateEdit)
        row1.addStretch()
        g.addLayout(row1, 1, 0, 1, 5)

        # Row 2: low-latitude RTP settings, shown only when it is chosen
        self.label_LL_iter = QLabel(_tr("Iterations"))
        self.lineEdit_LL_iterations = QLineEdit("")
        self.lineEdit_LL_iterations.setPlaceholderText(_tr("auto"))
        self.lineEdit_LL_iterations.setFixedWidth(45)
        self.label_LL_stripe = QLabel(_tr("Stripe suppression (°)"))
        self.lineEdit_LL_stripe = QLineEdit("10")
        self.lineEdit_LL_stripe.setFixedWidth(45)

        self.widget_LL_RTP = QWidget()
        row_ll = QHBoxLayout(self.widget_LL_RTP)
        row_ll.setContentsMargins(0, 0, 0, 0)
        row_ll.addWidget(self.label_LL_iter)
        row_ll.addWidget(self.lineEdit_LL_iterations)
        row_ll.addSpacing(6)
        row_ll.addWidget(self.label_LL_stripe)
        row_ll.addWidget(self.lineEdit_LL_stripe)
        row_ll.addStretch()
        self.widget_LL_RTP.setVisible(False)
        self.comboBox_3_rte_p_list.currentTextChanged.connect(
            lambda text: self.widget_LL_RTP.setVisible(text == "Low-lat. RTP")
        )
        g.addWidget(self.widget_LL_RTP, 2, 0, 1, 5)

        # Row 3: Remove IGRF (TMI - IGRF at every cell, for the date above)
        self.checkBox_RemIGRF = QCheckBox(_tr("Remove IGRF"))
        self.label_RemIGRF = QLabel(_tr("(TMI - IGRF, for the date above)"))
        row_igrf = QHBoxLayout()
        row_igrf.addWidget(self.checkBox_RemIGRF)
        row_igrf.addWidget(self.label_RemIGRF)
        row_igrf.addStretch()
        g.addLayout(row_igrf, 3, 0, 1, 5)

        # Row 3: ● PGrav
        self.label_26 = QLabel("●")
        self.label_26.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self.checkBox_4_PGrav = QCheckBox(
            _tr("Vertical Integration (apply to RTE/P result to get Pseudo Gravity)"))
        g.addLayout(self._bullet_check(self.label_26, self.checkBox_4_PGrav), 4, 0, 1, 5)

        # Row 4: ● Continuation / Direction / Height
        self.label_28 = QLabel("●")
        self.label_28.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self.checkBox_9_continuation = QCheckBox(_tr("Continuation"))

        self.label_20 = QLabel(_tr("Direction"))
        self.label_20.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.comboBox_2_continuationDirection = QComboBox()
        # wide enough for the longest choice ("variable")
        self.comboBox_2_continuationDirection.setSizeAdjustPolicy(
            QComboBox.SizeAdjustPolicy.AdjustToContents
        )

        self.label_21 = QLabel(_tr("Height (m)"))
        self.label_21.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.lineEdit_10_continuationHeight = QLineEdit("500")
        self.lineEdit_10_continuationHeight.setFixedWidth(70)

        row3 = QHBoxLayout()
        row3.addWidget(self.label_28)
        row3.addWidget(self.checkBox_9_continuation)
        row3.addWidget(self.label_20)
        row3.addWidget(self.comboBox_2_continuationDirection)
        row3.addWidget(self.label_21)
        row3.addWidget(self.lineEdit_10_continuationHeight)
        row3.addStretch()
        g.addLayout(row3, 5, 0, 1, 5)

        # Row 5: variable continuation, shown only while Continuation is ticked
        # with the direction "variable": the observed and output surfaces, each
        # a constant height, a height grid, or a clearance above a DEM. Each
        # row is packed to the left and closes up when its layer selector is
        # not needed, so the panel takes no more room than its contents.
        self.widget_VarCont = QWidget()
        vc = QVBoxLayout(self.widget_VarCont)
        vc.setContentsMargins(22, 0, 0, 0)
        vc.setSpacing(2)
        labels = []
        for key, label, value in (
            ("obs", _tr("Observed"), "100"),
            ("out", _tr("Output"), "100"),
        ):
            lbl = QLabel(label)
            labels.append(lbl)
            mode = QComboBox()
            # the order of TaylorContinuation.SURFACE_MODES: height, grid, clearance
            mode.addItems([_tr("Baro (constant height)"), _tr("Drape (height grid)"),
                           _tr("Drape (DEM + clearance)")])
            mode.setSizeAdjustPolicy(QComboBox.SizeAdjustPolicy.AdjustToContents)
            mode.setSizePolicy(QSizePolicy.Policy.Fixed, QSizePolicy.Policy.Fixed)
            layer = QgsMapLayerComboBox()
            layer.setMinimumWidth(100)
            value_edit = QLineEdit(value)
            value_edit.setFixedWidth(50)
            unit = QLabel(_tr("m"))
            row = QHBoxLayout()
            row.setContentsMargins(0, 0, 0, 0)
            row.setSpacing(4)
            row.addWidget(lbl)
            row.addWidget(mode)
            row.addWidget(layer, 1)  # takes the spare width while shown
            row.addWidget(value_edit)
            row.addWidget(unit)
            row.addStretch()  # otherwise the row packs to the left
            vc.addLayout(row)
            setattr(self, f"comboBox_VC_{key}_mode", mode)
            setattr(self, f"mMapLayerComboBox_VC_{key}", layer)
            setattr(self, f"lineEdit_VC_{key}_value", value_edit)
            setattr(self, f"label_VC_{key}_unit", unit)

            def show(index, layer=layer, value_edit=value_edit, unit=unit):
                layer.setVisible(index != 0)  # a grid for both kinds of drape
                value_edit.setVisible(index != 1)  # a height, or the clearance
                unit.setVisible(index != 1)

            mode.currentIndexChanged.connect(show)
            show(0)
        width = max(lbl.sizeHint().width() for lbl in labels)
        for lbl in labels:  # line the combos up
            lbl.setFixedWidth(width)
        self.label_VC_smoothing = QLabel(_tr("Smoothing (m)"))
        self.lineEdit_VC_smoothing = QLineEdit("")
        self.lineEdit_VC_smoothing.setPlaceholderText(_tr("auto"))
        self.lineEdit_VC_smoothing.setFixedWidth(50)
        self.label_VC_order = QLabel(_tr("Terms"))
        self.lineEdit_VC_order = QLineEdit("6")
        self.lineEdit_VC_order.setFixedWidth(30)
        row_sm = QHBoxLayout()
        row_sm.setContentsMargins(0, 0, 0, 0)
        row_sm.setSpacing(4)
        row_sm.addWidget(self.label_VC_smoothing)
        row_sm.addWidget(self.lineEdit_VC_smoothing)
        row_sm.addSpacing(6)
        row_sm.addWidget(self.label_VC_order)
        row_sm.addWidget(self.lineEdit_VC_order)
        row_sm.addStretch()
        vc.addLayout(row_sm)
        self.widget_VarCont.setVisible(False)

        def update_variable(*_args):
            variable = self.comboBox_2_continuationDirection.currentText() == "variable"
            self.widget_VarCont.setVisible(variable and self.checkBox_9_continuation.isChecked())
            # the surfaces give the heights: no single continuation height
            self.label_21.setVisible(not variable)
            self.lineEdit_10_continuationHeight.setVisible(not variable)

        self.comboBox_2_continuationDirection.currentTextChanged.connect(update_variable)
        self.checkBox_9_continuation.toggled.connect(update_variable)
        g.addWidget(self.widget_VarCont, 6, 0, 1, 5)

        g.setColumnStretch(4, 1)
        return gb

    # ------------------------------------------------------------------
    # Group: Frequency Filters
    # ------------------------------------------------------------------
    def _group_freq_filters(self):
        """One filter per block, its settings on indented rows beneath it, so the
        group stays narrow (the tab has plenty of vertical room)."""
        gb = _group_box(_tr("Frequency Filters"))
        v = QVBoxLayout(gb)
        v.setSpacing(4)

        def row(*items, indent=True):
            """A row of widgets (or layouts) in a line, indented under its filter."""
            box = QHBoxLayout()
            box.setContentsMargins(0, 0, 0, 0)
            box.setSpacing(4)
            if indent:
                box.addSpacing(22)
            for item in items:
                if isinstance(item, int):
                    box.addSpacing(item)
                elif hasattr(item, "addWidget"):
                    box.addLayout(item)
                else:
                    box.addWidget(item)
            box.addStretch()
            v.addLayout(box)

        self.pushButton_rad_power_spectrum = QPushButton(_tr("Radial Power Spectrum"))
        row(self.pushButton_rad_power_spectrum, indent=False)

        # Direction filter
        self.checkBox_3_DirClean = QCheckBox(_tr("Direction Cos/Butterw."))
        self.label_12 = QLabel(_tr("Azimuth"))
        self.label_12.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.lineEdit_3_azimuth = QLineEdit("0")
        self.lineEdit_3_azimuth.setFixedWidth(35)
        self.label_13 = QLabel(_tr("Line Spacing min/max (proj units)"))
        self.label_13.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.lineEdit_3_DC_wavelength = QLineEdit("1000")
        self.lineEdit_3_DC_wavelength.setFixedWidth(55)
        self.lineEdit_3_DC_maxspacing = QLineEdit("")
        self.lineEdit_3_DC_maxspacing.setPlaceholderText(_tr("max"))
        self.lineEdit_3_DC_maxspacing.setFixedWidth(55)
        self.label_16 = QLabel(_tr("Scale"))
        self.label_16.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        # (1 is about right since the filter keeps both halves of the spectrum;
        # it used to be 3 to make up for losing half the amplitude)
        self.lineEdit_3_DC_scale = QLineEdit("1")
        self.lineEdit_3_DC_scale.setFixedWidth(35)
        self.label_wedge = QLabel(_tr("Wedge"))
        self.label_wedge.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.lineEdit_3_DC_width = QLineEdit("45")
        self.lineEdit_3_DC_width.setFixedWidth(35)
        self.lineEdit_3_DC_width.setToolTip(
            _tr("Half-width of the directional wedge in degrees: noise whose "
                "direction is within this angle of the azimuth is kept in the "
                "noise estimate, with a cosine taper. Wider keeps more of the "
                "noise (and more of the geology).")
        )

        row(self.checkBox_3_DirClean, indent=False)
        row(self.label_12, self.lineEdit_3_azimuth, 6, self.label_16, self.lineEdit_3_DC_scale,
            6, self.label_wedge, self.lineEdit_3_DC_width)
        row(self.label_13, self.lineEdit_3_DC_wavelength, self.lineEdit_3_DC_maxspacing)

        # Remove Regional
        self.checkBox_5_regional = QCheckBox(_tr("Remove Regional"))
        self.radioButton_RR_1st = QRadioButton(_tr("1st order fit"))
        self.radioButton_RR_1st.setChecked(True)
        self.radioButton_RR_2nd = QRadioButton(_tr("2nd order fit"))
        row(self.checkBox_5_regional, 8, self.radioButton_RR_1st, self.radioButton_RR_2nd,
            indent=False)

        # Band Pass
        self.label_29 = QLabel("●")
        self.label_29.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self.checkBox_10_bandPass = QCheckBox(_tr("Band Pass"))
        self.label_22 = QLabel(_tr("Low"))
        self.label_22.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.lineEdit_12_bandPassLow = QLineEdit("50000")
        self.lineEdit_12_bandPassLow.setFixedWidth(60)
        self.label_23 = QLabel(_tr("High (proj units)"))
        self.label_23.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.lineEdit_11_bandPassHigh = QLineEdit("5000")
        self.lineEdit_11_bandPassHigh.setFixedWidth(55)
        self.label_39 = QLabel(_tr("Width"))
        self.label_39.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.lineEdit_3_BP_width = QLineEdit("5000")
        self.lineEdit_3_BP_width.setFixedWidth(55)

        v.addLayout(self._bullet_check(self.label_29, self.checkBox_10_bandPass))
        row(self.label_22, self.lineEdit_12_bandPassLow, 6, self.label_23, self.lineEdit_11_bandPassHigh,
            6, self.label_39, self.lineEdit_3_BP_width)

        # High/Low Pass
        self.label_32 = QLabel("●")
        self.label_32.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self.checkBox_10_freqCut = QCheckBox(_tr("High/Low Pass"))
        self.label_35 = QLabel(_tr("Accept"))
        self.label_35.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.comboBox_2_FreqCutType = QComboBox()
        self.comboBox_2_FreqCutType.setFixedWidth(80)
        self.label_34 = QLabel(_tr("Cutoff (proj units)"))
        self.label_34.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.lineEdit_12_FreqPass = QLineEdit("5000")
        self.lineEdit_12_FreqPass.setFixedWidth(55)
        self.label_69 = QLabel(_tr("Width"))
        self.label_69.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.lineEdit_3_HLP_width = QLineEdit("5000")
        self.lineEdit_3_HLP_width.setFixedWidth(55)

        v.addLayout(self._bullet_check(self.label_32, self.checkBox_10_freqCut))
        row(self.label_35, self.comboBox_2_FreqCutType, 6, self.label_34, self.lineEdit_12_FreqPass,
            6, self.label_69, self.lineEdit_3_HLP_width)

        # AGC
        self.label_30 = QLabel("●")
        self.label_30.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self.checkBox_11_1vd_agc = QCheckBox(_tr("Automatic Gain Control"))
        self.label_24 = QLabel(_tr("Window (pixels)"))
        self.label_24.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.lineEdit_13_agc_window = QLineEdit("10")
        self.lineEdit_13_agc_window.setFixedWidth(45)

        # window on the checkbox's own line (not _bullet_check, whose stretch
        # would push it to the right)
        agc = QHBoxLayout()
        agc.setContentsMargins(0, 0, 0, 0)
        agc.setSpacing(2)
        self.label_30.setFixedWidth(10)
        agc.addWidget(self.label_30)
        agc.addWidget(self.checkBox_11_1vd_agc)
        agc.addSpacing(8)
        agc.addWidget(self.label_24)
        agc.addSpacing(2)
        agc.addWidget(self.lineEdit_13_agc_window)
        agc.addStretch()
        v.addLayout(agc)

        return gb

    # ------------------------------------------------------------------
    # Group: Gradient Filters
    # ------------------------------------------------------------------
    def _group_gradient(self):
        gb = _group_box(_tr("Gradient Filters"))
        g = QGridLayout(gb)
        g.setSpacing(4)

        # Row 0: Derivative
        self.label_25 = QLabel("●")
        self.label_25.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self.checkBox_6_derivative = QCheckBox(_tr("Derivative"))
        self.label_18 = QLabel(_tr("Direction"))
        self.label_18.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.comboBox_derivDirection = QComboBox()
        self.comboBox_derivDirection.setFixedWidth(60)
        self.label_19 = QLabel(_tr("Power"))
        self.label_19.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.lineEdit_9_derivePower = QLineEdit("1")
        self.lineEdit_9_derivePower.setFixedWidth(55)

        g.addWidget(self.label_25,              0, 0)
        g.addWidget(self.checkBox_6_derivative, 0, 1)
        g.addWidget(self.label_18,              0, 2)
        g.addWidget(self.comboBox_derivDirection, 0, 3)
        g.addWidget(self.label_19,              0, 4)
        g.addWidget(self.lineEdit_9_derivePower, 0, 5)

        # Row 1: Total Horizontal Gradient
        self.label_40 = QLabel("●")
        self.label_40.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self.checkBox_11_tot_hz_grad = QCheckBox(_tr("Total Horizontal Gradient"))
        g.addWidget(self.label_40,               1, 0)
        g.addWidget(self.checkBox_11_tot_hz_grad, 1, 1, 1, 3)

        # Row 2: Tilt Angle
        self.label_41 = QLabel("●")
        self.label_41.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self.checkBox_7_tiltDerivative = QCheckBox(_tr("Tilt Angle"))
        g.addWidget(self.label_41,               2, 0)
        g.addWidget(self.checkBox_7_tiltDerivative, 2, 1, 1, 3)

        # Row 3: Analytic Signal
        self.checkBox_8_analyticSignal = QCheckBox(_tr("Analytic Signal"))
        g.addWidget(self.checkBox_8_analyticSignal, 3, 0, 1, 3)

        g.setColumnStretch(6, 1)
        return gb

    # ------------------------------------------------------------------
    # TAB 2 – Conv + Stats
    # ------------------------------------------------------------------
    def _tab_conv_stats(self):
        tab = QWidget()
        tab.setObjectName("Fieldwork_preparation")
        tab.setStyleSheet("#Fieldwork_preparation { " + TAB_BG + " }")

        outer = QVBoxLayout(tab)
        outer.setContentsMargins(6, 6, 6, 6)
        outer.setSpacing(4)

        # ── Fixed top: Select Grid ───────────────────────────────────
        top = QWidget()
        tl = QHBoxLayout(top)
        tl.setContentsMargins(0, 0, 0, 0)
        self.label_47 = QLabel(_tr("Select Grid"))
        self.label_47.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.mMapLayerComboBox_selectGrid_Conv = QgsMapLayerComboBox()
        tl.addWidget(self.label_47)
        tl.addWidget(self.mMapLayerComboBox_selectGrid_Conv, 1)
        outer.addWidget(top)

        # ── Fixed: Apply Processing + live preview controls ─────────
        self.pushButton_3_applyProcessing_Conv = QPushButton(_tr("Apply Processing"))
        self.pushButton_3_applyProcessing_Conv.setStyleSheet(
            "font-weight: bold;")
        outer.addWidget(
            self._apply_preview_bar(
                self.pushButton_3_applyProcessing_Conv, suffix="_conv"
            )
        )

        # ── Scrollable middle ────────────────────────────────────────
        sc = QWidget()
        sl = QVBoxLayout(sc)
        sl.setContentsMargins(2, 2, 2, 2)
        sl.setSpacing(6)
        sl.addWidget(self._group_conv_filters())
        sl.addWidget(self._group_spatial_stats())
        sl.addWidget(self._group_edge_detectors())
        sl.addWidget(self._group_domain_detection())
        sl.addWidget(self._group_landform())
        sl.addStretch()
        outer.addWidget(self._scroll_wrap(sc), 1)
        outer.addWidget(self._grid_info_bar())
        return tab

    # ------------------------------------------------------------------
    # TAB 3 – Multiband: radiometric ratios, log-ratios, PCA / ICA
    # ------------------------------------------------------------------
    def _tab_multiband(self):
        tab = QWidget()
        tab.setObjectName("Multiband_tab")
        tab.setStyleSheet("#Multiband_tab { " + TAB_BG + " }")

        outer = QVBoxLayout(tab)
        outer.setContentsMargins(6, 6, 6, 6)
        outer.setSpacing(4)

        # ── Fixed top: Select Grid ───────────────────────────────────
        top = QWidget()
        tl = QHBoxLayout(top)
        tl.setContentsMargins(0, 0, 0, 0)
        lbl = QLabel(_tr("Select Grid"))
        lbl.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.mMapLayerComboBox_selectGrid_Multi = QgsMapLayerComboBox()
        tl.addWidget(lbl)
        tl.addWidget(self.mMapLayerComboBox_selectGrid_Multi, 1)
        outer.addWidget(top)

        # ── Fixed: Apply Processing + live preview controls ─────────
        self.pushButton_3_applyProcessing_Multi = QPushButton(_tr("Apply Processing"))
        self.pushButton_3_applyProcessing_Multi.setStyleSheet("font-weight: bold;")
        outer.addWidget(
            self._apply_preview_bar(
                self.pushButton_3_applyProcessing_Multi, suffix="_multi"
            )
        )

        # ── Scrollable middle ────────────────────────────────────────
        sc = QWidget()
        sl = QVBoxLayout(sc)
        sl.setContentsMargins(2, 2, 2, 2)
        sl.setSpacing(6)
        sl.addWidget(self._group_radiometrics())
        sl.addWidget(self._group_multivar_stats())
        sl.addStretch()
        outer.addWidget(self._scroll_wrap(sc), 1)
        outer.addWidget(self._grid_info_bar())
        return tab

    # ------------------------------------------------------------------
    # Group: Convolution Filters
    # ------------------------------------------------------------------
    def _group_conv_filters(self):
        gb = _group_box(_tr("Convolution Filters"))
        g = QGridLayout(gb)
        g.setSpacing(4)

        hdr_lbl = QLabel(_tr("Filter size (odd numbers)"))
        hdr_lbl.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)

        # Mean
        self.checkBox_Mean = QCheckBox(_tr("Mean"))
        self.lineEdit_Mean_size = QLineEdit("3")
        self.lineEdit_Mean_size.setFixedWidth(50)
        g.addWidget(self.checkBox_Mean,       0, 0)
        g.addWidget(hdr_lbl,                  0, 1)
        g.addWidget(self.lineEdit_Mean_size,  0, 2)

        # Median
        self.checkBox_Median = QCheckBox(_tr("Median"))
        lbl_med = QLabel(_tr("Filter size (odd numbers)"))
        lbl_med.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.lineEdit_Median_size = QLineEdit("3")
        self.lineEdit_Median_size.setFixedWidth(50)
        g.addWidget(self.checkBox_Median,     1, 0)
        g.addWidget(lbl_med,                  1, 1)
        g.addWidget(self.lineEdit_Median_size, 1, 2)

        # Gaussian
        self.checkBox_Gaussian = QCheckBox(_tr("Gaussian"))
        self.label_65 = QLabel(_tr("Sigma"))
        self.label_65.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.lineEdit_Gaussian_Sigma = QLineEdit("1")
        self.lineEdit_Gaussian_Sigma.setFixedWidth(50)
        g.addWidget(self.checkBox_Gaussian,   2, 0)
        g.addWidget(self.label_65,            2, 1)
        g.addWidget(self.lineEdit_Gaussian_Sigma, 2, 2)

        # Directional
        self.checkBox_Directional = QCheckBox(_tr("Directional"))
        self.label_36 = QLabel(_tr("Direction"))
        self.label_36.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.comboBox_Dir_dir = QComboBox()
        self.comboBox_Dir_dir.setFixedWidth(70)
        g.addWidget(self.checkBox_Directional, 3, 0)
        g.addWidget(self.label_36,             3, 1)
        g.addWidget(self.comboBox_Dir_dir,     3, 2)

        # Sun Shading
        self.checkBox_SunShading = QCheckBox(_tr("Sun Shading"))
        self.label_64 = QLabel(_tr("Azimuth"))
        self.label_64.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.lineEdit_SunSh_Az = QLineEdit("-45")
        self.lineEdit_SunSh_Az.setFixedWidth(50)
        self.label_68 = QLabel(_tr("Zenith"))
        self.label_68.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.lineEdit_SunSh_Zn = QLineEdit("45")
        self.lineEdit_SunSh_Zn.setFixedWidth(50)
        self.checkBox_relief = QCheckBox(_tr("relief"))
        self.checkBox_relief.setChecked(True)

        g.addWidget(self.checkBox_SunShading, 4, 0)
        g.addWidget(self.label_64,            4, 1)
        g.addWidget(self.lineEdit_SunSh_Az,   4, 2)
        g.addWidget(self.label_68,            4, 3)
        g.addWidget(self.lineEdit_SunSh_Zn,   4, 4)
        g.addWidget(self.checkBox_relief,     4, 5)

        g.setColumnStretch(6, 1)
        return gb

    # ------------------------------------------------------------------
    # Group: Spatial Statistics
    # ------------------------------------------------------------------
    def _group_spatial_stats(self):
        gb = _group_box(_tr("Spatial Statistics"))
        g = QGridLayout(gb)
        g.setSpacing(4)

        # Window size row
        lbl_ws = QLabel(_tr("Window size for all filters (odd numbers)"))
        lbl_ws.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.label_78 = lbl_ws
        self.lineEdit_SS_Window = QLineEdit("5")
        self.lineEdit_SS_Window.setFixedWidth(50)
        g.addWidget(lbl_ws,                   0, 0, 1, 3)
        g.addWidget(self.lineEdit_SS_Window,  0, 3)

        # Stats checkboxes
        self.checkBox_SS_Min = QCheckBox(_tr("Min"))
        self.checkBox_SS_Max = QCheckBox(_tr("Max"))
        self.checkBox_SS_Variance = QCheckBox(_tr("Variance"))
        self.checkBox_SS_StdDev = QCheckBox(_tr("Standard Deviation"))
        self.checkBox_SS_Skewness = QCheckBox(_tr("Skewness"))
        self.checkBox_SS_Kurtosis = QCheckBox(_tr("Kurtosis"))
        self.checkBox_SS_Anisotropy = QCheckBox(_tr("Local Anisotropy"))
        self.comboBox_SS_Anisotropy_WinType = QComboBox()
        self.comboBox_SS_Anisotropy_WinType.addItems([_tr("Gaussian"), _tr("Square")])
        self.comboBox_SS_Anisotropy_WinType.setFixedWidth(90)
        # orientation from the gradient (edges) or the curvature (thin lines)
        self.comboBox_SS_Anisotropy_Method = QComboBox()
        self.comboBox_SS_Anisotropy_Method.addItems([_tr("Gradient (edges)"), _tr("Curvature (lines)")])

        g.addWidget(self.checkBox_SS_Min,     1, 0)
        g.addWidget(self.checkBox_SS_Max,     1, 2)
        g.addWidget(self.checkBox_SS_Variance, 2, 0)
        g.addWidget(self.checkBox_SS_StdDev,  2, 2)
        g.addWidget(self.checkBox_SS_Skewness, 3, 0)
        g.addWidget(self.checkBox_SS_Kurtosis, 3, 2)
        g.addWidget(self.checkBox_SS_Anisotropy,         4, 0, 1, 2)
        g.addWidget(self.comboBox_SS_Anisotropy_WinType, 4, 2, 1, 2)
        g.addWidget(self.comboBox_SS_Anisotropy_Method,  4, 4, 1, 3)

        # Anisotropy connectivity analysis
        self.checkBox_SS_ChainLength  = QCheckBox(_tr("Chain Length"))
        self.checkBox_SS_Streamline   = QCheckBox(_tr("Streamline Length"))

        lbl_aniso_thr = QLabel(_tr("Aniso thresh:"))
        lbl_aniso_thr.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.doubleSpinBox_SS_AnisoThresh = QDoubleSpinBox()
        self.doubleSpinBox_SS_AnisoThresh.setRange(0.0, 1.0)
        self.doubleSpinBox_SS_AnisoThresh.setSingleStep(0.05)
        self.doubleSpinBox_SS_AnisoThresh.setValue(0.3)
        self.doubleSpinBox_SS_AnisoThresh.setFixedWidth(55)

        lbl_ang_tol = QLabel(_tr("Angle tol°:"))
        lbl_ang_tol.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.doubleSpinBox_SS_AngleTol = QDoubleSpinBox()
        self.doubleSpinBox_SS_AngleTol.setRange(1.0, 90.0)
        self.doubleSpinBox_SS_AngleTol.setSingleStep(5.0)
        self.doubleSpinBox_SS_AngleTol.setValue(22.5)
        self.doubleSpinBox_SS_AngleTol.setFixedWidth(55)

        lbl_steps = QLabel(_tr("Max steps:"))
        lbl_steps.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.spinBox_SS_MaxSteps = QSpinBox()
        self.spinBox_SS_MaxSteps.setRange(10, 2000)
        self.spinBox_SS_MaxSteps.setSingleStep(50)
        self.spinBox_SS_MaxSteps.setValue(200)
        self.spinBox_SS_MaxSteps.setFixedWidth(55)

        lbl_search_r = QLabel(_tr("Search r:"))
        lbl_search_r.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.spinBox_SS_SearchRadius = QSpinBox()
        self.spinBox_SS_SearchRadius.setRange(1, 10)
        self.spinBox_SS_SearchRadius.setSingleStep(1)
        self.spinBox_SS_SearchRadius.setValue(2)
        self.spinBox_SS_SearchRadius.setFixedWidth(45)

        # Chain Length and Streamline Length don't work well yet: their widgets
        # are kept (hidden) so the processing code that reads them still runs
        for w in (self.checkBox_SS_ChainLength, self.checkBox_SS_Streamline,
                  lbl_aniso_thr, self.doubleSpinBox_SS_AnisoThresh,
                  lbl_ang_tol, self.doubleSpinBox_SS_AngleTol,
                  lbl_steps, self.spinBox_SS_MaxSteps,
                  lbl_search_r, self.spinBox_SS_SearchRadius):
            w.setParent(gb)
            w.hide()

        g.setColumnStretch(8, 1)
        return gb

    # ------------------------------------------------------------------
    # Group: Radiometrics
    # ------------------------------------------------------------------
    def _group_radiometrics(self):
        gb = _group_box(_tr("Radiometrics"))
        g = QGridLayout(gb)
        g.setSpacing(4)

        # K / eTh / eU inputs (bands of one multiband grid or separate grids),
        # above the three radiometric filters that use them
        lbl_rad = QLabel(_tr("Radiometric grids (Efimov, Kd/Ud, Ternary gradient, Log-ratio):"))
        g.addWidget(lbl_rad, 0, 0, 1, 6)
        # the band labels hint that one 3-band grid (ternary order K, Th, U)
        # can feed all three rows
        for row, key, text, band_text in (
            (1, "K", "K", "Band 1 or 3 Band"),
            (2, "Th", "eTh", "Band 2"),
            (3, "U", "eU", "Band 3"),
        ):
            lbl = QLabel(_tr(text))
            lbl.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
            combo = QgsMapLayerComboBox()
            lbl_band = QLabel(_tr(band_text))
            lbl_band.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
            band = QComboBox()
            band.setMinimumWidth(90)
            setattr(self, f"mMapLayerComboBox_Rad_{key}", combo)
            setattr(self, f"comboBox_Rad_{key}_band", band)
            g.addWidget(lbl,      row, 0)
            g.addWidget(combo,    row, 1, 1, 3)
            g.addWidget(lbl_band, row, 4)
            g.addWidget(band,     row, 5)

        # Radiometric ratios
        self.checkBox_Efimov = QCheckBox(_tr("Efimov F-parameter (K·eU/eTh)"))
        g.addWidget(self.checkBox_Efimov, 4, 0, 1, 4)

        self.checkBox_Kd = QCheckBox(_tr("Kd"))
        self.checkBox_Ud = QCheckBox(_tr("Ud"))
        lbl_kdud = QLabel(_tr("Background"))
        lbl_kdud.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.comboBox_KdUd_method = QComboBox()
        self.comboBox_KdUd_method.addItems([_tr("Ratio of means"), _tr("Linear regression")])
        g.addWidget(self.checkBox_Kd,          5, 0)
        g.addWidget(self.checkBox_Ud,          5, 1)
        g.addWidget(lbl_kdud,                  5, 2)
        g.addWidget(self.comboBox_KdUd_method, 5, 3, 1, 3)

        # Ternary (multichannel) gradient of K, eU, eTh
        self.checkBox_TernGrad = QCheckBox(_tr("Ternary Gradient (vector Sobel)"))
        lbl_tg = QLabel(_tr("Scaling"))
        lbl_tg.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.comboBox_TernGrad_scaling = QComboBox()
        self.comboBox_TernGrad_scaling.addItems([_tr("Z-score"), _tr("CLR")])
        g.addWidget(self.checkBox_TernGrad,         6, 0, 1, 2)
        g.addWidget(lbl_tg,                         6, 2)
        g.addWidget(self.comboBox_TernGrad_scaling, 6, 3, 1, 3)

        g.setColumnStretch(8, 1)
        return gb

    # ------------------------------------------------------------------
    # Group: Landform
    # ------------------------------------------------------------------
    def _group_landform(self):
        gb = _group_box(_tr("Landform"))
        g = QGridLayout(gb)
        g.setSpacing(4)

        # MRVBF / MRRTF (Multiresolution Valley Bottom / Ridge Top Flatness)
        self.checkBox_MRVBF = QCheckBox(_tr("MRVBF / MRRTF / Slope"))

        self.label_mrvbf_tslope = QLabel(_tr("Slope Threshold"))
        self.label_mrvbf_tslope.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.lineEdit_MRVBF_tslope = QLineEdit("16")
        self.lineEdit_MRVBF_tslope.setFixedWidth(55)

        self.label_mrvbf_tpctlv = QLabel(_tr("Pctl Lowness"))
        self.label_mrvbf_tpctlv.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.lineEdit_MRVBF_tpctlv = QLineEdit("0.40")
        self.lineEdit_MRVBF_tpctlv.setFixedWidth(55)

        self.label_mrvbf_tpctlr = QLabel(_tr("Pctl Upness"))
        self.label_mrvbf_tpctlr.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.lineEdit_MRVBF_tpctlr = QLineEdit("0.35")
        self.lineEdit_MRVBF_tpctlr.setFixedWidth(55)

        self.label_mrvbf_pslope = QLabel(_tr("Slope Shape"))
        self.label_mrvbf_pslope.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.lineEdit_MRVBF_pslope = QLineEdit("4")
        self.lineEdit_MRVBF_pslope.setFixedWidth(55)

        self.label_mrvbf_ppctl = QLabel(_tr("Pctl Shape"))
        self.label_mrvbf_ppctl.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.lineEdit_MRVBF_ppctl = QLineEdit("3")
        self.lineEdit_MRVBF_ppctl.setFixedWidth(55)

        self.label_mrvbf_maxres = QLabel(_tr("Max Res %"))
        self.label_mrvbf_maxres.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.lineEdit_MRVBF_maxres = QLineEdit("100")
        self.lineEdit_MRVBF_maxres.setFixedWidth(55)

        g.addWidget(self.checkBox_MRVBF,        0, 0, 1, 2)
        g.addWidget(self.label_mrvbf_tslope,    0, 2)
        g.addWidget(self.lineEdit_MRVBF_tslope, 0, 3)
        g.addWidget(self.label_mrvbf_tpctlv,    0, 4)
        g.addWidget(self.lineEdit_MRVBF_tpctlv, 0, 5)
        g.addWidget(self.label_mrvbf_tpctlr,    1, 2)
        g.addWidget(self.lineEdit_MRVBF_tpctlr, 1, 3)
        g.addWidget(self.label_mrvbf_pslope,    1, 4)
        g.addWidget(self.lineEdit_MRVBF_pslope, 1, 5)
        g.addWidget(self.label_mrvbf_ppctl,     2, 2)
        g.addWidget(self.lineEdit_MRVBF_ppctl,  2, 3)
        g.addWidget(self.label_mrvbf_maxres,    2, 4)
        g.addWidget(self.lineEdit_MRVBF_maxres, 2, 5)

        g.setColumnStretch(8, 1)
        return gb

    # ------------------------------------------------------------------
    # Group: Multivariate Statistical Analysis
    # ------------------------------------------------------------------
    def _group_multivar_stats(self):
        gb = _group_box(_tr("Multivariate Statistical Analysis"))
        g = QGridLayout(gb)
        g.setSpacing(4)

        lbl_comp = QLabel(_tr("Number of Components (0=all)"))
        lbl_comp.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        lbl_comp2 = QLabel(_tr("Number of Components (0=all)"))
        lbl_comp2.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)

        self.checkBox_PCA = QCheckBox(_tr("Principal Component Analysis"))
        self.mQgsSpinBox_PCA = QgsSpinBox()
        self.label = lbl_comp

        self.checkBox_ICA = QCheckBox(_tr("Independent Component Analysis"))
        self.mQgsSpinBox_ICA = QgsSpinBox()
        self.label_2 = lbl_comp2

        # Log-ratio transform (compositional data) before PCA/ICA
        self.checkBox_LogRatio = QCheckBox(_tr("Log-ratio transform"))
        lbl_lr = QLabel(_tr("Type"))
        lbl_lr.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.comboBox_LogRatio_type = QComboBox()
        self.comboBox_LogRatio_type.addItems(["CLR", "ILR"])
        self.comboBox_LogRatio_type.setFixedWidth(70)

        g.addWidget(self.checkBox_LogRatio,       0, 0)
        g.addWidget(lbl_lr,                       0, 1)
        g.addWidget(self.comboBox_LogRatio_type,  0, 2)
        g.addWidget(self.checkBox_PCA,     1, 0)
        g.addWidget(lbl_comp,              1, 1)
        g.addWidget(self.mQgsSpinBox_PCA,  1, 2)
        g.addWidget(self.checkBox_ICA,     2, 0)
        g.addWidget(lbl_comp2,             2, 1)
        g.addWidget(self.mQgsSpinBox_ICA,  2, 2)

        g.setColumnStretch(3, 1)
        return gb

    # ------------------------------------------------------------------
    # Group: Edge Detectors
    # ------------------------------------------------------------------
    def _group_edge_detectors(self):
        gb = _group_box(_tr("Edge Detectors"))
        g = QGridLayout(gb)
        g.setSpacing(4)

        self._window_row(g, 0, "checkBox_NSTD", "Normalised Standard Deviation (NSTD)",
                         "lineEdit_NSTD_window", "5", bullet=True)
        self._window_row(g, 1, "checkBox_NAVEdge", "NAV-Edge",
                         "lineEdit_NAV_window", "7", bullet=True)
        lbl_cof = QLabel(_tr("Aniso scale"))
        lbl_cof.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.lineEdit_NAV_cof = QLineEdit("2")
        self.lineEdit_NAV_cof.setFixedWidth(50)
        g.addWidget(lbl_cof,               1, 3)
        g.addWidget(self.lineEdit_NAV_cof, 1, 4)

        # --- Form lines: smooth polylines traced along crests -> shapefile
        sep = QFrame()
        sep.setFrameShape(QFrame.HLine)
        sep.setFrameShadow(QFrame.Sunken)
        g.addWidget(sep, 2, 0, 1, 6)
        lbl_fl = QLabel(_tr("Form lines (smooth polylines along crests, saved as a shapefile)"))
        lbl_fl.setStyleSheet("font-weight: bold;")
        g.addWidget(lbl_fl, 3, 0, 1, 6)

        fl = QGridLayout()
        fl.setSpacing(4)

        def num(attr, label, value, lo, hi, stepv, decimals, row, col):
            lbl = QLabel(_tr(label))
            lbl.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
            sb = QDoubleSpinBox()
            sb.setDecimals(decimals)
            sb.setRange(lo, hi)
            sb.setSingleStep(stepv)
            sb.setValue(value)
            sb.setFixedWidth(65)
            setattr(self, attr, sb)
            fl.addWidget(lbl, row, col)
            fl.addWidget(sb, row, col + 1)

        num("doubleSpinBox_FL_seed",    "Seed",            0.85, 0.05, 1.0, 0.05, 2, 0, 0)
        num("doubleSpinBox_FL_stop",    "Stop",            0.55, 0.0, 1.0, 0.05, 2, 0, 2)
        num("doubleSpinBox_FL_gap",     "Gap (cells)",     6.0, 0.0, 200.0, 1.0, 1, 0, 4)
        num("doubleSpinBox_FL_gain",    "Local gain (cells)", 0.0, 0.0, 500.0, 5.0, 0, 1, 0)
        num("doubleSpinBox_FL_orient",  "Trend scale (cells)", 5.0, 1.0, 100.0, 1.0, 1, 1, 2)
        num("doubleSpinBox_FL_smooth",  "Smoothing (cells)", 1.0, 0.0, 20.0, 0.25, 2, 1, 4)
        num("doubleSpinBox_FL_ridge",   "Crest scale (cells)", 1.5, 0.5, 20.0, 0.5, 1, 2, 0)
        num("doubleSpinBox_FL_spacing", "Spacing (cells)", 2.5, 0.5, 50.0, 0.5, 1, 2, 2)
        num("doubleSpinBox_FL_minlen",  "Min length (cells)", 15.0, 2.0, 10000.0, 5.0, 0, 2, 4)
        num("doubleSpinBox_FL_turn",    "Max turn (deg/cell)", 12.0, 1.0, 90.0, 1.0, 0, 3, 0)

        # method: crest following (above) or local phase (crests + troughs, below)
        lbl_m = QLabel(_tr("Method"))
        lbl_m.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.comboBox_FL_method = QComboBox()
        self.comboBox_FL_method.addItems([_tr("Crest following"), _tr("Phase (crests + troughs)")])
        fl.addWidget(lbl_m, 3, 2)
        fl.addWidget(self.comboBox_FL_method, 3, 3, 1, 3)
        num("doubleSpinBox_FL_lam",     "Wavelength (cells)", 6.0, 2.0, 200.0, 1.0, 1, 4, 0)
        num("doubleSpinBox_FL_along",   "Along strike (cells)", 16.0, 0.0, 200.0, 1.0, 1, 4, 2)
        num("doubleSpinBox_FL_pgap",    "Phase gap (cells)", 30.0, 0.0, 500.0, 1.0, 1, 4, 4)
        num("doubleSpinBox_FL_link",    "Link angle (deg)", 35.0, 5.0, 90.0, 5.0, 0, 5, 0)
        num("doubleSpinBox_FL_gate",    "Noise gate", 0.25, 0.0, 1.0, 0.05, 2, 5, 2)
        self.checkBox_FL_keep_gated = QCheckBox(_tr("Keep gated lines"))
        fl.addWidget(self.checkBox_FL_keep_gated, 5, 4, 1, 2)

        self.pushButton_FormLines = QPushButton(_tr("Calculate Form Lines"))
        self.pushButton_FormLines.setStyleSheet("font-weight: bold;")
        fl.addWidget(self.pushButton_FormLines, 6, 2, 1, 4)
        fl.setColumnStretch(6, 1)
        g.addLayout(fl, 4, 0, 1, 6)

        g.setColumnStretch(5, 1)
        return gb

    # ------------------------------------------------------------------
    # Group: Domain Detection (edge-preserving smoothers)
    # ------------------------------------------------------------------
    def _group_domain_detection(self):
        gb = _group_box(_tr("Domain Detection"))
        g = QGridLayout(gb)
        g.setSpacing(4)
        self._window_row(g, 0, "checkBox_SNN", "Symmetric Nearest Neighbour (SNN)",
                         "lineEdit_SNN_window", "3")
        self._window_row(g, 1, "checkBox_Kuwahara", "Kuwahara",
                         "lineEdit_Kuwahara_window", "5")
        # the generalized filter: smooth sectors instead of four square quadrants
        self.checkBox_Kuwahara_generalized = QCheckBox(_tr("generalized"))
        g.addWidget(self.checkBox_Kuwahara_generalized, 1, 3)
        g.setColumnStretch(4, 1)
        return gb

    def _window_row(self, g, row, attr_cb, text, attr_le, default, bullet=False):
        """Checkbox + 'Window' + size box on one row of a grid layout; bullet=True
        adds the ● marker of filters meant for RTP/RTE magnetic or gravity data."""
        cb = QCheckBox(_tr(text))
        lbl = QLabel(_tr("Window"))
        lbl.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        le = QLineEdit(default)
        le.setFixedWidth(50)
        setattr(self, attr_cb, cb)
        setattr(self, attr_le, le)
        if bullet:
            dot = QLabel("●")
            dot.setAlignment(Qt.AlignmentFlag.AlignCenter)
            g.addLayout(self._bullet_check(dot, cb), row, 0)
        else:
            g.addWidget(cb, row, 0)
        g.addWidget(lbl, row, 1)
        g.addWidget(le,  row, 2)

    # ------------------------------------------------------------------
    # Group: Euler Deconvolution
    # ------------------------------------------------------------------
    def _group_euler(self):
        gb = _group_box(_tr("Euler Deconvolution"))
        g = QGridLayout(gb)
        g.setSpacing(4)

        self.checkBox_ED = QCheckBox(_tr("Euler Deconvolution"))
        self.checkBox_ED_Stats = QCheckBox(_tr("Stats"))
        self.label_79 = QLabel(_tr("Threshold"))
        self.label_79.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.doubleSpinBox_ED_Threshold = QDoubleSpinBox()
        self.doubleSpinBox_ED_Threshold.setDecimals(5)
        self.doubleSpinBox_ED_Threshold.setMinimum(0.00001)
        self.doubleSpinBox_ED_Threshold.setMaximum(1.0)
        self.doubleSpinBox_ED_Threshold.setSingleStep(0.1)
        self.doubleSpinBox_ED_Threshold.setValue(0.1)
        self.label_80 = QLabel(_tr("Window (odd)"))
        self.label_80.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.lineEdit_ED_Window = QLineEdit("5")
        self.lineEdit_ED_Window.setFixedWidth(45)

        g.addWidget(self.checkBox_ED,               0, 0)
        g.addWidget(self.checkBox_ED_Stats,          0, 1)
        g.addWidget(self.label_79,                   0, 2)
        g.addWidget(self.doubleSpinBox_ED_Threshold, 0, 3)
        g.addWidget(self.label_80,                   0, 4)
        g.addWidget(self.lineEdit_ED_Window,         0, 5)

        g.setColumnStretch(6, 1)
        return gb

    # ------------------------------------------------------------------
    # TAB 3 – Grid + Wavelets
    # ------------------------------------------------------------------
    def _tab_grid_wavelets(self):
        tab = QWidget()
        tab.setObjectName("Data_management")
        tab.setStyleSheet("#Data_management { " + TAB_BG + " }")

        outer = QVBoxLayout(tab)
        outer.setContentsMargins(0, 0, 0, 0)
        outer.setSpacing(0)

        # Fixed bar: gridding and worms run as background tasks
        bar = QWidget()
        bar_layout = QHBoxLayout(bar)
        bar_layout.setContentsMargins(6, 4, 6, 0)
        self.pushButton_cancel_grid = QPushButton(_tr("Cancel running calculation"))
        self.pushButton_cancel_grid.setToolTip(
            _tr("Stop the running calculation. It stops at its next checkpoint "
                "and nothing from it is saved.")
        )
        self.pushButton_cancel_grid.setEnabled(False)  # only while one is running
        bar_layout.addWidget(self.pushButton_cancel_grid)
        bar_layout.addStretch()
        outer.addWidget(bar)

        sc = QWidget()
        sl = QVBoxLayout(sc)
        sl.setContentsMargins(6, 6, 6, 6)
        sl.setSpacing(6)
        sl.addWidget(self._group_import_points())
        sl.addWidget(self._group_gridding())
        sl.addWidget(self._group_worm_header())
        sl.addWidget(self._group_worms())
        # WTMM (Wavelet Transform Modulus Maxima) is retained in code but its
        # UI is hidden — build the widgets so SGTool.py references stay valid,
        # then keep the group off-screen.
        self._wtmm_group = self._group_wtmm()
        self._wtmm_group.setVisible(False)
        sl.addWidget(self._wtmm_group)
        sl.addStretch()

        outer.addWidget(self._scroll_wrap(sc), 1)
        outer.addWidget(self._grid_info_bar())
        return tab

    # ------------------------------------------------------------------
    # Group: Import point or line data
    # ------------------------------------------------------------------
    def _group_import_points(self):
        gb = _group_box(_tr("Import point or line data"))
        g = QGridLayout(gb)
        g.setSpacing(4)

        # Row 0: point/line data file
        self.label_53 = QLabel(_tr("Point/Line data"))
        self.label_53.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.lineEdit_loadPointsPath = QLineEdit()
        self.pushButton_selectPoints = QPushButton("...")
        self.pushButton_selectPoints.setFixedWidth(30)

        g.addWidget(self.label_53,              0, 0)
        g.addWidget(self.lineEdit_loadPointsPath, 0, 1)
        g.addWidget(self.pushButton_selectPoints, 0, 2)

        # Row 1: CRS
        self.mQgsProjectionSelectionWidget = QgsProjectionSelectionWidget()
        self.mQgsProjectionSelectionWidget.setEnabled(False)
        g.addWidget(self.mQgsProjectionSelectionWidget, 1, 0, 1, 3)

        # Row 2: X column
        self.label_44 = QLabel("long_x")
        self.label_44.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.comboBox_grid_x = QComboBox()
        self.comboBox_grid_x.setEnabled(False)
        g.addWidget(self.label_44,       2, 0)
        g.addWidget(self.comboBox_grid_x, 2, 1, 1, 2)

        # Row 3: Y column
        self.label_45 = QLabel("lat_y")
        self.label_45.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.comboBox_grid_y = QComboBox()
        self.comboBox_grid_y.setEnabled(False)

        self.checkBox_load_tie_lines = QCheckBox(_tr("Load Tie Lines from XYZ files"))
        self.pushButton_load_point_data = QPushButton(_tr("Import Data"))
        self.pushButton_load_point_data.setStyleSheet("font-weight: bold;")
        self.pushButton_load_point_data.setEnabled(False)

        g.addWidget(self.label_45,       3, 0)
        g.addWidget(self.comboBox_grid_y, 3, 1)
        g.addWidget(self.checkBox_load_tie_lines, 3, 2)

        g.addWidget(self.pushButton_load_point_data, 4, 1, 1, 2)

        g.setColumnStretch(1, 1)
        return gb

    # ------------------------------------------------------------------
    # Group: Gridding
    # ------------------------------------------------------------------
    def _group_gridding(self):
        gb = _group_box(_tr("Gridding"))
        g = QGridLayout(gb)
        g.setSpacing(4)

        # Select points layer + data field
        self.label_54 = QLabel(_tr("Select points layer"))
        self.label_54.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.mMapLayerComboBox_selectGrid_3 = QgsMapLayerComboBox()
        self.label_55 = QLabel(_tr("Select Data Field"))
        self.label_55.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.comboBox_select_grid_data_field = QComboBox()

        g.addWidget(self.label_54,                       0, 0)
        g.addWidget(self.mMapLayerComboBox_selectGrid_3, 0, 1, 1, 3)
        g.addWidget(self.label_55,                       1, 0)
        g.addWidget(self.comboBox_select_grid_data_field, 1, 1, 1, 3)

        # Cell size + # cells
        self.label_77 = QLabel(_tr("Cell Size\n(proj Units)"))
        self.label_77.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.doubleSpinBox_cellsize = QDoubleSpinBox()
        self.doubleSpinBox_cellsize.setDecimals(6)
        self.doubleSpinBox_cellsize.setMinimum(0.000001)
        self.doubleSpinBox_cellsize.setMaximum(9999999.99)
        self.doubleSpinBox_cellsize.setSingleStep(10.0)
        self.doubleSpinBox_cellsize.setValue(100.0)

        self.label_51 = QLabel(_tr("# Cells"))
        self.label_51.setStyleSheet("font-weight: bold;")
        self.label_49 = QLabel("X")
        self.label_49.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.nx_label = QLabel("0")
        self.label_48 = QLabel("Y")
        self.label_48.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.ny_label = QLabel("0")

        g.addWidget(self.label_77,            2, 0)
        g.addWidget(self.doubleSpinBox_cellsize, 2, 1)
        g.addWidget(self.label_51,            2, 2)
        g.addWidget(self.label_49,            2, 3)
        g.addWidget(self.nx_label,            2, 4)
        g.addWidget(self.label_48,            3, 3)
        g.addWidget(self.ny_label,            3, 4)

        # ── IDW gridding (its own row) ───────────────────────────────
        self.label_idw_hdr = QLabel(_tr("Inverse Distance Weighting"))
        self.label_idw_hdr.setStyleSheet("font-weight: bold;")
        g.addWidget(self.label_idw_hdr, 4, 0, 1, 4)
        self.pushButton_idw_2 = QPushButton(_tr("IDW Gridding"))
        self.pushButton_idw_2.setStyleSheet("font-weight: bold;")
        g.addWidget(self.pushButton_idw_2, 5, 1, 1, 3)

        # ── Multilevel B-Spline (MBA) block ──────────────────────────
        self.label_bspline_hdr = QLabel(_tr("Multilevel B-Spline (MBA)"))
        self.label_bspline_hdr.setStyleSheet("font-weight: bold;")
        g.addWidget(self.label_bspline_hdr, 6, 0, 1, 4)

        self.label_bspline_eps = QLabel(_tr("Threshold Error"))
        self.label_bspline_eps.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.lineEdit_bspline_epsilon = QLineEdit("0.0001")
        self.lineEdit_bspline_epsilon.setFixedWidth(70)

        self.label_bspline_lvl = QLabel(_tr("Max Levels"))
        self.label_bspline_lvl.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.spinBox_bspline_levels = QSpinBox()
        self.spinBox_bspline_levels.setMinimum(1)
        self.spinBox_bspline_levels.setMaximum(20)
        self.spinBox_bspline_levels.setValue(11)
        self.spinBox_bspline_levels.setFixedWidth(55)

        self.checkBox_bspline_ignore = QCheckBox(_tr("Ignore values <"))
        self.lineEdit_bspline_ignore = QLineEdit("-99999")
        self.lineEdit_bspline_ignore.setFixedWidth(70)

        g.addWidget(self.label_bspline_eps,        7, 0)
        g.addWidget(self.lineEdit_bspline_epsilon, 7, 1)
        g.addWidget(self.label_bspline_lvl,        7, 2)
        g.addWidget(self.spinBox_bspline_levels,   7, 3)
        # the value entry sits right after the checkbox text
        ignore_row = QHBoxLayout()
        ignore_row.setContentsMargins(0, 0, 0, 0)
        ignore_row.setSpacing(4)
        ignore_row.addWidget(self.checkBox_bspline_ignore)
        ignore_row.addWidget(self.lineEdit_bspline_ignore)
        ignore_row.addStretch()
        g.addLayout(ignore_row, 8, 0, 1, 4)

        self.checkBox_bspline_auto = QCheckBox(_tr("Auto"))
        self.checkBox_bspline_auto.setToolTip(_tr(
            "Choose the cell size and Max Levels from the spacing of the points.\n"
            "Editing either value yourself switches Auto off."))
        g.addWidget(self.checkBox_bspline_auto, 9, 0, 1, 2)

        self.pushButton_bspline_3 = QPushButton(_tr("BSpline Gridding"))
        self.pushButton_bspline_3.setStyleSheet("font-weight: bold;")
        g.addWidget(self.pushButton_bspline_3, 10, 1, 1, 3)

        self.label_bspline_auto_info = QLabel("")
        self.label_bspline_auto_info.setWordWrap(True)
        self.label_bspline_auto_info.setStyleSheet("color: #555555;")
        self.label_bspline_auto_info.setVisible(False)
        g.addWidget(self.label_bspline_auto_info, 11, 0, 1, 5)

        g.setColumnStretch(1, 1)
        return gb

    # ------------------------------------------------------------------
    # Worm header (select grid)
    # ------------------------------------------------------------------
    def _group_worm_header(self):
        w = QWidget()
        h = QHBoxLayout(w)
        h.setContentsMargins(4, 0, 4, 0)
        self.label_52 = QLabel(_tr("Select Grid"))
        self.label_52.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.mMapLayerComboBox_selectGrid_worms = QgsMapLayerComboBox()
        h.addWidget(self.label_52)
        h.addWidget(self.mMapLayerComboBox_selectGrid_worms, 1)
        return w

    # ------------------------------------------------------------------
    # Group: BSDWorms
    # ------------------------------------------------------------------
    def _group_worms(self):
        gb = _group_box("BSDWorms")
        self.groupBox_8 = gb
        g = QGridLayout(gb)
        g.setSpacing(4)

        self.label_58 = QLabel(_tr("# Levels"))
        self.label_58.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.spinBox_levels = QSpinBox()
        self.spinBox_levels.setMinimum(1)
        self.spinBox_levels.setValue(10)
        self.checkBox_worms_shp = QCheckBox(_tr("Also save to shapefile"))

        self.label_60 = QLabel(_tr("Base Level"))
        self.label_60.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.doubleSpinBox_base = QDoubleSpinBox()
        self.doubleSpinBox_base.setDecimals(0)
        self.doubleSpinBox_base.setMinimum(0)
        self.doubleSpinBox_base.setMaximum(100000)
        self.doubleSpinBox_base.setSingleStep(100)
        self.doubleSpinBox_base.setValue(1000)

        self.label_62 = QLabel(_tr("Increment"))
        self.label_62.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.doubleSpinBox_inc = QDoubleSpinBox()
        self.doubleSpinBox_inc.setDecimals(0)
        self.doubleSpinBox_inc.setMinimum(0)
        self.doubleSpinBox_inc.setMaximum(100000)
        self.doubleSpinBox_inc.setSingleStep(100)
        self.doubleSpinBox_inc.setValue(1000)

        self.pushButton_worms = QPushButton(_tr("Calculate Worms"))
        self.pushButton_worms.setStyleSheet("font-weight: bold;")

        g.addWidget(self.label_58,         0, 0)
        g.addWidget(self.spinBox_levels,   0, 1)
        g.addWidget(self.checkBox_worms_shp, 0, 2, 1, 2)
        g.addWidget(self.label_60,         1, 0)
        g.addWidget(self.doubleSpinBox_base, 1, 1)
        g.addWidget(self.label_62,         2, 0)
        g.addWidget(self.doubleSpinBox_inc, 2, 1)
        g.addWidget(self.pushButton_worms, 2, 2, 1, 2)

        g.setColumnStretch(3, 1)
        return gb

    # ------------------------------------------------------------------
    # Group: Wavelet Transform Modulus Maxima
    # ------------------------------------------------------------------
    def _group_wtmm(self):
        gb = _group_box(_tr("Wavelet Transform Modulus Maxima"))
        g = QGridLayout(gb)
        g.setSpacing(4)

        # Select points/line layer
        self.label_57 = QLabel(_tr("Select points/line"))
        self.label_57.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.mMapLayerComboBox_selectVectors = QgsMapLayerComboBox()

        self.label_59 = QLabel(_tr("Select feature"))
        self.label_59.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.mFieldComboBox_feature = QComboBox()

        self.label_76 = QLabel(_tr("Select data field"))
        self.label_76.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.mFieldComboBox_data = QgsFieldComboBox()

        self.label_61 = QLabel(_tr("Spacing\n(Proj Units)"))
        self.label_61.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.doubleSpinBox_wtmm_spacing = QDoubleSpinBox()
        self.doubleSpinBox_wtmm_spacing.setDecimals(8)
        self.doubleSpinBox_wtmm_spacing.setMinimum(0)
        self.doubleSpinBox_wtmm_spacing.setMaximum(100000)
        self.doubleSpinBox_wtmm_spacing.setSingleStep(100)
        self.doubleSpinBox_wtmm_spacing.setValue(100)

        self.pushButton_wtmm = QPushButton(_tr("Calculate WTMM"))
        self.pushButton_wtmm.setStyleSheet("font-weight: bold;")

        g.addWidget(self.label_57,                    0, 0)
        g.addWidget(self.mMapLayerComboBox_selectVectors, 0, 1, 1, 3)
        g.addWidget(self.label_59,                    1, 0)
        g.addWidget(self.mFieldComboBox_feature,      1, 1, 1, 3)
        g.addWidget(self.label_76,                    2, 0)
        g.addWidget(self.mFieldComboBox_data,         2, 1, 1, 3)
        g.addWidget(self.label_61,                    3, 0)
        g.addWidget(self.doubleSpinBox_wtmm_spacing,  3, 1)
        g.addWidget(self.pushButton_wtmm,             3, 2, 1, 2)

        g.setColumnStretch(3, 1)
        return gb

    # ------------------------------------------------------------------
    # TAB 4 – Petrophysics
    # ------------------------------------------------------------------
    def _tab_petrophysics(self):
        tab = QWidget()
        tab.setObjectName("Petrophysics")
        tab.setStyleSheet("#Petrophysics { " + TAB_BG + " }")

        outer = QVBoxLayout(tab)
        outer.setContentsMargins(6, 6, 6, 6)
        outer.setSpacing(4)

        # ── Fixed top: Select Grid ───────────────────────────────────
        top = QWidget()
        tl = QHBoxLayout(top)
        tl.setContentsMargins(0, 0, 0, 0)
        lbl = QLabel(_tr("Select Grid"))
        lbl.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.mMapLayerComboBox_selectGrid_Petro = QgsMapLayerComboBox()
        self.mMapLayerComboBox_selectGrid_Petro.setToolTip(
            _tr("Grid the Apparent Petrophysics calculations are applied to")
        )
        tl.addWidget(lbl)
        tl.addWidget(self.mMapLayerComboBox_selectGrid_Petro, 1)
        outer.addWidget(top)

        # ── Fixed: Apply Processing + live preview controls ─────────
        self.pushButton_3_applyProcessing_Petro = QPushButton(_tr("Apply Processing"))
        self.pushButton_3_applyProcessing_Petro.setStyleSheet("font-weight: bold;")
        self.pushButton_3_applyProcessing_Petro.setToolTip(
            _tr("Run the ticked Apparent Petrophysics calculations")
        )
        outer.addWidget(
            self._apply_preview_bar(
                self.pushButton_3_applyProcessing_Petro, suffix="_petro"
            )
        )

        # ── Scrollable middle ────────────────────────────────────────
        sc = QWidget()
        sl = QVBoxLayout(sc)
        sl.setContentsMargins(2, 2, 2, 2)
        sl.setSpacing(6)
        sl.addWidget(self._group_apparent_petro())
        sl.addWidget(self._group_apparent_henkel())
        sl.addWidget(self._group_measured_petro())
        sl.addWidget(self._group_save_plots())
        sl.addStretch()
        outer.addWidget(self._scroll_wrap(sc), 1)
        outer.addWidget(self._grid_info_bar())
        return tab

    @staticmethod
    def _petro_row(layout, *items, indent=True):
        """A row of widgets in a line, indented under its checkbox."""
        box = QHBoxLayout()
        box.setContentsMargins(0, 0, 0, 0)
        box.setSpacing(4)
        if indent:
            box.addSpacing(22)
        for item in items:
            if isinstance(item, str):
                label = QLabel(item)
                label.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
                box.addWidget(label)
            else:
                box.addWidget(item)
        box.addStretch()
        layout.addLayout(box)

    @staticmethod
    def _group_controls(what):
        """'Group similar' tick box and the number of groups (Auto or 2 to 8)."""
        box = QCheckBox(_tr("Group similar"))
        box.setToolTip(
            _tr("Group categories whose distributions are alike and label them A, B, C ...\n"
                "(in order along the x axis). Each category's fraction of {what} per bin is\n"
                "compared with the others (Jensen-Shannon distance on the plotted bins,\n"
                "lightly smoothed) and grouped by average-linkage clustering. Panels are\n"
                "ordered by group, with the letter in the title and a coloured frame; in\n"
                "the sample plot the letter is shown in the legend. Categories with too few\n"
                "{what} to compare are marked - and not grouped. A similar distribution\n"
                "does not mean the same geology: use the groups as a prompt.").format(what=what)
        )
        combo = QComboBox()
        combo.addItems([_tr("Auto")] + [str(n) for n in range(2, 9)])
        combo.setToolTip(
            _tr("Number of groups. Auto cuts the clustering at its largest jump (one group\n"
                "if all the categories are alike).")
        )
        return box, combo

    @staticmethod
    def _plot_button(text):
        """A button that draws a plot as soon as it is pressed."""
        button = QPushButton(text)
        button.setStyleSheet("font-weight: bold;")
        return button

    @staticmethod
    def _short_edit(text, width=60, tip=None):
        edit = QLineEdit(text)
        edit.setFixedWidth(width)
        if tip:
            edit.setToolTip(tip)
        return edit

    # ------------------------------------------------------------------
    # Group: Apparent Petrophysics
    # ------------------------------------------------------------------
    def _group_apparent_petro(self):
        gb = _group_box(_tr("Apparent Petrophysics"))
        v = QVBoxLayout(gb)
        v.setSpacing(4)
        row = lambda *items, indent=True: self._petro_row(v, *items, indent=indent)
        cut_tip = _tr(
            "High-cut wavelength (m). Dividing out the layer response amplifies short\n"
            "wavelengths, so they are removed with a cosine roll-off: wavelengths longer\n"
            "than twice this value are kept, those at this value or shorter removed.\n"
            "Leave blank for 4 x the cell size; 0 for no high-cut."
        )

        # Apparent susceptibility
        self.checkBox_AppSus = QCheckBox(_tr("Apparent Susceptibility"))
        self.checkBox_AppSus.setToolTip(
            _tr("Apparent susceptibility (SI) from a magnetic grid (nT) that has already been\n"
                "reduced to the pole (RTP), or to the equator (RTE: the result is then only\n"
                "approximate).\n"
                "The ground is modelled as a layer of vertical prisms magnetised by induction\n"
                "in the ambient field, and the layer's response is divided out in the\n"
                "Fourier domain. With a finite thickness the mean level cannot be\n"
                "recovered, so values are relative to the background susceptibility set.\n"
                "Output: <grid>_AppSus.")
        )
        row(self.checkBox_AppSus, indent=False)

        self.lineEdit_AppSus_field = self._short_edit(
            "50000", 60,
            _tr("Ambient field strength (nT).\n"
                "Filled in from the IGRF at the centre of the selected grid on the date\n"
                "shown whenever a grid is selected or IGRF is pressed (or from the grid's\n"
                "own metadata if it holds the field intensity). You can also type a value.")
        )
        self.pushButton_AppSus_IGRF = QPushButton("IGRF")
        self.pushButton_AppSus_IGRF.setToolTip(
            _tr("Set the field strength from the IGRF model at the centre of the selected\n"
                "grid on the survey date")
        )
        self.dateEdit_AppSus = QDateEdit(QDate.currentDate())
        self.dateEdit_AppSus.setMinimumDate(QDate(1900, 1, 1))
        self.dateEdit_AppSus.setMaximumDate(QDate(2030, 12, 31))
        self.dateEdit_AppSus.setCalendarPopup(True)
        self.dateEdit_AppSus.setToolTip(_tr("Survey date used for the IGRF field strength"))
        row(_tr("Field (nT)"), self.lineEdit_AppSus_field,
            self.pushButton_AppSus_IGRF, self.dateEdit_AppSus)

        self.lineEdit_AppSus_depth = self._short_edit(
            "0", 60,
            _tr("Depth from the sensor to the top of the magnetic layer (m).\n"
                "0 puts the top of the sources at the sensor. For airborne data set it to\n"
                "the terrain clearance (plus any cover) so the sources sit at the ground.")
        )
        self.checkBox_AppSus_thickness = QCheckBox(_tr("Thickness (m)"))
        self.checkBox_AppSus_thickness.setToolTip(
            _tr("Untick for a layer of infinite thickness (the usual choice); tick to give\n"
                "the layer a finite thickness")
        )
        self.lineEdit_AppSus_thickness = self._short_edit(
            "1000", 60, _tr("Layer thickness (m), used when Thickness is ticked")
        )
        self.lineEdit_AppSus_thickness.setEnabled(False)
        self.checkBox_AppSus_thickness.toggled.connect(
            self.lineEdit_AppSus_thickness.setEnabled
        )
        row(_tr("Depth to top (m)"), self.lineEdit_AppSus_depth,
            self.checkBox_AppSus_thickness, self.lineEdit_AppSus_thickness)

        self.lineEdit_AppSus_background = self._short_edit(
            "0.001", 50,
            _tr("Background susceptibility (SI) added to the result.\n"
                "A magnetic anomaly grid (IGRF removed) has no absolute level, so the\n"
                "calculated susceptibility is relative to an unknown background and is\n"
                "partly negative. A typical background (e.g. 0.001 SI) keeps most values\n"
                "positive; on a log axis, Henkel plots and histograms shift all values to plot\n"
                "above 0 if any are <= 0.")
        )
        self.lineEdit_AppSus_cut = self._short_edit("", 70, cut_tip)
        self.lineEdit_AppSus_cut.setPlaceholderText(_tr("4 x cell"))
        row(_tr("Background (SI)"), self.lineEdit_AppSus_background,
            _tr("High-cut (m)"), self.lineEdit_AppSus_cut)

        # Apparent density
        self.checkBox_AppDens = QCheckBox(_tr("Apparent Density"))
        self.checkBox_AppDens.setToolTip(
            _tr("Apparent density (g/cc) from a Bouguer gravity grid.\n"
                "The ground is modelled as a layer of vertical prisms of finite thickness,\n"
                "and the layer's response is divided out in the Fourier domain. A Bouguer\n"
                "grid's absolute level depends on its datum and the regional field, so it\n"
                "is not used: the result's mean is the background density.\n"
                "Output: <grid>_AppDens.")
        )
        self.comboBox_AppDens_units = QComboBox()
        self.comboBox_AppDens_units.addItems(["mGal", "µm/s² (gu)"])
        self.comboBox_AppDens_units.setToolTip(
            _tr("Units of the gravity grid (1 mGal = 10 µm/s² = 10 gu)")
        )
        row(self.checkBox_AppDens, _tr("Grid units"), self.comboBox_AppDens_units,
            indent=False)

        self.lineEdit_AppDens_depth = self._short_edit(
            "0", 60,
            _tr("Depth from the sensor to the top of the layer (m).\n"
                "0 for ground gravity; the terrain clearance for airborne gravity.")
        )
        self.lineEdit_AppDens_thickness = self._short_edit(
            "5000", 60,
            _tr("Layer thickness (m); must be greater than 0. Thin layers exaggerate the\n"
                "density contrasts needed to explain long-wavelength anomalies.")
        )
        row(_tr("Depth to top (m)"), self.lineEdit_AppDens_depth,
            _tr("Thickness (m)"), self.lineEdit_AppDens_thickness)

        self.lineEdit_AppDens_background = self._short_edit(
            "2.67", 50, _tr("Background density (g/cc) added to the density contrast")
        )
        self.lineEdit_AppDens_cut = self._short_edit("", 70, cut_tip)
        self.lineEdit_AppDens_cut.setPlaceholderText(_tr("4 x cell"))
        row(_tr("Background (g/cc)"), self.lineEdit_AppDens_background,
            _tr("High-cut (m)"), self.lineEdit_AppDens_cut)

        # at most one calculation ticked: ticking one unticks the other (both may
        # be unticked, so arriving on this tab with Preview on calculates nothing)
        self.checkBox_AppSus.toggled.connect(
            lambda on: on and self.checkBox_AppDens.setChecked(False)
        )
        self.checkBox_AppDens.toggled.connect(
            lambda on: on and self.checkBox_AppSus.setChecked(False)
        )
        return gb

    # ------------------------------------------------------------------
    # Group: Apparent Plots (Henkel plot, or histogram of one grid)
    # ------------------------------------------------------------------
    def _group_apparent_henkel(self):
        gb = _group_box(_tr("Apparent Henkel Plot / Histogram"))
        g = QGridLayout(gb)
        g.setSpacing(4)

        lbl_sus = QLabel(_tr("App. Susceptibility"))
        lbl_sus.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.mMapLayerComboBox_Henkel_sus = QgsMapLayerComboBox()
        self.mMapLayerComboBox_Henkel_sus.setToolTip(
            _tr("Apparent susceptibility grid (SI). Leave blank, with a density grid\n"
                "chosen, for density histograms.")
        )
        self.checkBox_Henkel_log = QCheckBox(_tr("Log"))
        self.checkBox_Henkel_log.setChecked(True)
        self.checkBox_Henkel_log.setToolTip(
            _tr("Plot apparent susceptibility on a log axis. The grid has no absolute\n"
                "level, so if it has values <= 0 they are all shifted to plot above 0\n"
                "(the axis label gives the shift; the median, mean and SD shown are the\n"
                "real values). Untick for a linear axis, which shows the values as they are.")
        )
        lbl_dens = QLabel(_tr("App. Density"))
        lbl_dens.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.mMapLayerComboBox_Henkel_dens = QgsMapLayerComboBox()
        self.mMapLayerComboBox_Henkel_dens.setToolTip(
            _tr("Apparent density grid (g/cc). Leave blank, with a susceptibility grid\n"
                "chosen, for susceptibility histograms.")
        )

        self.pushButton_Henkel = self._plot_button(_tr("Plot Apparent"))
        self.pushButton_Henkel.setToolTip(
            _tr("Heat map of apparent density (linear x axis) against apparent susceptibility\n"
                "(log y axis), counting grid cells per bin on a log colour scale.\n"
                "Each cell of the coarser grid (usually gravity) is paired with the nearest\n"
                "cell of the finer grid, reprojecting if the CRSs differ; cells where either\n"
                "grid has no data are left out. Susceptibility is on a log axis if Log is\n"
                "ticked. Axes span the 5-95 percentiles, to keep FFT edge effects\n"
                "from squashing the plot.\n"
                "With only one grid chosen: a histogram of it instead (linear bins for\n"
                "density; log or linear bins for susceptibility, as set by Log).")
        )
        # Per-category plots of the same two grids, clipped to polygons
        lbl_poly = QLabel(_tr("Polygons"))
        lbl_poly.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.mMapLayerComboBox_Petro_polygons = QgsMapLayerComboBox()
        self.mMapLayerComboBox_Petro_polygons.setToolTip(
            _tr("Polygon layer, e.g. a geology map. If some polygons are selected, only\n"
                "those are used.")
        )
        lbl_cat = QLabel(_tr("Category field"))
        lbl_cat.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.mFieldComboBox_Petro_polyCat = QgsFieldComboBox()
        self.mFieldComboBox_Petro_polyCat.setToolTip(
            _tr("Field holding the category (e.g. lithology) of each polygon")
        )
        self.pushButton_Henkel_categories = self._plot_button(_tr("Plot per Category"))
        self.pushButton_Henkel_categories.setToolTip(
            _tr("A grid of Henkel heat maps (or histograms, with only one grid chosen),\n"
                "one per category, using the grids above\n"
                "clipped to the polygons of that category. Categories\n"
                "with no cells where both grids have data are left out. All panels\n"
                "share their axes and colour scale; each shows the fraction of its own\n"
                "category's cells per bin, so small and large categories compare fairly.\n"
                "With only one grid chosen: a histogram of it per category instead.")
        )
        divider = QFrame()
        divider.setFrameShape(QFrame.Shape.HLine)
        divider.setFrameShadow(QFrame.Shadow.Sunken)

        g.addWidget(lbl_sus,                               0, 0)
        g.addWidget(self.mMapLayerComboBox_Henkel_sus,     0, 1)
        g.addWidget(self.checkBox_Henkel_log,              0, 2)
        g.addWidget(lbl_dens,                              1, 0)
        g.addWidget(self.mMapLayerComboBox_Henkel_dens,    1, 1)
        g.addWidget(self.pushButton_Henkel,                2, 0, 1, 3, Qt.AlignmentFlag.AlignLeft)
        g.addWidget(divider,                               3, 0, 1, 3)
        g.addWidget(lbl_poly,                              4, 0)
        g.addWidget(self.mMapLayerComboBox_Petro_polygons, 4, 1)
        g.addWidget(lbl_cat,                               5, 0)
        g.addWidget(self.mFieldComboBox_Petro_polyCat,     5, 1)
        self.checkBox_Henkel_position = QCheckBox(_tr("Colour by position"))
        self.checkBox_Henkel_position.setToolTip(
            _tr("For Henkel plots per category: colour each bin by where it is on the plot,\n"
                "red to green along the density axis and red to blue up the susceptibility\n"
                "axis (low/low red, dense green, magnetic blue, both cyan), with the\n"
                "fraction of the category's cells per bin shown by opacity instead of a\n"
                "colour scale.")
        )
        self.checkBox_Henkel_group, self.comboBox_Henkel_groups = self._group_controls("cells")
        category_row = QHBoxLayout()
        category_row.setSpacing(10)
        category_row.addWidget(self.pushButton_Henkel_categories)
        category_row.addWidget(self.checkBox_Henkel_position)
        category_row.addWidget(self.checkBox_Henkel_group)
        category_row.addWidget(self.comboBox_Henkel_groups)
        category_row.addStretch()
        g.addLayout(category_row,                          6, 0, 1, 3)
        g.setColumnStretch(1, 1)
        return gb

    # ------------------------------------------------------------------
    # Group: Measured Petrophysics
    # ------------------------------------------------------------------
    def _group_measured_petro(self):
        gb = _group_box(_tr("Measured Petrophysics"))
        g = QGridLayout(gb)
        g.setSpacing(4)
        field_tip = _tr(
            "Field plotted on the {axis} axis, and named on it: numeric, or text holding\n"
            "numbers (values that aren't numbers are skipped). Leave blank, with the\n"
            "{other} field chosen, for histograms of that field."
        )
        scale_tip = _tr(
            "Multiplier applied to the field's values, e.g. 0.001 for density in kg/m3\n"
            "to g/cc, or 0.00001 for susceptibility in x10^-5 SI to SI"
        )
        log_tip = _tr(
            "Log scale for the {axis} axis (and log bins in histograms). If any values\n"
            "are <= 0, all are shifted to plot above 0 (the axis label gives the shift;\n"
            "the median, mean and SD shown are the real values)."
        )

        def label(text):
            lbl = QLabel(text)
            lbl.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
            return lbl

        self.mMapLayerComboBox_Petro_points = QgsMapLayerComboBox()
        self.mMapLayerComboBox_Petro_points.setToolTip(
            _tr("Point layer of samples with measured properties, e.g. density and\n"
                "susceptibility. If some points are selected, only those are used.")
        )
        self.mFieldComboBox_Petro_x = QgsFieldComboBox()
        self.mFieldComboBox_Petro_x.setToolTip(field_tip.format(axis="x", other="Y"))
        self.lineEdit_Petro_x_scale = self._short_edit("1", 55, scale_tip)
        self.checkBox_Petro_x_log = QCheckBox(_tr("Log"))
        self.checkBox_Petro_x_log.setToolTip(log_tip.format(axis="x"))
        self.mFieldComboBox_Petro_y = QgsFieldComboBox()
        self.mFieldComboBox_Petro_y.setToolTip(field_tip.format(axis="y", other="X"))
        self.lineEdit_Petro_y_scale = self._short_edit("1", 55, scale_tip)
        self.checkBox_Petro_y_log = QCheckBox(_tr("Log"))
        self.checkBox_Petro_y_log.setChecked(True)  # Henkel plot: log susceptibility
        self.checkBox_Petro_y_log.setToolTip(log_tip.format(axis="y"))
        self.mFieldComboBox_Petro_cat = QgsFieldComboBox()
        self.mFieldComboBox_Petro_cat.setToolTip(
            _tr("Optional: field holding a category (e.g. lithology). With Points, each\n"
                "category gets its own symbol and a legend; with only one of the X and Y\n"
                "fields, a histogram per category.")
        )

        self.pushButton_Henkel_points = self._plot_button(_tr("Plot Samples"))
        self.pushButton_Henkel_points.setToolTip(
            _tr("The Y field against the X field for every sample (a Henkel plot with\n"
                "density as X and susceptibility as Y, log). The axes are named after\n"
                "the fields.\n"
                "With only one field chosen: a histogram of it instead, one per category\n"
                "if a category field is chosen.")
        )
        self.radioButton_Petro_points = QRadioButton(_tr("Points"))
        self.radioButton_Petro_points.setChecked(True)
        self.radioButton_Petro_points.setToolTip(
            _tr("Plot every sample, with a colour and marker per category if one is\n"
                "chosen: 8 colours x 8 markers give up to 64 categories, assigned to the\n"
                "categories with the most samples (beyond 64, the rest are grouped as\n"
                "Other).")
        )
        self.radioButton_Petro_heat = QRadioButton(_tr("Heat map"))
        self.radioButton_Petro_heat.setToolTip(
            _tr("Samples per bin on a log colour scale, for large datasets (ignores category)")
        )
        group = QButtonGroup(self)
        group.addButton(self.radioButton_Petro_points)
        group.addButton(self.radioButton_Petro_heat)
        self.buttonGroup_Petro_style = group

        g.addWidget(label(_tr("Points")),                0, 0)
        g.addWidget(self.mMapLayerComboBox_Petro_points, 0, 1, 1, 4)
        g.addWidget(label(_tr("X field")),               1, 0)
        g.addWidget(self.mFieldComboBox_Petro_x,         1, 1)
        g.addWidget(label(_tr("x")),                     1, 2)
        g.addWidget(self.lineEdit_Petro_x_scale,         1, 3)
        g.addWidget(self.checkBox_Petro_x_log,           1, 4)
        g.addWidget(label(_tr("Y field")),               2, 0)
        g.addWidget(self.mFieldComboBox_Petro_y,         2, 1)
        g.addWidget(label(_tr("x")),                     2, 2)
        g.addWidget(self.lineEdit_Petro_y_scale,         2, 3)
        g.addWidget(self.checkBox_Petro_y_log,           2, 4)
        g.addWidget(label(_tr("Category field")),        3, 0)
        g.addWidget(self.mFieldComboBox_Petro_cat,       3, 1)

        self.checkBox_Petro_group, self.comboBox_Petro_groups = self._group_controls("samples")
        style_row = QHBoxLayout()
        style_row.setSpacing(6)
        style_row.addWidget(self.pushButton_Henkel_points)
        style_row.addSpacing(10)
        style_row.addWidget(self.radioButton_Petro_points)
        style_row.addWidget(self.radioButton_Petro_heat)
        style_row.addSpacing(10)
        style_row.addWidget(self.checkBox_Petro_group)
        style_row.addWidget(self.comboBox_Petro_groups)
        style_row.addStretch()
        g.addLayout(style_row, 4, 0, 1, 5)
        g.setColumnStretch(1, 1)
        return gb

    # ------------------------------------------------------------------
    # Group: Save Plots
    # ------------------------------------------------------------------
    def _group_save_plots(self):
        gb = _group_box(_tr("Save Plots"))
        h = QHBoxLayout(gb)
        h.setSpacing(4)
        self.checkBox_plot_png = QCheckBox("PNG")
        self.checkBox_plot_pdf = QCheckBox("PDF")
        for box in (self.checkBox_plot_png, self.checkBox_plot_pdf):
            box.setToolTip(_tr("Also save each plot in this format"))
        lbl = QLabel(_tr("Folder"))
        lbl.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.lineEdit_plot_folder = QLineEdit()
        self.lineEdit_plot_folder.setPlaceholderText(_tr("beside the input layer"))
        self.lineEdit_plot_folder.setToolTip(
            _tr("Folder for saved plots. Leave blank to save them beside the input layer.\n"
                "Plots can also be saved from the plot window's toolbar.")
        )
        self.pushButton_plot_folder = QPushButton("...")
        self.pushButton_plot_folder.setFixedWidth(30)
        h.addWidget(self.checkBox_plot_png)
        h.addWidget(self.checkBox_plot_pdf)
        h.addWidget(lbl)
        h.addWidget(self.lineEdit_plot_folder, 1)
        h.addWidget(self.pushButton_plot_folder)
        return gb

    # ------------------------------------------------------------------
    # TAB 5 – Utils
    # ------------------------------------------------------------------
    def _tab_utils(self):
        tab = QWidget()
        tab.setObjectName("Utils")
        tab.setStyleSheet("#Utils { " + TAB_BG + " }")

        outer = QVBoxLayout(tab)
        outer.setContentsMargins(6, 6, 6, 6)
        outer.setSpacing(4)

        # ── Fixed top: Select Grid ───────────────────────────────────
        top_row = QWidget()
        tl = QHBoxLayout(top_row)
        tl.setContentsMargins(0, 0, 0, 0)
        self.label_56 = QLabel(_tr("Select Grid"))
        self.label_56.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.mMapLayerComboBox_selectGrid_Conv_2 = QgsMapLayerComboBox()
        tl.addWidget(self.label_56)
        tl.addWidget(self.mMapLayerComboBox_selectGrid_Conv_2, 1)
        outer.addWidget(top_row)

        # ── Fixed: Apply Processing + live preview controls ─────────
        self.pushButton_3_applyProcessing_Conv_3 = QPushButton(_tr("Apply Processing"))
        self.pushButton_3_applyProcessing_Conv_3.setStyleSheet("font-weight: bold;")
        outer.addWidget(
            self._apply_preview_bar(
                self.pushButton_3_applyProcessing_Conv_3, suffix="_utils"
            )
        )

        # ── Scrollable middle ────────────────────────────────────────
        sc = QWidget()
        sl = QVBoxLayout(sc)
        sl.setContentsMargins(2, 2, 2, 2)
        sl.setSpacing(6)

        sl.addWidget(self._group_metadata())
        sl.addWidget(self._group_nan_threshold())
        sl.addWidget(self._group_clip_polygon())
        clip_row = QHBoxLayout()
        clip_row.setSpacing(6)
        clip_row.addWidget(self._group_clip_to_window(), 1)
        clip_row.addWidget(self._group_clip_all_layers(), 1)
        sl.addLayout(clip_row)
        sl.addWidget(self._group_normalise())
        sl.addWidget(self._group_lut_convert())
        sl.addStretch()

        outer.addWidget(self._scroll_wrap(sc), 1)
        outer.addWidget(self._grid_info_bar())
        return tab

    # ------------------------------------------------------------------
    # Group: SGTool provenance metadata reader
    # ------------------------------------------------------------------
    def _group_metadata(self):
        gb = _group_box(_tr("SGTool Metadata"))
        g = QGridLayout(gb)
        g.setSpacing(4)

        self.pushButton_read_metadata = QPushButton(
            _tr("Read metadata of selected grid")
        )
        self.pushButton_read_metadata.setToolTip(
            _tr(
                "Show how the selected grid was made: when, from which source "
                "file(s), and with which operation and parameters, back through "
                "every earlier SGTool step.\n"
                "This provenance is stored inside GeoTIFFs saved by SGTool.\n"
                "Also shows the history of the vector layer selected in the layer "
                "panel when it was made by GeoSubSampler (stored in <file>.sgt.xml)."
            )
        )
        self.pushButton_save_metadata_xml = QPushButton(_tr("Save as XML"))
        self.pushButton_save_metadata_xml.setToolTip(
            _tr(
                "Save the selected grid's SGTool metadata as an XML file "
                "called <grid file>.sgt.xml in the same folder as the grid "
                "(replacing any existing file of that name)"
            )
        )
        self.pushButton_replay_history = QPushButton(
            _tr("Apply the same steps to another grid...")
        )
        self.pushButton_replay_history.setToolTip(
            _tr(
                "Repeat the processing steps in the selected grid's history on "
                "another grid, each on the result of the one before.\n"
                "Magnetic reductions (RTP, RTE, differential RTP) get a new "
                "inclination and declination from the IGRF model for the new grid."
            )
        )
        g.addWidget(self.pushButton_read_metadata, 0, 0)
        g.addWidget(self.pushButton_save_metadata_xml, 0, 1)
        g.addWidget(self.pushButton_replay_history, 0, 2)  # right of Save as XML
        g.setColumnStretch(3, 1)
        return gb

    # ------------------------------------------------------------------
    # Group: Threshold to NaN
    # ------------------------------------------------------------------
    def _group_nan_threshold(self):
        gb = _group_box(_tr("Threshold to NaN"))
        g = QGridLayout(gb)
        g.setSpacing(4)

        self.checkBox_NaN = QCheckBox()
        self.radioButton_NaN_Above = QRadioButton(_tr("Above"))
        self.radioButton_NaN_Above.setChecked(True)
        self.radioButton_NaN_Below = QRadioButton(_tr("Below"))
        self.radioButton_NaN_Both = QRadioButton(_tr("Between"))

        self.label_70 = QLabel(_tr("Above"))
        self.label_70.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.doubleSpinBox_NaN_Above = QDoubleSpinBox()
        self.doubleSpinBox_NaN_Above.setDecimals(8)
        self.doubleSpinBox_NaN_Above.setMinimum(-1e30)
        self.doubleSpinBox_NaN_Above.setMaximum(1e30)
        self.doubleSpinBox_NaN_Above.setValue(1.0)

        self.label_71 = QLabel(_tr("Below"))
        self.label_71.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.doubleSpinBox_NaN_Below = QDoubleSpinBox()
        self.doubleSpinBox_NaN_Below.setDecimals(8)
        self.doubleSpinBox_NaN_Below.setMinimum(-1e30)
        self.doubleSpinBox_NaN_Below.setMaximum(1e30)
        self.doubleSpinBox_NaN_Below.setValue(-1.0)

        g.addWidget(self.checkBox_NaN,         0, 0)
        g.addWidget(self.radioButton_NaN_Above, 0, 1)
        g.addWidget(self.radioButton_NaN_Below, 0, 2)
        g.addWidget(self.radioButton_NaN_Both,  0, 3)
        g.addWidget(self.label_70,              1, 0)
        g.addWidget(self.doubleSpinBox_NaN_Above, 1, 1, 1, 2)
        g.addWidget(self.label_71,              2, 0)
        g.addWidget(self.doubleSpinBox_NaN_Below, 2, 1, 1, 2)

        g.setColumnStretch(4, 1)
        return gb

    # ------------------------------------------------------------------
    # Group: Create Clipping Polygon
    # ------------------------------------------------------------------
    def _group_clip_polygon(self):
        gb = _group_box(_tr("Create Clipping Polygon"))
        g = QGridLayout(gb)
        g.setSpacing(4)
        self.checkBox_polygons = QCheckBox(_tr("Create polygon based on grid"))
        g.addWidget(self.checkBox_polygons, 0, 0)
        g.setColumnStretch(1, 1)
        return gb

    # ------------------------------------------------------------------
    # Group: Clip Current Layer
    # ------------------------------------------------------------------
    def _group_clip_to_window(self):
        gb = _group_box(_tr("Clip Current Layer"))
        g = QGridLayout(gb)
        g.setSpacing(4)
        self.label_clip_layer_polygon = QLabel(_tr("Clip polygon"))
        self.label_clip_layer_polygon.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.mMapLayerComboBox_clip_layer_polygon = QgsMapLayerComboBox()
        self.mMapLayerComboBox_clip_layer_polygon.setToolTip(
            _tr("Polygon layer to clip the selected grid to. If some of its "
                "polygons are selected, only those are used.\n"
                "Current map window (the default) clips to the area the map shows.")
        )
        self.pushButton_clip_to_window = QPushButton(_tr("Clip Layer"))
        self.pushButton_clip_to_window.setStyleSheet("font-weight: bold;")
        self.pushButton_clip_to_window.setToolTip(
            _tr("Clip the selected grid to the polygon, or to the area currently shown "
                "in the map window.\n"
                "The result is saved beside the original as <name>_clip.tif (or _clip_01, "
                "_clip_02 ... if that name is already used) and loaded into the project.")
        )
        g.addWidget(self.label_clip_layer_polygon, 0, 0)
        g.addWidget(self.mMapLayerComboBox_clip_layer_polygon, 0, 1)
        g.addWidget(self.pushButton_clip_to_window, 1, 1)
        g.setColumnStretch(1, 1)
        g.setRowStretch(2, 1)
        return gb

    # ------------------------------------------------------------------
    # Group: Clip all Layers in Project
    # ------------------------------------------------------------------
    def _group_clip_all_layers(self):
        gb = _group_box(_tr("Clip all Layers in Project"))
        g = QGridLayout(gb)
        g.setSpacing(4)
        self.label_clip_polygon = QLabel(_tr("Clip polygon"))
        self.label_clip_polygon.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.mMapLayerComboBox_clip_polygon = QgsMapLayerComboBox()
        self.mMapLayerComboBox_clip_polygon.setToolTip(
            _tr("Polygon layer to clip every layer of the project to. If some of its "
                "polygons are selected, only those are used.\n"
                "Current map window (the default) clips to the area the map shows.")
        )
        self.pushButton_clip_all_layers = QPushButton(_tr("Clip all Layers"))
        self.pushButton_clip_all_layers.setStyleSheet("font-weight: bold;")
        self.pushButton_clip_all_layers.setToolTip(
            _tr("Choose a folder, then clip every layer of the project to the polygon.\n"
                "Each clipped layer is saved there as <name>_clip (GeoPackage or GeoTIFF) "
                "with a .qml file holding its style, and a copy of the project "
                "(.qgz) with the same groups and order, using the clipped layers, is saved "
                "beside them.\n"
                "If the project has not been saved yet, it is first saved as a temporary "
                "project, and that is the one clipped.")
        )
        g.addWidget(self.label_clip_polygon, 0, 0)
        g.addWidget(self.mMapLayerComboBox_clip_polygon, 0, 1)
        g.addWidget(self.pushButton_clip_all_layers, 1, 1)
        g.setColumnStretch(1, 1)
        return gb

    # ------------------------------------------------------------------
    # Group: Normalise Grids
    # ------------------------------------------------------------------
    def _group_normalise(self):
        gb = _group_box(_tr("Normalise Grids"))
        self.groupBox_10 = gb
        g = QGridLayout(gb)
        g.setSpacing(4)

        self.label_66 = QLabel(_tr("Input Directory"))
        self.label_66.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.lineEdit_loadPointsPath_normalise_in = QLineEdit()
        self.pushButton_select_normalise_in = QPushButton("...")
        self.pushButton_select_normalise_in.setFixedWidth(30)
        self.radioButton_normalise_1st = QRadioButton(_tr("1st order fit"))
        self.radioButton_normalise_1st.setChecked(True)

        self.label_72 = QLabel(_tr("Output Directory"))
        self.label_72.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.lineEdit_loadPointsPath_normalise_out = QLineEdit()
        self.pushButton_select_normalise_out = QPushButton("...")
        self.pushButton_select_normalise_out.setFixedWidth(30)
        self.radioButton_normalise_2nd = QRadioButton(_tr("2nd order fit"))

        self.pushButton_normalise = QPushButton(_tr("Normalise Grids"))
        self.pushButton_normalise.setStyleSheet("font-weight: bold;")

        g.addWidget(self.label_66,                           0, 0)
        g.addWidget(self.lineEdit_loadPointsPath_normalise_in, 0, 1)
        g.addWidget(self.pushButton_select_normalise_in,     0, 2)
        g.addWidget(self.radioButton_normalise_1st,          0, 3)

        g.addWidget(self.label_72,                            1, 0)
        g.addWidget(self.lineEdit_loadPointsPath_normalise_out, 1, 1)
        g.addWidget(self.pushButton_select_normalise_out,    1, 2)
        g.addWidget(self.radioButton_normalise_2nd,          1, 3)

        g.addWidget(self.pushButton_normalise,               2, 1, 1, 2)

        g.setColumnStretch(1, 1)
        return gb

    # ------------------------------------------------------------------
    # Group: Convert LUT to Grayscale
    # ------------------------------------------------------------------
    def _group_lut_convert(self):
        gb = _group_box(_tr("Convert LUT to Grayscale"))
        gb.setObjectName("groupBox_7")
        self.groupBox_7 = gb
        g = QGridLayout(gb)
        g.setSpacing(4)

        # RGB grid selector
        self.label_42 = QLabel(_tr("Select RGB Grid"))
        self.label_42.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.lineEdit_2_loadGridPath_2 = QLineEdit()
        self.pushButton_2_selectGrid_RGB = QPushButton("...")
        self.pushButton_2_selectGrid_RGB.setFixedWidth(30)

        g.addWidget(self.label_42,                0, 0)
        g.addWidget(self.lineEdit_2_loadGridPath_2, 0, 1)
        g.addWidget(self.pushButton_2_selectGrid_RGB, 0, 2)

        # CSS colour list
        self.label_43 = QLabel(_tr("CSS Colour List\nor\nRGB triplets"))
        self.label_43.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.textEdit_2_colour_list = QTextEdit()
        self.textEdit_2_colour_list.setPlaceholderText(
            _tr("comma separated list of CSS colour names or comma separated RGB triplets"))
        self.textEdit_2_colour_list.setFixedHeight(70)

        self.pushButton_pick_rgb = QPushButton("Pick RGB")
        self.pushButton_pick_rgb.setToolTip(
            _tr("Pick RGB from map: click button then click a point on the loaded RGB raster\nClick points equally spaced from low to high values"))

        g.addWidget(self.label_43,               1, 0)
        g.addWidget(self.textEdit_2_colour_list, 1, 1)
        g.addWidget(self.pushButton_pick_rgb,    1, 2)

        # Example line
        self.lineEdit = QLineEdit(
            "e.g.  teal, lemonchiffon,red  or 45,133,186,251,248,183,215,26,29")
        g.addWidget(self.lineEdit,               2, 1, 1, 2)

        # CSS colours button
        self.pushButton_CSSS_Colours = QPushButton(
            _tr("Full list of CSS Colour Names"))
        g.addWidget(self.pushButton_CSSS_Colours, 3, 1, 1, 2)

        # Min / Max
        self.label_46 = QLabel(_tr("Min"))
        self.label_46.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.mQgsDoubleSpinBox_LUT_min = QgsDoubleSpinBox()
        self.mQgsDoubleSpinBox_LUT_min.setMinimum(-1e20)
        self.mQgsDoubleSpinBox_LUT_min.setMaximum(1e20)
        self.mQgsDoubleSpinBox_LUT_min.setSingleStep(100)

        self.label_50 = QLabel(_tr("Max"))
        self.label_50.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.mQgsDoubleSpinBox_LUT_max = QgsDoubleSpinBox()
        self.mQgsDoubleSpinBox_LUT_max.setMinimum(-1e20)
        self.mQgsDoubleSpinBox_LUT_max.setMaximum(1e20)
        self.mQgsDoubleSpinBox_LUT_max.setSingleStep(100)
        self.mQgsDoubleSpinBox_LUT_max.setValue(1000)

        g.addWidget(self.label_46,                   4, 0)
        g.addWidget(self.mQgsDoubleSpinBox_LUT_min,  4, 1)
        g.addWidget(self.label_50,                   5, 0)
        g.addWidget(self.mQgsDoubleSpinBox_LUT_max,  5, 1)

        # Convert button
        self.pushButton_3_applyProcessing_Conv_2 = QPushButton(_tr("Convert Grid"))
        self.pushButton_3_applyProcessing_Conv_2.setStyleSheet("font-weight: bold;")
        g.addWidget(self.pushButton_3_applyProcessing_Conv_2, 6, 1, 1, 2)

        g.setColumnStretch(1, 1)
        return gb

    # ------------------------------------------------------------------
    # TAB 6 – Help
    # ------------------------------------------------------------------
    def _tab_help(self):
        tab = QWidget()
        tab.setObjectName("Help")
        tab.setStyleSheet("#Help { " + TAB_BG + " }")

        outer = QVBoxLayout(tab)
        outer.setContentsMargins(6, 6, 6, 6)

        # how results are saved when a grid of the same name already exists
        self.checkBox_replace_layers = QCheckBox(_tr("Replace existing layer"))
        self.checkBox_replace_layers.setChecked(True)
        self.checkBox_replace_layers.setToolTip(_tr(
            "Ticked: running the same filter again on the same grid overwrites the\n"
            "earlier result (its layer and file).\n"
            "Unticked: each run is kept as a new layer and file, numbered\n"
            "<name>_1, <name>_2 ..."))
        outer.addWidget(self.checkBox_replace_layers)

        self.textBrowser = QTextBrowser()
        self.textBrowser.setOpenExternalLinks(True)
        # the same point size reads much smaller on macOS
        self.textBrowser.setHtml(self._help_html(12 if IS_MACOS else 8))
        outer.addWidget(self.textBrowser)
        return tab

    @staticmethod
    def _help_html(font_pt=8):
        return """<!DOCTYPE HTML PUBLIC "-//W3C//DTD HTML 4.0//EN">
<html><body style="font-family:'MS Shell Dlg 2'; font-size:""" + str(font_pt) + """pt;">
<p><b>Simple Potential Field Calcs to assist WAXI/Agate Structural Geophysics Course</b></p>
<p><a href="https://waxi4.org">https://waxi4.org</a> &nbsp;
   <a href="https://agate-project.org">https://agate-project.org</a></p>
<p><b>Example magnetic grid from OMRG Mauritania:</b></p>
<p><a href="http://tectonique.net/sgtools_data/ogrm_usgs_mag_tmi.tif">grid</a></p>
<p><b>Noddy Imports:</b></p>
<p>Existing Noddy mag and grav files can be found at the Atlas of Structural Geophysics:
<a href="https://tectonique.net/asg/">https://tectonique.net/asg/</a></p>
<p>New Noddy models can be calculated using the Windows version at
<a href="https://tectonique.net/noddy/OpenNoddy_installer.exe">https://tectonique.net/noddy/OpenNoddy_installer.exe</a>
or a python wrapper at <a href="https://github.com/cgre-aachen/pynoddy">https://github.com/cgre-aachen/pynoddy</a></p>
<p><b>Code Repository</b></p>
<p>This plugin is available directly within QGIS using the Plugin Manager,</p>
<p>however the latest version will always be at this GitHub site:</p>
<p><a href="https://github.com/swaxi/SGTool"><b>https://github.com/swaxi/SGTool</b></a></p>
<p><b>Documentation</b></p>
<p><a href="https://tectonique.net/sgtools_data/Structural%20Geophysics%20Tools.pdf"><b>Help File</b></a></p>
<p>Help File reflects latest changes on GitHub. If a feature is not available in the version
you are using, go to Code Repository for latest version</p>
<p><b>Code development</b></p>
<p>- Calcs Claude, ChatGPT and Mark Jessell</p>
<p>- Plugin construction - Mark Jessell using QGIS Plugin Builder Plugin
<a href="https://g-sherman.github.io/Qgis-Plugin-Builder/">https://g-sherman.github.io/Qgis-Plugin-Builder/</a></p>
<p>- IGRF calculation - using pyIGRF
<a href="https://github.com/ciaranbe/pyIGRF">https://github.com/ciaranbe/pyIGRF</a></p>
<p>- GRD Loader &amp; Radially averaged power spectrum Fatiando a Terra
<a href="https://www.fatiando.org/">https://www.fatiando.org/</a></p>
<p>- Example geophysics data above courtesy of Mauritania Govt.
<a href="https://anarpam.mr/en/">https://anarpam.mr/en/</a></p>
<p>- Worming of grids uses Frank Horowitz's bsdwormer
<a href="https://bitbucket.org/fghorow/bsdwormer/">https://bitbucket.org/fghorow/bsdwormer/</a></p>
<p>- Multilevel B-Spline (MBA) Gridding — native Python translation of SAGA's grid_spline algorithm (no external plugin required)</p>
<p>- Differential (Variable) RTP — G.R.J. Cooper & D.R. Cowan (2005) Taylor-series method</p>
<p>- Low-latitude RTP — M. Hao et al. (2018) Taylor series iterative method</p>
<p>- Variable continuation — Cordell &amp; Grauch (1985) Taylor series; Pilkington &amp; Urquhart (1990)</p>
<p>- NSTD — G.R.J. Cooper &amp; D.R. Cowan (2008); NAV-Edge — H.L. Zhang, D. Ravat, Y.R. Marangoni &amp; X.Y. Hu (2014)</p>
<p>- Example radiometric data in the documentation courtesy of BUMIGEB (Burkina Faso)</p>
<p>- MRVBF/MRRTF (Multiresolution Valley Bottom/Ridge Top Flatness) — J.C. Gallant & T.I. Dowling (2003)</p>
<p>- Euler Deconvolution uses Felipe F. Melo and Valéria C.F. Barbosa's Reliable Euler method https://github.com/ffigura/Euler-deconvolution-python</p>
</body></html>"""
