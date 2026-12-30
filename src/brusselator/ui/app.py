"""Three-stage PySide6 lab."""

from __future__ import annotations

import io
import logging
import os
import sys
import threading

os.environ.setdefault("QT_API", "PySide6")

import numpy as np
from matplotlib import color_sequences, rcParams
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
from matplotlib.colors import to_hex
from matplotlib.figure import Figure
from matplotlib.mathtext import math_to_image
from matplotlib.patches import Patch
from PySide6.QtCore import QObject, Qt, QThread, QTimer, Signal, Slot
from PySide6.QtGui import QPixmap
from PySide6.QtWidgets import (
    QApplication,
    QCheckBox,
    QDoubleSpinBox,
    QFileDialog,
    QFormLayout,
    QGridLayout,
    QGroupBox,
    QHBoxLayout,
    QLabel,
    QMainWindow,
    QMessageBox,
    QPushButton,
    QScrollArea,
    QSizePolicy,
    QSpinBox,
    QSplitter,
    QStackedWidget,
    QVBoxLayout,
    QWidget,
)

from brusselator.io import SnapshotError, load_snapshot, save_snapshot
from brusselator.model import Diagnosis, ParameterError, diagnose, stability_map
from brusselator.parameters import Parameters, apply_zero_source_rules
from brusselator.simulation import GridSimulation, StepError
from brusselator.trajectory import Trajectory

OKABE_ITO = tuple(color_sequences["okabe_ito"])
COLOR_BLACK = to_hex(OKABE_ITO[0])
COLOR_GREEN = to_hex(OKABE_ITO[3])
COLOR_BLUE = to_hex(OKABE_ITO[5])
COLOR_VERMILLION = to_hex(OKABE_ITO[6])
MAP_COLORS = {
    "temporal_spatial": OKABE_ITO[6],
    "temporal": OKABE_ITO[5],
    "spatial": OKABE_ITO[1],
    "stable": OKABE_ITO[3],
    "invalid": OKABE_ITO[0],
}
MAP_LEGEND = (
    ("temporal_spatial", "Temporal and spatial instability"),
    ("temporal", "Temporal instability"),
    ("spatial", "Spatial instability"),
    ("stable", "Stable"),
)
MAP_SAMPLES = 200
MAP_A_MAX = 4.0
MAP_B_MAX = 10.0
MAP_KIND_CODE = {
    "stable": 0,
    "spatial": 1,
    "temporal": 2,
    "temporal_spatial": 3,
    "invalid": 0,
}
MAP_FILL_COLORS = (
    MAP_COLORS["stable"],
    MAP_COLORS["spatial"],
    MAP_COLORS["temporal"],
    MAP_COLORS["temporal_spatial"],
)
FIELD_INTERPOLATION = "bilinear"
FIELD_CMAP = "viridis"
MATH_COLOR = "#1f2933"
MATH_TEXT_STYLE = "font-family: 'STIX Two Text', 'Times New Roman', serif; font-size: 13px;"
rcParams["mathtext.fontset"] = "stix"
LOGGER = logging.getLogger("brusselator.ui")

LAB_STYLE = """
QMainWindow, QWidget {
    background: #f4f4f4;
    color: #222222;
    font-size: 13px;
}
QLabel#stageTitle {
    font-size: 18px;
    font-weight: 600;
}
QLabel#stageHint, QLabel#muted {
    color: #5c5c5c;
}
QPushButton#stageChip {
    padding: 4px 10px;
    border-radius: 10px;
    background: #e6e6e6;
    color: #444444;
    border: none;
}
QPushButton#stageChip[active="true"] {
    background: #0072B2;
    color: #ffffff;
    font-weight: 600;
}
QGroupBox {
    background: #ffffff;
    border: 1px solid #d0d0d0;
    border-radius: 8px;
    margin-top: 12px;
    padding: 10px 8px 8px 8px;
    font-weight: 600;
}
QGroupBox::title {
    subcontrol-origin: margin;
    left: 10px;
    padding: 0 4px;
}
QGroupBox#mathSection {
    font-family: "STIX Two Text", "Times New Roman", serif;
}
QDoubleSpinBox, QSpinBox {
    background: #ffffff;
    border: 1px solid #c8c8c8;
    border-radius: 4px;
    padding: 2px 6px;
    min-height: 22px;
}
QPushButton {
    background: #ffffff;
    border: 1px solid #c8c8c8;
    border-radius: 6px;
    padding: 6px 12px;
    min-height: 24px;
}
QPushButton:hover {
    background: #eeeeee;
}
QPushButton#primaryButton {
    background: #0072B2;
    color: #ffffff;
    border: 1px solid #0072B2;
    font-weight: 600;
}
QPushButton#primaryButton:hover {
    background: #005a8c;
}
QCheckBox {
    spacing: 8px;
}
QSplitter::handle {
    background: #e0e0e0;
}
"""


class MplCanvas(FigureCanvasQTAgg):
    def __init__(self, width: float = 5.0, height: float = 4.0) -> None:
        self.figure = Figure(figsize=(width, height), layout="constrained", facecolor="#ffffff")
        super().__init__(self.figure)
        self.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Expanding)
        self.setMinimumSize(280, 240)


def _math_panel() -> QWidget:
    host = QWidget()
    layout = QVBoxLayout(host)
    layout.setContentsMargins(0, 0, 0, 0)
    layout.setSpacing(2)
    return host


def _math_pixmap(expression: str) -> QPixmap:
    buffer = io.BytesIO()
    math_to_image(f"${expression}$", buffer, dpi=130, format="png", color=MATH_COLOR)
    pixmap = QPixmap()
    pixmap.loadFromData(buffer.getvalue(), "PNG")
    return pixmap


def _set_math(panel: QWidget, expressions: list[str]) -> None:
    layout = panel.layout()
    while layout.count():
        item = layout.takeAt(0)
        widget = item.widget()
        if widget is not None:
            widget.setParent(None)
            widget.deleteLater()
    for expression in expressions:
        label = QLabel()
        if "\\" in expression:
            label.setPixmap(_math_pixmap(expression))
        else:
            label.setText(expression)
            label.setWordWrap(True)
            label.setStyleSheet(MATH_TEXT_STYLE)
        layout.addWidget(label)


class GridWorker(QObject):
    stepped = Signal()
    failed = Signal(str)
    finished = Signal()

    def __init__(self) -> None:
        super().__init__()
        self.simulation: GridSimulation | None = None
        self._running = False

    @Slot()
    def start_loop(self) -> None:
        simulation = self.simulation
        LOGGER.info(
            "worker loop start thread=%s sim=%s iteration=%s running_flag=%s",
            threading.get_ident(),
            id(simulation) if simulation is not None else None,
            None if simulation is None else simulation.iteration,
            self._running,
        )
        self._running = True
        steps = 0
        while self._running and self.simulation is not None and self.simulation.stop_reason is None:
            try:
                self.simulation.step()
                self.simulation.maybe_stop()
            except (StepError, ParameterError) as exc:
                LOGGER.exception("worker step failed")
                self.failed.emit(str(exc))
                break
            steps += 1
            if steps == 1 or steps % 25 == 0:
                LOGGER.debug(
                    "worker stepped count=%s iteration=%s time=%.4f",
                    steps,
                    self.simulation.iteration,
                    self.simulation.time,
                )
            self.stepped.emit()
            QThread.msleep(10)
        LOGGER.info(
            "worker loop end thread=%s steps=%s running_flag=%s iteration=%s stop=%s",
            threading.get_ident(),
            steps,
            self._running,
            None if self.simulation is None else self.simulation.iteration,
            None if self.simulation is None else self.simulation.stop_reason,
        )
        self.finished.emit()

    def stop_loop(self) -> None:
        LOGGER.info(
            "worker stop requested thread=%s running_flag=%s iteration=%s",
            threading.get_ident(),
            self._running,
            None if self.simulation is None else self.simulation.iteration,
        )
        self._running = False


def _stage_header(title: str, hint: str) -> QWidget:
    host = QWidget()
    layout = QVBoxLayout(host)
    layout.setContentsMargins(0, 0, 0, 0)
    layout.setSpacing(2)
    title_label = QLabel(title)
    title_label.setObjectName("stageTitle")
    hint_label = QLabel(hint)
    hint_label.setObjectName("stageHint")
    hint_label.setWordWrap(True)
    layout.addWidget(title_label)
    layout.addWidget(hint_label)
    return host


class ParameterPage(QWidget):
    def __init__(self) -> None:
        super().__init__()
        self.parameters = Parameters()
        self._map_axes = None
        self._map_contour = None
        self._map_marker = None
        self._map_key: tuple[object, ...] | None = None
        self._map_a_max = MAP_A_MAX
        self._map_b_max = MAP_B_MAX
        layout = QVBoxLayout(self)
        layout.addWidget(
            _stage_header(
                "Parameters",
                "Set the feeds, rates, and setup. Click the A-B map to place the current point.",
            )
        )
        splitter = QSplitter(Qt.Orientation.Horizontal)
        splitter.addWidget(self._build_controls())
        splitter.addWidget(self._build_map_and_diagnosis())
        splitter.setStretchFactor(0, 0)
        splitter.setStretchFactor(1, 1)
        layout.addWidget(splitter, 1)
        self._refresh_timer = QTimer(self)
        self._refresh_timer.setSingleShot(True)
        self._refresh_timer.timeout.connect(self.refresh)
        self.refresh()

    def _build_controls(self) -> QWidget:
        host = QWidget()
        column = QVBoxLayout(host)
        column.setContentsMargins(0, 0, 8, 0)
        self.fields: dict[str, QDoubleSpinBox] = {}
        groups = (
            ("Feeds", (("A", self.parameters.A), ("B", self.parameters.B))),
            (
                "Rates",
                (
                    ("k1", self.parameters.k1),
                    ("k2", self.parameters.k2),
                    ("k3", self.parameters.k3),
                    ("k4", self.parameters.k4),
                ),
            ),
            ("Diffusion", (("Dx", self.parameters.Dx), ("Dy", self.parameters.Dy))),
        )
        for title, rows in groups:
            box = QGroupBox(title)
            form = QFormLayout(box)
            for name, value in rows:
                spin = QDoubleSpinBox()
                spin.setRange(0.0, 100.0)
                spin.setDecimals(3)
                spin.setSingleStep(0.1)
                spin.setValue(value)
                spin.valueChanged.connect(self._schedule_refresh)
                self.fields[name] = spin
                form.addRow(name, spin)
            column.addWidget(box)
        setup = QGroupBox("Setup")
        setup_column = QVBoxLayout(setup)
        setup_form = QFormLayout()
        self.seed = QSpinBox()
        self.seed.setRange(0, 1_000_000)
        self.seed.setValue(self.parameters.seed)
        self.seed.valueChanged.connect(self._schedule_refresh)
        setup_form.addRow("Seed", self.seed)
        setup_column.addLayout(setup_form)
        self.flags = {
            "kinetics": QCheckBox("Kinetics"),
            "diffusion": QCheckBox("Diffusion"),
            "torus": QCheckBox("Torus"),
            "initialize": QCheckBox("Initialize grid"),
            "average_display": QCheckBox("Average display"),
            "high_res": QCheckBox("High resolution (50×50)"),
        }
        for name, box in self.flags.items():
            box.setChecked(bool(getattr(self.parameters, name)))
            box.toggled.connect(self._schedule_refresh)
            setup_column.addWidget(box)
        column.addWidget(setup)
        self.reset_button = QPushButton("Reset defaults")
        self.reset_button.clicked.connect(self.reset_defaults)
        column.addWidget(self.reset_button)
        column.addStretch(1)
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QScrollArea.Shape.NoFrame)
        scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        scroll.setWidget(host)
        scroll.setMinimumWidth(340)
        scroll.setMaximumWidth(440)
        return scroll

    def _build_map_and_diagnosis(self) -> QWidget:
        host = QWidget()
        column = QVBoxLayout(host)
        self.canvas = MplCanvas(5.6, 4.4)
        self.canvas.mpl_connect("button_press_event", self._map_click)
        column.addWidget(self.canvas, 1)
        diagnosis = QGridLayout()
        diagnosis.setContentsMargins(0, 4, 0, 0)
        diagnosis.setHorizontalSpacing(8)
        diagnosis.setVerticalSpacing(8)
        reactions = QGroupBox("Reactions && formulas")
        reactions.setObjectName("mathSection")
        reactions_layout = QVBoxLayout(reactions)
        self.reactions_panel = _math_panel()
        reactions_layout.addWidget(self.reactions_panel)
        steady = QGroupBox("Steady state")
        steady.setObjectName("mathSection")
        steady_layout = QVBoxLayout(steady)
        self.steady_panel = _math_panel()
        steady_layout.addWidget(self.steady_panel)
        jacobian_box = QGroupBox("Jacobian")
        jacobian_box.setObjectName("mathSection")
        jacobian_layout = QVBoxLayout(jacobian_box)
        self.jacobian_panel = _math_panel()
        jacobian_layout.addWidget(self.jacobian_panel)
        stability = QGroupBox("Stability")
        stability.setObjectName("mathSection")
        stability_layout = QVBoxLayout(stability)
        self.stability_panel = _math_panel()
        stability_layout.addWidget(self.stability_panel)
        self.reactions_math: tuple[str, ...] = ()
        self.steady_math: tuple[str, ...] = ()
        self.jacobian_math: tuple[str, ...] = ()
        self.stability_math: tuple[str, ...] = ()
        diagnosis.addWidget(reactions, 0, 0)
        diagnosis.addWidget(steady, 0, 1)
        diagnosis.addWidget(jacobian_box, 1, 0)
        diagnosis.addWidget(stability, 1, 1)
        column.addLayout(diagnosis)
        return host

    def current_parameters(self) -> Parameters:
        values = {name: box.value() for name, box in self.fields.items()}
        flags = {name: box.isChecked() for name, box in self.flags.items()}
        parameters = Parameters(**values, **flags, seed=int(self.seed.value()))
        return apply_zero_source_rules(parameters)

    def reset_defaults(self) -> None:
        defaults = Parameters()
        widgets: list[QWidget] = [*self.fields.values(), self.seed, *self.flags.values()]
        for widget in widgets:
            widget.blockSignals(True)
        for name, box in self.fields.items():
            box.setValue(float(getattr(defaults, name)))
        self.seed.setValue(defaults.seed)
        for name, box in self.flags.items():
            box.setChecked(bool(getattr(defaults, name)))
        for widget in widgets:
            widget.blockSignals(False)
        self._map_a_max = MAP_A_MAX
        self._map_b_max = MAP_B_MAX
        self._map_key = None
        self.refresh()

    def _schedule_refresh(self) -> None:
        self._refresh_timer.start(60)

    def refresh(self) -> None:
        parameters = self.current_parameters()
        self.parameters = parameters
        try:
            diagnosis = diagnose(parameters)
            self._show_diagnosis(parameters, diagnosis)
        except ParameterError as exc:
            self.reactions_math = (str(exc),)
            self.steady_math = ()
            self.jacobian_math = ()
            self.stability_math = ()
            _set_math(self.reactions_panel, [str(exc)])
            _set_math(self.steady_panel, [])
            _set_math(self.jacobian_panel, [])
            _set_math(self.stability_panel, [])
            return
        self._draw_map(parameters)

    def _show_diagnosis(self, parameters: Parameters, diagnosis: Diagnosis) -> None:
        if not parameters.kinetics:
            self.reactions_math = ("No reaction occurring.",)
            self.steady_math = ("Diffusion only; no kinetic steady state.",)
            self.jacobian_math = ("Unavailable while kinetics is off.",)
            self.stability_math = (diagnosis.regime,)
            _set_math(self.reactions_panel, list(self.reactions_math))
            _set_math(self.steady_panel, list(self.steady_math))
            _set_math(self.jacobian_panel, list(self.jacobian_math))
            _set_math(self.stability_panel, list(self.stability_math))
            return
        self.reactions_math = (
            rf"A \rightarrow X \qquad k_1 = {parameters.k1:g}",
            rf"X + B \rightarrow Y + W \qquad k_2 = {parameters.k2:g}",
            rf"2X + Y \rightarrow 3X \qquad k_3 = {parameters.k3:g}",
            rf"X \rightarrow W \qquad k_4 = {parameters.k4:g}",
            r"\dfrac{\mathrm{d}X}{\mathrm{d}t} = k_1 A - k_2 B X + k_3 X^{2} Y - k_4 X",
            r"\dfrac{\mathrm{d}Y}{\mathrm{d}t} = k_2 B X - k_3 X^{2} Y",
        )
        self.steady_math = (
            rf"X_{{\mathrm{{ss}}}} = {diagnosis.xss:.6g}",
            rf"Y_{{\mathrm{{ss}}}} = {diagnosis.yss:.6g}",
        )
        self.jacobian_math = (
            rf"a_{{xx}} = {diagnosis.axx:.6g} \qquad a_{{xy}} = {diagnosis.axy:.6g}",
            rf"a_{{yx}} = {diagnosis.ayx:.6g} \qquad a_{{yy}} = {diagnosis.ayy:.6g}",
            rf"\mathrm{{tr}} = {diagnosis.trace:.6g} \qquad \det = {diagnosis.determinant:.6g}",
        )
        stability = [diagnosis.regime]
        if diagnosis.critical_b_temporal is not None:
            stability.append(rf"B_{{\mathrm{{c}}}}^{{\mathrm{{temp}}}} = {diagnosis.critical_b_temporal:.6g}")
        if diagnosis.critical_b_spatial is not None:
            stability.append(rf"B_{{\mathrm{{c}}}}^{{\mathrm{{spat}}}} = {diagnosis.critical_b_spatial:.6g}")
        if diagnosis.critical_wavelength is not None:
            stability.append(rf"\lambda_{{\mathrm{{c}}}} = {diagnosis.critical_wavelength:.6g}")
        self.stability_math = tuple(stability)
        _set_math(self.reactions_panel, list(self.reactions_math))
        _set_math(self.steady_panel, list(self.steady_math))
        _set_math(self.jacobian_panel, list(self.jacobian_math))
        _set_math(self.stability_panel, list(self.stability_math))

    def _draw_map(self, parameters: Parameters) -> None:
        if self._map_axes is None:
            self._map_axes = self.canvas.figure.add_subplot(111)
        axes = self._map_axes
        if parameters.A <= 0 or parameters.B <= 0 or not parameters.kinetics:
            axes.clear()
            self._map_contour = None
            self._map_marker = None
            axes.set_title("A-B map unavailable")
            self._map_key = None
            self.canvas.draw_idle()
            return
        expanded = False
        if parameters.A > self._map_a_max:
            self._map_a_max = parameters.A * 1.25
            expanded = True
        if parameters.B > self._map_b_max:
            self._map_b_max = parameters.B * 1.25
            expanded = True
        map_key = (
            parameters.k1,
            parameters.k2,
            parameters.k3,
            parameters.k4,
            parameters.Dx,
            parameters.Dy,
            parameters.diffusion,
            self._map_a_max,
            self._map_b_max,
        )
        if self._map_contour is not None and self._map_key == map_key and not expanded:
            self._map_marker.set_offsets([[parameters.A, parameters.B]])
            self.canvas.draw_idle()
            return
        a_values, b_values, cells = stability_map(
            parameters,
            samples=MAP_SAMPLES,
            a_max=self._map_a_max,
            b_max=self._map_b_max,
        )
        regimes = np.pad(
            np.array(
                [[MAP_KIND_CODE[kind] for kind in line] for line in cells],
                dtype=float,
            ),
            1,
            mode="edge",
        )
        a_edges = np.concatenate(([0.0], a_values, [self._map_a_max]))
        b_edges = np.concatenate(([0.0], b_values, [self._map_b_max]))
        mesh_a, mesh_b = np.meshgrid(a_edges, b_edges)
        if self._map_contour is not None:
            self._map_contour.remove()
            self._map_contour = None
        if self._map_marker is None:
            axes.clear()
            axes.set_xlabel("A")
            axes.set_ylabel("B")
            axes.set_title("A-B stability map")
            handles = [
                Patch(facecolor=MAP_COLORS[key], edgecolor="none", label=label)
                for key, label in MAP_LEGEND
            ]
            axes.legend(handles=handles, loc="upper right", fontsize=8, framealpha=0.92)
        self._map_contour = axes.contourf(
            mesh_a,
            mesh_b,
            regimes,
            levels=[-0.5, 0.5, 1.5, 2.5, 3.5],
            colors=MAP_FILL_COLORS,
            antialiased=True,
        )
        if self._map_marker is None:
            self._map_marker = axes.scatter(
                [parameters.A],
                [parameters.B],
                s=70,
                facecolors="none",
                edgecolors=COLOR_BLACK,
                linewidths=1.8,
                zorder=3,
            )
        else:
            self._map_marker.set_offsets([[parameters.A, parameters.B]])
        axes.set_xlim(0.0, self._map_a_max)
        axes.set_ylim(0.0, self._map_b_max)
        self._map_key = map_key
        self.canvas.draw_idle()

    def _map_click(self, event) -> None:
        if event.xdata is None or event.ydata is None:
            return
        self.fields["A"].setValue(max(0.0, float(event.xdata)))
        self.fields["B"].setValue(max(0.0, float(event.ydata)))


class TrajectoryPage(QWidget):
    def __init__(self) -> None:
        super().__init__()
        self.trajectory: Trajectory | None = None
        self._axes = None
        self._path = None
        layout = QVBoxLayout(self)
        layout.addWidget(
            _stage_header(
                "Homogeneous trajectory",
                "Watch the well-mixed orbit. Click the plane or use Restart to begin from a new point.",
            )
        )
        self.status = QLabel("Trajectory")
        self.canvas = MplCanvas(7.2, 5.2)
        self.canvas.mpl_connect("button_press_event", self._click)
        buttons = QHBoxLayout()
        self.restart_button = QPushButton("Restart")
        self.restart_button.clicked.connect(self.restart)
        buttons.addWidget(self.restart_button)
        buttons.addStretch(1)
        layout.addWidget(self.status)
        layout.addWidget(self.canvas, 1)
        layout.addLayout(buttons)
        self.timer = QTimer(self)
        self.timer.timeout.connect(self._tick)

    def start(self, parameters: Parameters) -> None:
        self.trajectory = Trajectory.create(parameters)
        self.status.setText("Homogeneous trajectory running.")
        self._draw()
        self.timer.start(20)

    def restart(self) -> None:
        if self.trajectory is None:
            return
        self.start(self.trajectory.parameters)

    def _tick(self) -> None:
        if self.trajectory is None:
            return
        for _ in range(8):
            if self.trajectory.stop_reason:
                break
            self.trajectory.step()
        self._draw()
        if self.trajectory.stop_reason:
            self.timer.stop()
            reason = self.trajectory.stop_reason
            label = "Four periods completed" if reason == "4per" else reason
            self.status.setText(f"Trajectory stopped: {label}")

    def _draw(self) -> None:
        if self.trajectory is None:
            return
        if self._axes is None:
            self._axes = self.canvas.figure.add_subplot(111)
            (self._path,) = self._axes.plot([], [], color=COLOR_BLUE, linewidth=1.6)
            self._xss_line = self._axes.axvline(
                self.trajectory.xss, color=COLOR_GREEN, linewidth=0.9
            )
            self._yss_line = self._axes.axhline(
                self.trajectory.yss, color=COLOR_VERMILLION, linewidth=0.9
            )
            self._axes.set_xlabel("X")
            self._axes.set_ylabel("Y")
        self._path.set_data(self.trajectory.xs, self.trajectory.ys)
        self._xss_line.set_xdata([self.trajectory.xss, self.trajectory.xss])
        self._yss_line.set_ydata([self.trajectory.yss, self.trajectory.yss])
        self._axes.relim()
        self._axes.autoscale_view()
        self._axes.set_title(
            f"t={self.trajectory.time:.3f}   period={self.trajectory.period:.4f}   "
            f"n={self.trajectory.iteration}"
        )
        self.canvas.draw_idle()

    def _click(self, event) -> None:
        if self.trajectory is None or event.xdata is None or event.ydata is None:
            return
        parameters = self.trajectory.parameters
        self.trajectory = Trajectory.create(parameters, float(event.xdata), float(event.ydata))
        self.status.setText("Homogeneous trajectory restarted from the clicked point.")
        self.timer.start(20)


class MainPage(QWidget):
    def __init__(self) -> None:
        super().__init__()
        self.simulation: GridSimulation | None = None
        self.thread: QThread | None = None
        self.worker: GridWorker | None = None
        self._period = 0.0
        self._axes_x = None
        self._axes_y = None
        self._axes_trace = None
        self._image_x = None
        self._image_y = None
        self._colorbar_x = None
        self._colorbar_y = None
        self._trace_x = None
        self._trace_y = None
        layout = QVBoxLayout(self)
        layout.addWidget(
            _stage_header(
                "Spatial grid",
                "X and Y fields share a smoothed display. Click a cell to inspect it. Restart begins a fresh grid.",
            )
        )
        self.status = QLabel("Grid")
        plots = QSplitter(Qt.Orientation.Vertical)
        self.canvas = MplCanvas(8.4, 5.6)
        self.canvas.mpl_connect("button_press_event", self._click)
        self.trace_canvas = MplCanvas(8.4, 2.2)
        plots.addWidget(self.canvas)
        plots.addWidget(self.trace_canvas)
        plots.setStretchFactor(0, 3)
        plots.setStretchFactor(1, 1)
        buttons = QHBoxLayout()
        self.pause_button = QPushButton("Pause")
        self.step_button = QPushButton("Step")
        self.restart_button = QPushButton("Restart")
        self.save_button = QPushButton("Save")
        self.load_button = QPushButton("Load")
        self.pause_button.clicked.connect(self.toggle_pause)
        self.step_button.clicked.connect(self.single_step)
        self.restart_button.clicked.connect(self.restart)
        self.save_button.clicked.connect(self.save)
        self.load_button.clicked.connect(self.load)
        for button in (
            self.pause_button,
            self.step_button,
            self.restart_button,
            self.save_button,
            self.load_button,
        ):
            buttons.addWidget(button)
        self.info = QLabel("Click a cell to inspect it.")
        self.info.setObjectName("muted")
        layout.addWidget(self.status)
        layout.addWidget(plots, 1)
        layout.addLayout(buttons)
        layout.addWidget(self.info)
        self._paused = True
        self._pending_resume = False
        self._draw_timer = QTimer(self)
        self._draw_timer.setSingleShot(True)
        self._draw_timer.timeout.connect(self._draw)

    def start(self, parameters: Parameters, trajectory: Trajectory | None) -> None:
        self._period = trajectory.period if trajectory is not None else 0.0
        self._begin_simulation(parameters, run=True)

    def restart(self) -> None:
        if self.simulation is None:
            return
        LOGGER.info(
            "grid restart requested iteration=%s time=%.4f %s",
            self.simulation.iteration,
            self.simulation.time,
            self._worker_state(),
        )
        self._begin_simulation(self.simulation.parameters, run=True)
        self.info.setText("Grid restarted. Click a cell to inspect it.")

    def _worker_state(self) -> str:
        thread_running = None if self.thread is None else self.thread.isRunning()
        worker_flag = None if self.worker is None else self.worker._running
        iteration = None if self.simulation is None else self.simulation.iteration
        return (
            f"paused={self._paused} pending_resume={self._pending_resume} "
            f"thread_running={thread_running} worker_flag={worker_flag} "
            f"iteration={iteration} ui_thread={threading.get_ident()}"
        )

    def _begin_simulation(self, parameters: Parameters, run: bool) -> None:
        LOGGER.info("begin simulation run=%s %s", run, self._worker_state())
        self._draw_timer.stop()
        self._pending_resume = False
        self.stop_worker()
        self.simulation = GridSimulation.create(parameters)
        self.simulation.maybe_stop(self._period)
        self._paused = not run
        self.pause_button.setText("Pause" if run else "Resume")
        if run:
            self._start_worker()
        self._draw()
        LOGGER.info("begin simulation ready %s", self._worker_state())

    def _start_worker(self) -> None:
        if self.thread is not None or self.worker is not None:
            LOGGER.warning("start worker while previous worker still referenced %s", self._worker_state())
        self.thread = QThread(self)
        self.worker = GridWorker()
        self.worker.simulation = self.simulation
        self.worker.moveToThread(self.thread)
        self.thread.started.connect(self.worker.start_loop)
        self.worker.stepped.connect(self._schedule_draw)
        self.worker.failed.connect(self._fail)
        self.worker.finished.connect(self._worker_finished)
        LOGGER.info("start worker sim=%s %s", id(self.simulation), self._worker_state())
        self.thread.start()

    def _worker_busy(self) -> bool:
        return self.thread is not None and self.thread.isRunning()

    def stop_worker(self, wait: bool = True) -> None:
        LOGGER.info("stop worker wait=%s %s", wait, self._worker_state())
        if self.worker is not None:
            self.worker.stop_loop()
        elif self.thread is not None:
            LOGGER.warning("stop worker found a thread without a worker %s", self._worker_state())
        if self.thread is None:
            LOGGER.info("stop worker had no thread %s", self._worker_state())
            return
        if not wait:
            LOGGER.info("stop worker left thread running until finished %s", self._worker_state())
            return
        self.thread.quit()
        stopped = self.thread.wait(5000)
        LOGGER.info(
            "stop worker join stopped=%s thread_running=%s iteration=%s",
            stopped,
            self.thread.isRunning(),
            None if self.simulation is None else self.simulation.iteration,
        )
        if not stopped:
            LOGGER.error("stop worker timed out after 5000 ms %s", self._worker_state())
        self.thread = None
        self.worker = None

    def _worker_finished(self) -> None:
        sender = self.sender()
        LOGGER.info(
            "worker finished sender_is_current=%s %s",
            sender is self.worker,
            self._worker_state(),
        )
        if sender is None or self.worker is None or sender is not self.worker:
            LOGGER.warning("ignored finished signal from a stale worker")
            return
        thread = self.thread
        self.thread = None
        self.worker = None
        if thread is not None:
            thread.quit()
            stopped = thread.wait(1000)
            LOGGER.info("worker finished join stopped=%s", stopped)
        if self._pending_resume and self.simulation is not None and self.simulation.stop_reason is None:
            self._pending_resume = False
            self._paused = False
            self.pause_button.setText("Pause")
            self._start_worker()
            return
        self._pending_resume = False
        self._draw()

    def toggle_pause(self) -> None:
        if self.simulation is None:
            return
        LOGGER.info("pause toggle %s", self._worker_state())
        if self._paused:
            self._paused = False
            self.pause_button.setText("Pause")
            if self._worker_busy():
                self._pending_resume = True
                LOGGER.info("resume deferred until worker finishes %s", self._worker_state())
                return
            self._start_worker()
        else:
            self._paused = True
            self._pending_resume = False
            self.pause_button.setText("Resume")
            self._draw_timer.stop()
            self.stop_worker(wait=False)
        LOGGER.info("pause toggle done %s", self._worker_state())

    def _schedule_draw(self) -> None:
        if not self._draw_timer.isActive():
            self._draw_timer.start(50)

    def single_step(self) -> None:
        if self.simulation is None:
            return
        LOGGER.info("single step requested %s", self._worker_state())
        self.stop_worker()
        self._paused = True
        self.pause_button.setText("Resume")
        before = self.simulation.iteration
        try:
            self.simulation.step()
            self.simulation.maybe_stop()
        except (StepError, ParameterError) as exc:
            self._fail(str(exc))
            return
        LOGGER.info(
            "single step done before=%s after=%s %s",
            before,
            self.simulation.iteration,
            self._worker_state(),
        )
        self._draw()

    def save(self) -> None:
        if self.simulation is None:
            return
        path, _ = QFileDialog.getSaveFileName(self, "Save snapshot", "snapshot.json", "JSON (*.json)")
        if path:
            save_snapshot(path, self.simulation)

    def load(self) -> None:
        path, _ = QFileDialog.getOpenFileName(self, "Load snapshot", "", "JSON (*.json)")
        if not path:
            return
        try:
            self.stop_worker()
            self.simulation = load_snapshot(path)
            self._paused = True
            self.pause_button.setText("Resume")
            self._draw()
        except SnapshotError as exc:
            QMessageBox.warning(self, "Load failed", str(exc))

    def _fail(self, message: str) -> None:
        self.stop_worker()
        self._paused = True
        self.pause_button.setText("Resume")
        self.status.setText(message)

    def _ensure_artists(self, size: int) -> None:
        if self._axes_x is not None:
            return
        grid = self.canvas.figure.add_gridspec(1, 2)
        self._axes_x = self.canvas.figure.add_subplot(grid[0, 0])
        self._axes_y = self.canvas.figure.add_subplot(grid[0, 1])
        empty = np.zeros((size, size))
        self._image_x = self._axes_x.imshow(
            empty.T,
            origin="lower",
            cmap=FIELD_CMAP,
            interpolation=FIELD_INTERPOLATION,
            vmin=0.0,
            vmax=1.0,
        )
        self._image_y = self._axes_y.imshow(
            empty.T,
            origin="lower",
            cmap=FIELD_CMAP,
            interpolation=FIELD_INTERPOLATION,
            vmin=0.0,
            vmax=1.0,
        )
        self._colorbar_x = self.canvas.figure.colorbar(self._image_x, ax=self._axes_x, fraction=0.046)
        self._colorbar_y = self.canvas.figure.colorbar(self._image_y, ax=self._axes_y, fraction=0.046)
        self._axes_x.set_title("X")
        self._axes_y.set_title("Y")
        self._axes_x.set_xlabel("i")
        self._axes_y.set_xlabel("i")
        self._axes_x.set_ylabel("j")
        self._axes_trace = self.trace_canvas.figure.add_subplot(111)
        (self._trace_x,) = self._axes_trace.plot([], [], color=COLOR_BLUE, label="X")
        (self._trace_y,) = self._axes_trace.plot([], [], color=COLOR_VERMILLION, label="Y")
        self._axes_trace.set_xlabel("t")
        self._axes_trace.set_ylabel("probe")
        self._axes_trace.legend(loc="upper right", fontsize=8)
        self._axes_trace.set_title("Probe versus time")

    def _draw(self) -> None:
        if self.simulation is None:
            return
        sim = self.simulation
        with sim.lock:
            x_view = sim.x.copy()
            y_view = sim.y.copy()
            time = sim.time
            dt = sim.dt
            iteration = sim.iteration
            fastest = sim.fastest_step
            stop_reason = sim.stop_reason
            history = list(sim.history)
        size = x_view.shape[0]
        self._ensure_artists(size)
        x_max = max(float(np.max(x_view)), 1e-6)
        y_max = max(float(np.max(y_view)), 1e-6)
        extent = [-0.5, size - 0.5, -0.5, size - 0.5]
        self._image_x.set_data(x_view.T)
        self._image_y.set_data(y_view.T)
        self._image_x.set_extent(extent)
        self._image_y.set_extent(extent)
        self._image_x.set_clim(0.0, x_max)
        self._image_y.set_clim(0.0, y_max)
        self._axes_x.set_xlim(extent[0], extent[1])
        self._axes_x.set_ylim(extent[2], extent[3])
        self._axes_y.set_xlim(extent[0], extent[1])
        self._axes_y.set_ylim(extent[2], extent[3])
        self._colorbar_x.update_normal(self._image_x)
        self._colorbar_y.update_normal(self._image_y)
        times = [row["t"] for row in history]
        self._trace_x.set_data(times, [row["x"] for row in history])
        self._trace_y.set_data(times, [row["y"] for row in history])
        self._axes_trace.relim()
        self._axes_trace.autoscale_view()
        self.canvas.draw_idle()
        self.trace_canvas.draw_idle()
        stats_x = float(np.min(x_view)), float(np.max(x_view)), float(np.mean(x_view))
        stats_y = float(np.min(y_view)), float(np.max(y_view)), float(np.mean(y_view))
        self.status.setText(
            f"t={time:.4f}   dt={dt:.3e}   n={iteration}   fastest={fastest or '-'}   "
            f"X[{stats_x[0]:.3f}, {stats_x[1]:.3f}]   Y[{stats_y[0]:.3f}, {stats_y[1]:.3f}]   "
            f"stop={stop_reason or '-'}"
        )

    def _click(self, event) -> None:
        if self.simulation is None or event.inaxes not in {self._axes_x, self._axes_y}:
            return
        if event.xdata is None or event.ydata is None:
            return
        i = round(event.xdata)
        j = round(event.ydata)
        size = self.simulation.x.shape[0]
        if 0 <= i < size and 0 <= j < size:
            self.info.setText(
                f"i={i}  j={j}   X={self.simulation.x[i, j]:.4f}   "
                f"Y={self.simulation.y[i, j]:.4f}   t={self.simulation.time:.4f}   "
                f"dt={self.simulation.dt:.3e}"
            )

    def resume(self) -> None:
        if self.simulation is None or self.simulation.stop_reason is not None:
            return
        self._paused = False
        self.pause_button.setText("Pause")
        if not self._worker_busy():
            self._start_worker()


class LabWindow(QMainWindow):
    def __init__(self) -> None:
        super().__init__()
        self.setWindowTitle("Brusselator lab")
        root = QWidget()
        layout = QVBoxLayout(root)
        layout.setContentsMargins(12, 10, 12, 12)
        self.stage_buttons = {
            "parameters": QPushButton("Parameters"),
            "trajectory": QPushButton("Trajectory"),
            "grid": QPushButton("Grid"),
        }
        chips = QHBoxLayout()
        for name, button in self.stage_buttons.items():
            button.setObjectName("stageChip")
            button.clicked.connect(lambda _checked=False, stage=name: self._go_to(stage))
            chips.addWidget(button)
        chips.addStretch(1)
        layout.addLayout(chips)
        self.stack = QStackedWidget()
        self.parameter_page = ParameterPage()
        self.trajectory_page = TrajectoryPage()
        self.main_page = MainPage()
        self.stack.addWidget(self.parameter_page)
        self.stack.addWidget(self.trajectory_page)
        self.stack.addWidget(self.main_page)
        layout.addWidget(self.stack, 1)
        self.setCentralWidget(root)
        self.resize(1280, 840)
        self._parameters: Parameters | None = None
        self._set_stage("parameters")

    def _set_stage(self, name: str) -> None:
        for key, button in self.stage_buttons.items():
            button.setProperty("active", "true" if key == name else "false")
            button.style().unpolish(button)
            button.style().polish(button)

    def _validated_parameters(self) -> Parameters | None:
        parameters = self.parameter_page.current_parameters()
        try:
            diagnose(parameters)
        except ParameterError as exc:
            QMessageBox.warning(self, "Invalid parameters", str(exc))
            return None
        return parameters

    def _go_to(self, stage: str) -> None:
        if stage == "parameters":
            self._show_parameters()
            return
        parameters = self._validated_parameters()
        if parameters is None:
            return
        if stage == "trajectory":
            self._show_trajectory(parameters)
            return
        self._show_grid(parameters)

    def _show_parameters(self) -> None:
        self.main_page.stop_worker()
        self.main_page._paused = True
        self.main_page.pause_button.setText("Resume")
        self.trajectory_page.timer.stop()
        self.stack.setCurrentWidget(self.parameter_page)
        self._set_stage("parameters")

    def _show_trajectory(self, parameters: Parameters) -> None:
        if not parameters.kinetics:
            QMessageBox.information(
                self,
                "Trajectory unavailable",
                "Kinetics is off, so there is no homogeneous trajectory.",
            )
            return
        same_run = (
            self._parameters == parameters and self.trajectory_page.trajectory is not None
        )
        self._parameters = parameters
        self.main_page.stop_worker()
        self.main_page._paused = True
        self.main_page.pause_button.setText("Resume")
        if not same_run:
            self.trajectory_page.start(parameters)
        elif self.trajectory_page.trajectory is not None and not self.trajectory_page.trajectory.stop_reason:
            self.trajectory_page.timer.start(20)
        self.stack.setCurrentWidget(self.trajectory_page)
        self._set_stage("trajectory")

    def _show_grid(self, parameters: Parameters) -> None:
        trajectory = None
        if (
            self.trajectory_page.trajectory is not None
            and self.trajectory_page.trajectory.parameters == parameters
        ):
            trajectory = self.trajectory_page.trajectory
        same_run = (
            self._parameters == parameters
            and self.main_page.simulation is not None
            and self.main_page.simulation.parameters == parameters
        )
        self._parameters = parameters
        self.trajectory_page.timer.stop()
        if same_run:
            self.main_page.resume()
        else:
            self.main_page.start(parameters, trajectory)
        self.stack.setCurrentWidget(self.main_page)
        self._set_stage("grid")

    def closeEvent(self, event) -> None:
        self.main_page.stop_worker()
        super().closeEvent(event)


def configure_logging() -> None:
    level_name = os.environ.get("BRUSSELATOR_LOG", "INFO").upper()
    level = getattr(logging, level_name, logging.INFO)
    logging.basicConfig(
        level=level,
        format="%(asctime)s %(levelname)s %(threadName)s %(name)s: %(message)s",
    )
    LOGGER.setLevel(level)
    logging.getLogger("matplotlib").setLevel(logging.WARNING)


def run() -> int:
    configure_logging()
    LOGGER.info("starting Brusselator lab")
    app = QApplication.instance() or QApplication(sys.argv)
    app.setStyle("Fusion")
    app.setStyleSheet(LAB_STYLE)
    window = LabWindow()
    window.show()
    return app.exec()
