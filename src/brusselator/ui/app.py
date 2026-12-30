"""Three-stage PySide6 lab."""

from __future__ import annotations

import os
import sys

os.environ.setdefault("QT_API", "PySide6")

import numpy as np
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
from matplotlib.figure import Figure
from PySide6.QtCore import QObject, QThread, QTimer, Signal, Slot
from PySide6.QtWidgets import (
    QApplication,
    QCheckBox,
    QDoubleSpinBox,
    QFileDialog,
    QFormLayout,
    QHBoxLayout,
    QLabel,
    QMainWindow,
    QMessageBox,
    QPushButton,
    QSpinBox,
    QStackedWidget,
    QVBoxLayout,
    QWidget,
)

from brusselator.io import SnapshotError, load_snapshot, save_snapshot
from brusselator.model import ParameterError, diagnose, stability_map
from brusselator.parameters import Parameters, apply_zero_source_rules
from brusselator.simulation import GridSimulation, StepError
from brusselator.trajectory import Trajectory

MAP_COLORS = {
    "temporal_spatial": (0.6, 0.0, 0.6),
    "temporal": (0.45, 0.45, 0.45),
    "spatial": (0.7, 0.7, 0.0),
    "stable": (0.0, 0.0, 0.6),
    "invalid": (0.0, 0.0, 0.0),
}


class MplCanvas(FigureCanvasQTAgg):
    def __init__(self, width: float = 5.0, height: float = 4.0) -> None:
        self.figure = Figure(figsize=(width, height), layout="tight")
        super().__init__(self.figure)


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
        self._running = True
        while self._running and self.simulation is not None and self.simulation.stop_reason is None:
            try:
                self.simulation.step()
                self.simulation.maybe_stop()
            except (StepError, ParameterError) as exc:
                self.failed.emit(str(exc))
                break
            self.stepped.emit()
            QThread.msleep(10)
        self.finished.emit()

    def stop_loop(self) -> None:
        self._running = False


class ParameterPage(QWidget):
    accepted = Signal(object)

    def __init__(self) -> None:
        super().__init__()
        self.parameters = Parameters()
        layout = QHBoxLayout(self)
        form_host = QWidget()
        form = QFormLayout(form_host)
        self.fields: dict[str, QDoubleSpinBox] = {}
        for name, value in (
            ("A", self.parameters.A),
            ("B", self.parameters.B),
            ("k1", self.parameters.k1),
            ("k2", self.parameters.k2),
            ("k3", self.parameters.k3),
            ("k4", self.parameters.k4),
            ("Dx", self.parameters.Dx),
            ("Dy", self.parameters.Dy),
        ):
            box = QDoubleSpinBox()
            box.setRange(0.0, 100.0)
            box.setDecimals(3)
            box.setValue(value)
            box.valueChanged.connect(self.refresh)
            self.fields[name] = box
            form.addRow(name, box)
        self.seed = QSpinBox()
        self.seed.setRange(0, 1_000_000)
        self.seed.setValue(self.parameters.seed)
        self.seed.valueChanged.connect(self.refresh)
        form.addRow("seed", self.seed)
        self.flags = {
            "kinetics": QCheckBox("kinetics"),
            "diffusion": QCheckBox("diffusion"),
            "torus": QCheckBox("torus"),
            "initialize": QCheckBox("initialize"),
            "average_display": QCheckBox("average display"),
            "high_res": QCheckBox("high resolution"),
        }
        for name, box in self.flags.items():
            box.setChecked(bool(getattr(self.parameters, name)))
            box.toggled.connect(self.refresh)
            form.addRow(box)
        self.accept_button = QPushButton("Accept")
        self.accept_button.clicked.connect(self._accept)
        form.addRow(self.accept_button)
        self.summary = QLabel()
        self.summary.setWordWrap(True)
        form.addRow(self.summary)
        self.canvas = MplCanvas(5.2, 5.2)
        self.canvas.mpl_connect("button_press_event", self._map_click)
        layout.addWidget(form_host, 1)
        layout.addWidget(self.canvas, 1)
        self.refresh()

    def current_parameters(self) -> Parameters:
        values = {name: box.value() for name, box in self.fields.items()}
        flags = {name: box.isChecked() for name, box in self.flags.items()}
        parameters = Parameters(**values, **flags, seed=int(self.seed.value()))
        return apply_zero_source_rules(parameters)

    def refresh(self) -> None:
        parameters = self.current_parameters()
        self.parameters = parameters
        try:
            diagnosis = diagnose(parameters)
            self.summary.setText("\n".join(diagnosis.summary_lines))
        except ParameterError as exc:
            self.summary.setText(str(exc))
            return
        self._draw_map(parameters)

    def _draw_map(self, parameters: Parameters) -> None:
        self.canvas.figure.clear()
        axes = self.canvas.figure.add_subplot(111)
        if parameters.A <= 0 or parameters.B <= 0 or not parameters.kinetics:
            axes.set_title("A-B map unavailable")
            self.canvas.draw_idle()
            return
        a_values, b_values, cells = stability_map(parameters, samples=40)
        image = np.zeros((len(b_values), len(a_values), 3))
        for row, line in enumerate(cells):
            for col, kind in enumerate(line):
                image[row, col] = MAP_COLORS[kind]
        axes.imshow(
            image,
            origin="lower",
            extent=[a_values[0], a_values[-1], b_values[0], b_values[-1]],
            aspect="auto",
        )
        axes.scatter([parameters.A], [parameters.B], s=40, facecolors="none", edgecolors="red")
        axes.set_xlabel("A")
        axes.set_ylabel("B")
        axes.set_title("A-B stability map")
        self.canvas.draw_idle()

    def _map_click(self, event) -> None:
        if event.xdata is None or event.ydata is None:
            return
        self.fields["A"].setValue(max(0.0, float(event.xdata)))
        self.fields["B"].setValue(max(0.0, float(event.ydata)))

    def _accept(self) -> None:
        parameters = self.current_parameters()
        try:
            diagnose(parameters)
        except ParameterError as exc:
            QMessageBox.warning(self, "Invalid parameters", str(exc))
            return
        self.accepted.emit(parameters)


class TrajectoryPage(QWidget):
    finished = Signal(object)

    def __init__(self) -> None:
        super().__init__()
        self.trajectory: Trajectory | None = None
        layout = QVBoxLayout(self)
        self.status = QLabel("Trajectory")
        self.canvas = MplCanvas(6.0, 5.0)
        self.canvas.mpl_connect("button_press_event", self._click)
        self.continue_button = QPushButton("Continue to grid")
        self.continue_button.clicked.connect(self._continue)
        layout.addWidget(self.status)
        layout.addWidget(self.canvas)
        layout.addWidget(self.continue_button)
        self.timer = QTimer(self)
        self.timer.timeout.connect(self._tick)

    def start(self, parameters: Parameters) -> None:
        self.trajectory = Trajectory.create(parameters)
        self.status.setText("Homogeneous trajectory. Click the plane to restart.")
        self.timer.start(20)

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
        self.canvas.figure.clear()
        axes = self.canvas.figure.add_subplot(111)
        axes.plot(self.trajectory.xs, self.trajectory.ys, color="purple")
        axes.axvline(self.trajectory.xss, color="green", linewidth=0.8)
        axes.axhline(self.trajectory.yss, color="red", linewidth=0.8)
        axes.set_xlabel("X")
        axes.set_ylabel("Y")
        axes.set_title(
            f"t={self.trajectory.time:.3f}  period={self.trajectory.period:.4f}  n={self.trajectory.iteration}"
        )
        self.canvas.draw_idle()

    def _click(self, event) -> None:
        if self.trajectory is None or event.xdata is None or event.ydata is None:
            return
        parameters = self.trajectory.parameters
        self.trajectory = Trajectory.create(parameters, float(event.xdata), float(event.ydata))
        self.timer.start(20)

    def _continue(self) -> None:
        self.timer.stop()
        self.finished.emit(self.trajectory)


class MainPage(QWidget):
    def __init__(self) -> None:
        super().__init__()
        self.simulation: GridSimulation | None = None
        self.thread: QThread | None = None
        self.worker: GridWorker | None = None
        layout = QVBoxLayout(self)
        self.status = QLabel("Grid")
        self.canvas = MplCanvas(8.0, 4.5)
        self.canvas.mpl_connect("button_press_event", self._click)
        buttons = QHBoxLayout()
        self.pause_button = QPushButton("Pause")
        self.step_button = QPushButton("Step")
        self.save_button = QPushButton("Save")
        self.load_button = QPushButton("Load")
        self.pause_button.clicked.connect(self.toggle_pause)
        self.step_button.clicked.connect(self.single_step)
        self.save_button.clicked.connect(self.save)
        self.load_button.clicked.connect(self.load)
        for button in (self.pause_button, self.step_button, self.save_button, self.load_button):
            buttons.addWidget(button)
        self.info = QLabel("Click a cell to inspect it.")
        layout.addWidget(self.status)
        layout.addWidget(self.canvas)
        layout.addLayout(buttons)
        layout.addWidget(self.info)
        self._paused = True

    def start(self, parameters: Parameters, trajectory: Trajectory | None) -> None:
        self.stop_worker()
        self.simulation = GridSimulation.create(parameters)
        period = trajectory.period if trajectory is not None else 0.0
        self.simulation.maybe_stop(period)
        self._paused = False
        self.pause_button.setText("Pause")
        self._start_worker()
        self._draw()

    def _start_worker(self) -> None:
        self.thread = QThread(self)
        self.worker = GridWorker()
        self.worker.simulation = self.simulation
        self.worker.moveToThread(self.thread)
        self.thread.started.connect(self.worker.start_loop)
        self.worker.stepped.connect(self._draw)
        self.worker.failed.connect(self._fail)
        self.thread.start()

    def stop_worker(self) -> None:
        if self.worker is not None:
            self.worker.stop_loop()
        if self.thread is not None:
            self.thread.quit()
            self.thread.wait(1000)
        self.thread = None
        self.worker = None

    def toggle_pause(self) -> None:
        if self.simulation is None:
            return
        if self._paused:
            self._paused = False
            self.pause_button.setText("Pause")
            self._start_worker()
        else:
            self._paused = True
            self.pause_button.setText("Resume")
            self.stop_worker()

    def single_step(self) -> None:
        if self.simulation is None:
            return
        self.stop_worker()
        self._paused = True
        self.pause_button.setText("Resume")
        try:
            self.simulation.step()
            self.simulation.maybe_stop()
        except (StepError, ParameterError) as exc:
            self._fail(str(exc))
            return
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
        self.canvas.figure.clear()
        ax_x = self.canvas.figure.add_subplot(1, 2, 1)
        ax_y = self.canvas.figure.add_subplot(1, 2, 2)
        vmax = max(float(np.max(x_view)), float(np.max(y_view)), 1e-6)
        ax_x.imshow(x_view.T, origin="lower", cmap="cividis", vmin=0.0, vmax=vmax)
        ax_y.imshow(y_view.T, origin="lower", cmap="cividis", vmin=0.0, vmax=vmax)
        ax_x.set_title("X")
        ax_y.set_title("Y")
        self.canvas.draw_idle()
        stats_x = float(np.min(x_view)), float(np.max(x_view)), float(np.mean(x_view))
        self.status.setText(
            f"t={time:.4f}  dt={dt:.3e}  n={iteration}  "
            f"fastest={fastest}  X[{stats_x[0]:.3f},{stats_x[1]:.3f}]  "
            f"stop={stop_reason or '-'}"
        )

    def _click(self, event) -> None:
        if self.simulation is None or event.xdata is None or event.ydata is None:
            return
        i = round(event.xdata)
        j = round(event.ydata)
        size = self.simulation.x.shape[0]
        if 0 <= i < size and 0 <= j < size:
            self.info.setText(
                f"i={i} j={j}  X={self.simulation.x[i, j]:.4f}  "
                f"Y={self.simulation.y[i, j]:.4f}  t={self.simulation.time:.4f}  "
                f"dt={self.simulation.dt:.3e}"
            )


class LabWindow(QMainWindow):
    def __init__(self) -> None:
        super().__init__()
        self.setWindowTitle("Brusselator lab")
        self.stack = QStackedWidget()
        self.parameter_page = ParameterPage()
        self.trajectory_page = TrajectoryPage()
        self.main_page = MainPage()
        self.stack.addWidget(self.parameter_page)
        self.stack.addWidget(self.trajectory_page)
        self.stack.addWidget(self.main_page)
        self.setCentralWidget(self.stack)
        self.parameter_page.accepted.connect(self._accepted)
        self.trajectory_page.finished.connect(self._trajectory_finished)
        self.resize(1100, 720)
        self._parameters: Parameters | None = None

    def _accepted(self, parameters: Parameters) -> None:
        self._parameters = parameters
        if parameters.kinetics:
            self.trajectory_page.start(parameters)
            self.stack.setCurrentWidget(self.trajectory_page)
        else:
            self.main_page.start(parameters, None)
            self.stack.setCurrentWidget(self.main_page)

    def _trajectory_finished(self, trajectory: Trajectory | None) -> None:
        if self._parameters is None:
            return
        self.main_page.start(self._parameters, trajectory)
        self.stack.setCurrentWidget(self.main_page)

    def closeEvent(self, event) -> None:
        self.main_page.stop_worker()
        super().closeEvent(event)


def run() -> int:
    app = QApplication.instance() or QApplication(sys.argv)
    window = LabWindow()
    window.show()
    return app.exec()
