import pytest
from matplotlib import color_sequences
from PySide6.QtCore import Qt
from PySide6.QtGui import QFontInfo
from PySide6.QtWidgets import QApplication, QGroupBox, QLabel

from brusselator.parameters import Parameters
from brusselator.ui.app import (
    FIELD_CMAP,
    LAB_FONT_PX,
    LAB_LEGEND_FONT,
    LAB_TITLE_PX,
    LAB_WINDOW_SIZE,
    MAP_COLORS,
    LabWindow,
)


def test_lab_fonts_are_about_double_the_previous_size(qtbot) -> None:
    window = LabWindow()
    qtbot.addWidget(window)
    window.show()
    title = window.parameter_page.findChild(QLabel, "stageTitle")
    hint = window.parameter_page.findChild(QLabel, "stageHint")
    assert title is not None
    assert hint is not None
    app = QApplication.instance()
    assert app is not None
    assert f"font-size: {LAB_FONT_PX}px;" in app.styleSheet()
    assert f"font-size: {LAB_TITLE_PX}px;" in app.styleSheet()
    assert QFontInfo(hint.font()).pixelSize() >= 24
    assert QFontInfo(title.font()).pixelSize() >= 32
    legend = window.parameter_page._map_axes.get_legend()
    assert legend is not None
    assert legend.get_texts()[0].get_fontsize() == LAB_LEGEND_FONT
    window.close()


def test_window_icon_is_the_brusselator_pattern(qtbot) -> None:
    window = LabWindow()
    qtbot.addWidget(window)
    window.show()
    icon = window.windowIcon()
    assert not icon.isNull()
    pixmap = icon.pixmap(64, 64)
    assert not pixmap.isNull()
    assert pixmap.width() == 64
    window.close()


def test_trajectory_tab_accepts_parameters_and_opens_trajectory(qtbot) -> None:
    window = LabWindow()
    qtbot.addWidget(window)
    window.show()
    assert not hasattr(window.parameter_page, "accept_button")
    qtbot.mouseClick(window.stage_buttons["trajectory"], Qt.MouseButton.LeftButton)
    assert window.stack.currentWidget() is window.trajectory_page
    window.trajectory_page.timer.stop()
    window.close()


def test_charts_use_standard_palettes(qtbot) -> None:
    okabe_ito = color_sequences["okabe_ito"]
    assert MAP_COLORS["temporal_spatial"] == okabe_ito[6]
    assert MAP_COLORS["temporal"] == okabe_ito[5]
    assert MAP_COLORS["spatial"] == okabe_ito[1]
    assert MAP_COLORS["stable"] == okabe_ito[3]
    assert FIELD_CMAP == "viridis"
    window = LabWindow()
    qtbot.addWidget(window)
    window.show()
    qtbot.mouseClick(window.stage_buttons["grid"], Qt.MouseButton.LeftButton)
    main = window.main_page
    qtbot.waitUntil(lambda: main.simulation is not None, timeout=3000)
    main.stop_worker()
    assert main._image_x.get_cmap().name == "viridis"
    assert main._image_y.get_cmap().name == "viridis"
    window.close()


def test_map_uses_sharp_regime_boundaries(qtbot) -> None:
    window = LabWindow()
    qtbot.addWidget(window)
    window.show()
    page = window.parameter_page
    assert page._map_contour is not None
    assert not page._map_axes.images
    window.close()


def test_map_caption_legend_is_not_repeated_below_the_chart(qtbot) -> None:
    window = LabWindow()
    qtbot.addWidget(window)
    window.show()
    captions = [
        label.text()
        for label in window.parameter_page.findChildren(QLabel)
        if "Magenta: dynamic patterns" in label.text()
    ]
    assert captions == []
    assert window.parameter_page._map_axes.get_legend() is not None
    window.close()


def test_map_axes_stay_fixed_when_feeds_change(qtbot) -> None:
    window = LabWindow()
    qtbot.addWidget(window)
    window.show()
    page = window.parameter_page
    xlim = page._map_axes.get_xlim()
    ylim = page._map_axes.get_ylim()
    page.fields["A"].setValue(1.8)
    page.fields["B"].setValue(3.6)
    page.refresh()
    assert page._map_axes.get_xlim() == xlim
    assert page._map_axes.get_ylim() == ylim
    window.close()


def test_setup_controls_do_not_overlap(qtbot) -> None:
    window = LabWindow()
    qtbot.addWidget(window)
    window.resize(*LAB_WINDOW_SIZE)
    window.show()
    qtbot.waitExposed(window)
    page = window.parameter_page
    seed_bottom = page.seed.mapTo(window, page.seed.rect().bottomLeft()).y()
    previous_bottom = seed_bottom
    for name in (
        "kinetics",
        "diffusion",
        "torus",
        "initialize",
        "average_display",
        "high_res",
    ):
        box = page.flags[name]
        top = box.mapTo(window, box.rect().topLeft()).y()
        bottom = box.mapTo(window, box.rect().bottomLeft()).y()
        assert top >= previous_bottom
        assert box.isVisible()
        previous_bottom = bottom
    high_res_bottom = page.flags["high_res"].mapTo(
        window, page.flags["high_res"].rect().bottomLeft()
    ).y()
    assert high_res_bottom <= window.height()
    window.close()


def test_parameters_map_is_taller_than_the_diagnosis_row(qtbot) -> None:
    window = LabWindow()
    qtbot.addWidget(window)
    window.resize(*LAB_WINDOW_SIZE)
    window.show()
    qtbot.waitExposed(window)
    page = window.parameter_page
    qtbot.waitUntil(
        lambda: page.reactions_label.height() >= page.reactions_label.sizeHint().height(),
        timeout=1000,
    )
    cards = [
        box
        for box in page.findChildren(QGroupBox)
        if box.title()
        in {"Steady state", "Jacobian", "Stability", "Reactions & formulas", "Reactions && formulas"}
    ]
    tops = {box.mapTo(window, box.rect().topLeft()).y() for box in cards}
    heights = {box.height() for box in cards}
    assert len(cards) == 4
    assert len(tops) == 1
    assert len(heights) == 1
    diagnosis_height = max(box.height() for box in cards)
    assert page.canvas.height() > diagnosis_height
    assert page.canvas.height() > 500
    for label in (
        page.reactions_label,
        page.steady_label,
        page.jacobian_label,
        page.stability_label,
    ):
        assert label.height() >= label.sizeHint().height()
    assert "Critical wavelength" in page.stability_label.text()
    window.close()


def test_diagnosis_is_split_into_sections(qtbot) -> None:
    window = LabWindow()
    qtbot.addWidget(window)
    window.resize(*LAB_WINDOW_SIZE)
    window.show()
    qtbot.waitExposed(window)
    titles = {box.title() for box in window.parameter_page.findChildren(QGroupBox)}
    assert {"Reactions & formulas", "Reactions && formulas"} & titles
    assert "Steady state" in titles
    assert "Jacobian" in titles
    reactions = window.parameter_page.reactions_label.text()
    assert "X" in reactions
    assert reactions.count("<td align='center'>→</td>") == 4
    assert reactions.count("<td align='center'>+</td>") == 3
    assert "ss" in window.parameter_page.steady_label.text()
    assert "xx" in window.parameter_page.jacobian_label.text()
    for box in window.parameter_page.findChildren(QGroupBox):
        if box.title() in {"Steady state", "Jacobian", "Reactions & formulas", "Reactions && formulas"}:
            bottom = box.mapTo(window, box.rect().bottomLeft()).y()
            assert bottom <= window.height()
    window.close()


def test_reset_restores_default_parameters(qtbot) -> None:
    window = LabWindow()
    qtbot.addWidget(window)
    window.show()
    window.parameter_page.fields["A"].setValue(2.4)
    window.parameter_page.fields["B"].setValue(3.0)
    window.parameter_page.flags["high_res"].setChecked(True)
    qtbot.mouseClick(window.parameter_page.reset_button, Qt.MouseButton.LeftButton)
    defaults = Parameters()
    assert window.parameter_page.fields["A"].value() == defaults.A
    assert window.parameter_page.fields["B"].value() == defaults.B
    assert window.parameter_page.flags["high_res"].isChecked() is defaults.high_res
    window.close()


def test_restart_resets_trajectory_and_grid(qtbot) -> None:
    window = LabWindow()
    qtbot.addWidget(window)
    window.show()
    qtbot.mouseClick(window.stage_buttons["trajectory"], Qt.MouseButton.LeftButton)
    page = window.trajectory_page
    for _ in range(20):
        page._tick()
    assert page.trajectory is not None
    assert page.trajectory.iteration > 0
    qtbot.mouseClick(page.restart_button, Qt.MouseButton.LeftButton)
    page.timer.stop()
    assert page.trajectory.iteration == 0
    qtbot.mouseClick(window.stage_buttons["grid"], Qt.MouseButton.LeftButton)
    main = window.main_page
    main.stop_worker()
    assert main.simulation is not None
    before = main.simulation.iteration
    main.single_step()
    assert main.simulation.iteration == before + 1
    previous = main.simulation
    previous_iteration = previous.iteration
    previous_time = previous.time
    main.restart()
    main.stop_worker()
    assert main.simulation is not previous
    assert main.simulation.iteration < previous_iteration
    assert main.simulation.time < previous_time
    window.close()


def test_pause_updates_without_waiting_for_redraw(qtbot) -> None:
    window = LabWindow()
    qtbot.addWidget(window)
    window.show()
    qtbot.mouseClick(window.stage_buttons["trajectory"], Qt.MouseButton.LeftButton)
    window.trajectory_page.timer.stop()
    qtbot.mouseClick(window.stage_buttons["grid"], Qt.MouseButton.LeftButton)
    main = window.main_page
    qtbot.waitUntil(lambda: main.simulation is not None and main.simulation.iteration > 0, timeout=3000)
    qtbot.mouseClick(main.pause_button, Qt.MouseButton.LeftButton)
    assert main._paused is True
    assert main.pause_button.text() == "Resume"
    main.stop_worker()
    window.close()


def test_clicking_x_or_y_grid_edits_that_concentration(qtbot) -> None:
    window = LabWindow()
    qtbot.addWidget(window)
    window.show()
    qtbot.mouseClick(window.stage_buttons["grid"], Qt.MouseButton.LeftButton)
    main = window.main_page
    qtbot.waitUntil(lambda: main.simulation is not None and main._axes_x is not None, timeout=3000)
    main.stop_worker()
    main._paused = True

    class Click:
        def __init__(self, axes, x, y) -> None:
            self.inaxes = axes
            self.xdata = x
            self.ydata = y

    i, j = 4, 6
    before_y = float(main.simulation.y[i, j])
    main._click(Click(main._axes_x, i, j))
    assert main.concentration_box.isEnabled()
    assert main.edit_label.text() == "X at i=4, j=6"
    main.concentration_box.setValue(7.5)
    assert main.simulation.x[i, j] == pytest.approx(7.5)
    assert main.simulation.y[i, j] == pytest.approx(before_y)

    before_x = float(main.simulation.x[i, j])
    main._click(Click(main._axes_y, i, j))
    assert main.edit_label.text() == "Y at i=4, j=6"
    main.concentration_box.setValue(6.25)
    assert main.simulation.y[i, j] == pytest.approx(6.25)
    assert main.simulation.x[i, j] == pytest.approx(before_x)
    window.close()


def test_stage_buttons_return_to_parameters(qtbot) -> None:
    window = LabWindow()
    qtbot.addWidget(window)
    window.show()
    qtbot.mouseClick(window.stage_buttons["trajectory"], Qt.MouseButton.LeftButton)
    window.trajectory_page.timer.stop()
    qtbot.mouseClick(window.stage_buttons["parameters"], Qt.MouseButton.LeftButton)
    assert window.stack.currentWidget() is window.parameter_page
    qtbot.mouseClick(window.stage_buttons["grid"], Qt.MouseButton.LeftButton)
    window.main_page.stop_worker()
    qtbot.mouseClick(window.stage_buttons["parameters"], Qt.MouseButton.LeftButton)
    assert window.stack.currentWidget() is window.parameter_page
    window.close()
