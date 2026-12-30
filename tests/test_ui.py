from PySide6.QtCore import Qt

from brusselator.parameters import Parameters
from brusselator.ui.app import LabWindow


def test_accept_opens_trajectory_stage(qtbot) -> None:
    window = LabWindow()
    qtbot.addWidget(window)
    window.show()
    qtbot.mouseClick(window.parameter_page.accept_button, Qt.MouseButton.LeftButton)
    assert window.stack.currentWidget() is window.trajectory_page
    window.trajectory_page.timer.stop()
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
    window.resize(1280, 840)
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
    qtbot.mouseClick(window.parameter_page.accept_button, Qt.MouseButton.LeftButton)
    page = window.trajectory_page
    for _ in range(20):
        page._tick()
    assert page.trajectory is not None
    assert page.trajectory.iteration > 0
    qtbot.mouseClick(page.restart_button, Qt.MouseButton.LeftButton)
    page.timer.stop()
    assert page.trajectory.iteration == 0
    qtbot.mouseClick(page.continue_button, Qt.MouseButton.LeftButton)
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
    qtbot.mouseClick(window.parameter_page.accept_button, Qt.MouseButton.LeftButton)
    window.trajectory_page.timer.stop()
    qtbot.mouseClick(window.trajectory_page.continue_button, Qt.MouseButton.LeftButton)
    main = window.main_page
    qtbot.waitUntil(lambda: main.simulation is not None and main.simulation.iteration > 0, timeout=3000)
    qtbot.mouseClick(main.pause_button, Qt.MouseButton.LeftButton)
    assert main._paused is True
    assert main.pause_button.text() == "Resume"
    main.stop_worker()
    window.close()


def test_back_returns_to_parameters(qtbot) -> None:
    window = LabWindow()
    qtbot.addWidget(window)
    window.show()
    qtbot.mouseClick(window.parameter_page.accept_button, Qt.MouseButton.LeftButton)
    window.trajectory_page.timer.stop()
    qtbot.mouseClick(window.trajectory_page.back_button, Qt.MouseButton.LeftButton)
    assert window.stack.currentWidget() is window.parameter_page
    qtbot.mouseClick(window.parameter_page.accept_button, Qt.MouseButton.LeftButton)
    window.trajectory_page.timer.stop()
    qtbot.mouseClick(window.trajectory_page.continue_button, Qt.MouseButton.LeftButton)
    window.main_page.stop_worker()
    qtbot.mouseClick(window.main_page.back_button, Qt.MouseButton.LeftButton)
    assert window.stack.currentWidget() is window.parameter_page
    window.close()
