from PySide6.QtCore import Qt

from brusselator.ui.app import LabWindow


def test_accept_opens_trajectory_stage(qtbot) -> None:
    window = LabWindow()
    qtbot.addWidget(window)
    window.show()
    qtbot.mouseClick(window.parameter_page.accept_button, Qt.MouseButton.LeftButton)
    assert window.stack.currentWidget() is window.trajectory_page
    window.trajectory_page.timer.stop()
    window.close()
