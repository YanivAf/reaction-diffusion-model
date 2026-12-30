import logging
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
os.environ.setdefault("QT_API", "PySide6")
os.environ.setdefault("BRUSSELATOR_LOG", "DEBUG")

logging.getLogger("brusselator").setLevel(logging.DEBUG)
logging.getLogger("matplotlib").setLevel(logging.WARNING)
