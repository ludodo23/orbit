from pathlib import Path

project = "Orbit"
release = (Path(__file__).resolve().parents[1] / "VERSION").read_text(encoding="utf-8").strip()

extensions = ["breathe"]
breathe_projects = {"orbit": "../build/doxygen/xml"}
breathe_default_project = "orbit"

html_theme = "sphinx_rtd_theme"
html_logo = "../assets/logo.png"
html_favicon = "../assets/icon.png"