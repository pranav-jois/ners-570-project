# Sphinx configuration for the md_sim documentation.
# Build from the repo root with:
#   python3 -m pip install -r docs/requirements.txt
#   sphinx-build -W --keep-going -b html docs docs/_build/html

project = "md_sim: Dry Active Matter"
author = "NERS 570 project team"
copyright = "2026, NERS 570 project team"
release = "0.1.0"

extensions = [
    "sphinx.ext.mathjax",       # LaTeX math in the Science page
    "sphinx_copybutton",        # copy button on code blocks
]

# Files in docs/ that are not pages
exclude_patterns = ["_build", "scripts", "framework.puml", "requirements.txt"]

# Strip shell prompts and comments when copying commands
copybutton_prompt_text = r"\$ "
copybutton_prompt_is_regexp = True

# Same theme as the HOOMD-blue documentation
html_theme = "furo"
html_title = "md_sim"
html_static_path = ["_static"]
html_theme_options = {
    "navigation_with_keys": True,
}

pygments_style = "friendly"
pygments_dark_style = "monokai"
