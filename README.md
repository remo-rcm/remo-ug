# REMO Documentation

Combined User Guide and Scientific Documentation for REMO.

## Build

Requires Python 3.10 or later.

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
mkdocs serve
```

Build the production site and fail on warnings with:

```bash
mkdocs build --strict
```

Write content in Markdown under `docs/`. Use `[@key]` for BibTeX citations from `docs/technical-reference/references.bib`. Numbered equations use LaTeX `\label{...}` tags and MathJax; the complete bibliography is linked from the Technical Reference navigation.