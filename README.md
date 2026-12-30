# Brusselator interactive lab

Desktop lab for Claude Aflalo's Brusselator reaction-diffusion analysis, originally written at Ben Gurion University.

## Setup

```bash
uv sync
uv run pytest
uv run python -m brusselator
```

Python 3.14 is pinned in `.python-version`. The package requires Python 3.12 or newer.
