# Contributing to `gx`

Thank you for helping improve `gx`.

## Setup

1. Clone the repository and create a Python 3.11+ virtual environment.
2. Install the package with development tools:
   ```bash
   pip install -e ".[dev]"
   ```
3. Run the offline test suite (no Galaxy API key needed):
   ```bash
   pytest -v
   ```
4. Check lazy CLI imports stay clean:
   ```bash
   python -c "import sys; import gx.cli; assert not [m for m in ('bioblend','rich','psutil','requests') if m in sys.modules]"
   ```

## Style and Guidelines

- Keep top-level imports in `src/gx/cli.py` limited to Python stdlib and `typer` so tab completion stays fast.
- Never commit Galaxy API keys, credentials, or personal data.
- Keep documentation concise, direct, and easy to follow from the bottom up.
- Open pull requests with focused commits and passing offline tests across Linux, macOS, and Windows CI.
