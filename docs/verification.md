# Verify the project and inspect an example

## Install and check

From the repository root, use Python 3.12. A fresh virtual environment keeps the check independent of other projects.

```bash
python -m venv .venv
# macOS or Linux: source .venv/bin/activate
# Windows PowerShell: .venv\Scripts\Activate.ps1
python -m pip install -r requirements.txt
python -m unittest discover -s tests -v
```

The test verifies that the synthetic workflow writes ranked rows with finite, descending priority scores.

## Example

Run `python neurogene.py --output_dir example-run` without supplying data to use the built-in synthetic example.

Use synthetic or publicly redistributable data in public reports. A synthetic rank illustrates the software output.

For the full workflow and project context, see the [README](../README.md).
