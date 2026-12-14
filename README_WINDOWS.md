# tomoflow desktop program

Research software for the tomographic electron flow of Ben-Shachar and Hofmann (arXiv 2503.14461). Desktop program (PySide6), not a web app.

## Run from source (any OS with Python 3.11+)
    pip install -r requirements-gui.txt
    python app.py

## Build tomoflow.exe (Windows)
Double-click or run `build_windows.bat` from this folder. It builds in `%USERPROFILE%\tomoflow_build` and prints the path of `tomoflow.exe`.
STATUS: the script and the program were written and tested on Linux (headless Qt); the Windows build has NOT been run. If it fails, send the error text.

## What you see
Three tabs (channel, ring, constriction) and a "Limits and checks" tab. Every result carries a validity box:
green = inside the parameter range that was measured against the kinetic solvers; amber = no measurement for these parameters (theory only);
red = outside the range where the error is within about 5%. Results can be exported as CSV and PNG.
The numbers are asymptotic theory, checked against our own kinetic solvers; they are not experimental data. PROJECT.md has the full record.

## GitHub Codespaces / GitHub Actions
- Codespace: the `.devcontainer` installs everything. Run `python update.py` (16 checks) and `python -m pytest -p no:cacheprovider test_api.py test_app.py`.
  To see the program, run `python app.py` and open forwarded port 6080 in the browser (virtual desktop, password `vscode`). This shows the Linux version of the window.
- Windows exe without a Windows PC: push the project to a GitHub repository, open Actions -> build-windows -> Run workflow; download the artifact `tomoflow-windows` (a folder containing tomoflow.exe).
STATUS: devcontainer and workflow are written but have not been run by the author.
