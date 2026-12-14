# NEXT SESSION (rewritten end of session 7, 2026-12-14)
Read AGENTS.md, then PROJECT.md (sections 'Session 7' at the end of the results part), run `python update.py` (16 checks must pass).
Do not put downloaded files in the project folder (pip --target /tmp/..., e.g. PySide6 in /tmp/qtlib, pytest/fastapi/httpx in /tmp/testlib; run tests with PYTHONPATH=/tmp/testlib:/tmp/qtlib python3 -m pytest -p no:cacheprovider test_api.py test_app.py).

## State
Science frozen (user decision): verified parts and documented limits are listed in PROJECT.md 'Session 7, scope freeze and the desktop program'. The desktop program (app.py, PySide6) works headless on Linux; the Windows build (build_windows.bat) has NOT been run.

## Next steps, in order
1. User builds tomoflow.exe on Windows with build_windows.bat and reports errors / screenshots; fix them (DPI scaling, missing hidden imports for PyInstaller are the likely ones).
2. A user trial of the program on real use cases; collect what is missing (more output, parameter presets, saving a session).
3. Optional science (only if the user asks): faster Lorentz solver for kinetic2dB (preconditioner), converged constriction-with-field scan, N / Y2 test, constriction Hall field, p = 4 vs paper Fig. 8 (needs numbers from the user), ring ke^1.5 (needs the ke^2 slip derived or kinetic ke < 0.003).
4. Literature search / contact with the authors before any novelty claim (known overlap arXiv 2607.05540).
