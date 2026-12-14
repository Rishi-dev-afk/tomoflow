@echo off
rem Build tomoflow.exe on Windows (NOT yet run by the author: no Windows machine was available). Needs Python 3.11 or 3.12 from python.org on PATH.
rem Builds OUTSIDE this folder so that the build files are not zipped into the project by update.py.
set OUT=%USERPROFILE%\tomoflow_build
if not exist "%OUT%" mkdir "%OUT%"
python -m venv "%OUT%\venv" || goto :err
call "%OUT%\venv\Scripts\activate.bat"
python -m pip install --upgrade pip
python -m pip install -r requirements-gui.txt pyinstaller || goto :err
pyinstaller --noconfirm --windowed --name tomoflow --distpath "%OUT%\dist" --workpath "%OUT%\work" --specpath "%OUT%" app.py || goto :err
echo.
echo Built: %OUT%\dist\tomoflow\tomoflow.exe
echo Test it: start it, press Run on each tab, open the "Limits and checks" tab.
goto :eof
:err
echo BUILD FAILED, see the messages above.
exit /b 1
