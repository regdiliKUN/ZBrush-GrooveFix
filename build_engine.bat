@echo off
REM Rebuild the ZScript files and the frozen engine.
REM Uses the Python 3.12 venv .venv312 (numpy, scipy, scikit-image, libigl, manifold3d, pyinstaller).
REM Python 3.14 builds crashed now and then (heap corruption in the native extensions); 3.12 did not.
REM Create it with: py -3.12 -m venv .venv312 ^&^& .venv312\Scripts\python -m pip install numpy scipy scikit-image libigl manifold3d pyinstaller
cd /d "%~dp0"
python generate_plugin.py || goto :err
.venv312\Scripts\python.exe -m PyInstaller --noconfirm --clean --onedir --windowed --name GrooveFixEngine ^
  --paths engine ^
  --hidden-import objio --hidden-import meshutil --hidden-import groove --hidden-import carve --hidden-import sdf ^
  --collect-binaries manifold3d --collect-binaries igl ^
  --exclude-module matplotlib --exclude-module pandas --exclude-module tkinter --exclude-module PyQt5 ^
  --exclude-module PySide6 --exclude-module pyvista --exclude-module vtk --exclude-module trimesh ^
  --exclude-module IPython --exclude-module pytest --exclude-module sklearn ^
  --exclude-module torch --exclude-module torchvision --exclude-module cupy --exclude-module llvmlite --exclude-module numba ^
  --exclude-module nvidia --exclude-module onnxruntime --exclude-module tensorflow --exclude-module jax --exclude-module PIL ^
  --distpath dist --workpath "%TEMP%\gf_build" --specpath "%TEMP%\gf_build" engine\gf_engine.py || goto :err
echo BUILD OK
goto :eof
:err
echo BUILD FAILED
exit /b 1
