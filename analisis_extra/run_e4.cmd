@echo off
cd /d "%~dp0"
set PYTHONIOENCODING=utf-8
"python" e4_figura3.py > salidas\e4_fase3.log 2>&1
