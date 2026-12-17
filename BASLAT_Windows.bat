@echo off
rem BioDizi-Workbench baslatici (Windows)
rem Cift tiklayinca: ilk seferde gerekli kutuphaneleri kurar, sonra siteyi tarayicida acar.
rem Kapatmak icin bu pencereyi kapatin.

cd /d "%~dp0"
echo BioDizi-Workbench baslatiliyor...

where python >nul 2>nul
if errorlevel 1 goto python_yok
python -c "import sys; sys.exit(0 if sys.version_info >= (3, 10) else 1)"
if errorlevel 1 goto python_yok

if exist ".venv\Scripts\python.exe" goto calistir
echo Ilk calistirma: gerekli kutuphaneler kuruluyor, birkac dakika surebilir...
python -m venv .venv
if errorlevel 1 goto kurulum_hatasi
".venv\Scripts\python.exe" -m pip install --upgrade pip >nul
".venv\Scripts\python.exe" -m pip install -r requirements.txt
if errorlevel 1 goto kurulum_hatasi

:calistir
rem Sunucu acilinca siteyi varsayilan tarayicida ac
start "" /b ".venv\Scripts\python.exe" -c "import time, webbrowser; time.sleep(5); webbrowser.open('http://localhost:8501')"
echo Site aciliyor: http://localhost:8501  - kapatmak icin bu pencereyi kapatin
".venv\Scripts\python.exe" -m streamlit run app.py --server.headless true
pause
exit /b 0

:python_yok
echo.
echo Python 3.10 veya ustu bulunamadi.
echo https://www.python.org adresinden Python'u kurun. Kurulumda "Add python.exe to PATH" kutusunu isaretleyin.
echo Sonra bu dosyayi tekrar calistirin.
pause
exit /b 1

:kurulum_hatasi
echo.
echo Kurulum basarisiz oldu. Internet baglantinizi kontrol edip tekrar deneyin.
pause
exit /b 1
