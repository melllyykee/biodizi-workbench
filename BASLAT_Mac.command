#!/bin/bash
# BioDizi-Workbench başlatıcı (macOS)
# Çift tıklayınca: ilk seferde gerekli kütüphaneleri kurar, sonra siteyi tarayıcıda açar.
# Kapatmak için bu pencerede Control+C'ye basın ya da pencereyi kapatın.

cd "$(dirname "$0")" || exit 1
echo "BioDizi-Workbench başlatılıyor..."

if ! command -v python3 >/dev/null 2>&1 || \
   ! python3 -c 'import sys; sys.exit(0 if sys.version_info >= (3, 10) else 1)'; then
  echo
  echo "Python 3.10 veya üstü bulunamadı."
  echo "https://www.python.org adresinden Python'u kurun, sonra bu dosyayı tekrar açın."
  read -r -p "Kapatmak için Enter'a basın..."
  exit 1
fi

if [ ! -x ".venv/bin/python" ]; then
  echo "İlk çalıştırma: gerekli kütüphaneler kuruluyor, birkaç dakika sürebilir..."
  python3 -m venv .venv || { read -r -p "Ortam kurulamadı. Kapatmak için Enter'a basın..."; exit 1; }
  .venv/bin/python -m pip install --upgrade pip >/dev/null
  .venv/bin/python -m pip install -r requirements.txt || { read -r -p "Kurulum başarısız oldu. Kapatmak için Enter'a basın..."; exit 1; }
fi

# Sunucu açılınca siteyi Chrome'da (yoksa varsayılan tarayıcıda) aç
( sleep 5; open -a "Google Chrome" "http://localhost:8501" 2>/dev/null || open "http://localhost:8501" ) &

echo "Site açılıyor: http://localhost:8501  (kapatmak için Control+C)"
.venv/bin/python -m streamlit run app.py --server.headless true
