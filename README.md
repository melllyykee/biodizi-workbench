# BioDizi-Workbench

İki biyolojik dizinin global (Needleman-Wunsch) ve lokal (Smith-Waterman) hizalamasını yapan, dinamik programlama matrisini ve izlenen yolu ısı haritası olarak gösteren Streamlit web aracı.

Biyoinformatiğe Giriş dersi dönem projesi, 2026-2027 Güz, Kulvar A.

## Ekip

| Ad Soyad | Sorumluluk |
| --- | --- |
| Melike Eryaş | Veri katmanı (`biodizi/io_utils.py`, `biodizi/models.py`), proje koordinasyonu |
| Ayşe Hümeyra Özmen | Hizalama algoritmaları (`biodizi/alignment.py`) |
| Zeynep Karahan | Arayüz ve görselleştirme (`app.py`, `biodizi/plots.py`) |

## Özellikler

- FASTA dosyası yükleme ya da metin yapıştırma
- DNA, RNA ve protein dizilerini otomatik tanıma
- Needleman-Wunsch global ve Smith-Waterman lokal hizalama
- Ayarlanabilir puanlama: eşleşme, uyuşmazlık, gap; proteinde BLOSUM62 ve PAM250
- Dinamik programlama matrisinin ısı haritası ve traceback yolu
- Renkli hizalama gösterimi, skor ve % özdeşlik
- Sonucu txt ve CSV olarak indirme

## Kurulumsuz web sürümü

`web/` klasöründe uygulamanın tarayıcıda çalışan, kurulum gerektirmeyen sürümü bulunur (`index.html`, `core.js`). Algoritmalar, puanlama ve hata kuralları Python modüllerinden JavaScript'e çevrilmiştir; 840 hizalamada sonuçlar (skor, hizalama, özdeşlik, matris) Python sürümüyle birebir aynıdır. Proje Netlify üzerinde bu dosyalarla yayınlanmıştır.

## Kolay başlatma (çift tıklayarak)

Bilgisayarda Python 3.10 veya üstü kurulu olmalıdır.

- **Windows:** `BASLAT_Windows.bat` dosyasına çift tıklayın.
- **macOS:** `BASLAT_Mac.command` dosyasına sağ tıklayıp **Aç**'ı seçin. İlk seferde macOS onay isteyebilir, sonraki açılışlarda çift tıklamak yeterlidir.

İlk çalıştırmada gerekli kütüphaneler kurulur (birkaç dakika). Ardından site tarayıcıda kendiliğinden açılır. Siteyi kapatmak için açılan siyah pencereyi kapatın.

## Kurulum

Python 3.10 veya üstü gerekir.

```bash
git clone https://github.com/melllyykee/biodizi-workbench.git
cd biodizi-workbench
python -m venv .venv
source .venv/bin/activate        # Windows: .venv\Scripts\activate
pip install -r requirements.txt
```

## Çalıştırma

```bash
streamlit run app.py
```

Tarayıcıda `http://localhost:8501` adresi açılır.

## Testler

```bash
pytest
```

Testler şunları kontrol eder: hatalı girişlerin doğru mesajla reddedilmesi, iki algoritmanın skorunun Biopython `PairwiseAligner` ile aynı çıkması (DNA ve proteinde 400 rastgele dizi çifti dahil), grafiklerin doğru çizilmesi ve sayfanın tarayıcısız uçtan uca çalışması.

## Klasör yapısı

```text
biodizi-workbench/
├── app.py                 # Streamlit ana sayfası (Zeynep)
├── BASLAT_Windows.bat     # Windows için çift tıklamalı başlatıcı
├── BASLAT_Mac.command     # macOS için çift tıklamalı başlatıcı
├── biodizi/
│   ├── models.py          # Ortak paketler: Scoring, AlignmentResult (Melike)
│   ├── io_utils.py        # Dizi okuma, tür tanıma, puanlama (Melike)
│   ├── alignment.py       # Needleman-Wunsch, Smith-Waterman (Ayşe)
│   └── plots.py           # Isı haritası, renkli hizalama (Zeynep)
├── tests/                 # Her modülün testleri
├── data/examples/         # Örnek ve hatalı FASTA dosyaları
├── web/                   # Kurulumsuz tarayıcı sürümü (index.html, core.js)
├── docs/
│   ├── sozlesme.md        # Modüller arası sözleşme
│   ├── yz_beyani.md       # Yapay zeka kullanım kaydı
│   └── ekran_goruntusu.png
├── requirements.txt
└── README.md
```

## Ekran görüntüsü

120 ve 114 harflik iki DNA dizisinin global hizalaması: renkli hizalama, skor özeti ve traceback yolu çizilmiş dinamik programlama matrisi.

![BioDizi-Workbench ekran görüntüsü](docs/ekran_goruntusu.png)

## Nasıl kullanılır?

1. Sol menüden hizalama türünü seçin: Global (Needleman-Wunsch) ya da Lokal (Smith-Waterman).
2. Dizileri girin: hazır bir örnek seçin, FASTA dosyası yükleyin ya da FASTA metni yapıştırın.
3. Girişte ikiden fazla dizi varsa hangi ikisinin hizalanacağını seçin.
4. Dizi türü otomatik bulunur. Sol menüden puanları (DNA/RNA) ya da skor matrisini (protein) değiştirebilirsiniz.
5. Sonuç anında görünür: skor, % özdeşlik, renkli hizalama ve matris. Hizalamayı .txt, matrisi .csv olarak indirebilirsiniz.

## Sınırlar

- Dosyalar en fazla 1 MB olabilir; kabul edilen uzantılar .fasta, .fa, .faa, .fna ve .txt.
- Hizalanabilecek en uzun dizi 1000 harftir. Matris 200 harfe kadar çizilir; daha uzun dizilerde CSV olarak indirilebilir.
- Gap cezası doğrusaldır (her boşluk aynı ceza).
- Yalnızca A, C, G, T, N harflerinden oluşan diziler DNA kabul edilir. Bu yüzden yalnızca bu harflerden oluşan çok kısa bir protein dizisi DNA sanılabilir.

## Yapay zeka beyanı

Projede yapay zeka araçlarının hangi aşamada ve ne amaçla kullanıldığı [docs/yz_beyani.md](docs/yz_beyani.md) dosyasında kayıtlıdır.
